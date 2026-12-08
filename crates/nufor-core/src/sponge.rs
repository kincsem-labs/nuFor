//! damping sponge on the outer edges of a 2d march.
//!
//! a sponge relaxes the conserved state toward a reference state with a
//! rate that ramps quadratically from zero at the inner edge to the peak
//! at the boundary face. acoustic energy entering the band is absorbed
//! instead of reflected back into the domain.
//!
//! the band's strength is parameterized by the physical quantity it
//! controls: the number of e-folds of acoustic amplitude the band absorbs
//! during one transit of the band. the peak relaxation rate is derived
//! from that number, the sound speed and the band's geometry, so the same
//! configuration absorbs the same amount on any grid.
//!
//! the geometry is physical, not index-based: the ramp follows the cell
//! centre's distance from the boundary face and the rate integral is
//! taken over the band's real width. on a graded axis the band's rows
//! have different widths, and a rate built from the grid's finest cell
//! would absorb far more than the configured amount.
//!
//! a rate in 1/s is not a usable configuration surface: the same rate
//! absorbs wildly different fractions depending on the cell width and the
//! sound speed. a 20 1/s band on the showcase grid absorbs 0.085% of a
//! wave amplitude per transit, which is inert.

use crate::grid2d::Grid2d;
use crate::state2d::ConservedState2d;

/// which edges carry the sponge.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SpongeSide {
    Left,
    Right,
    Top,
    Bottom,
}

/// configuration for the damping band.
#[derive(Debug, Clone)]
pub struct Sponge {
    /// cells the band spans on each active edge.
    pub depth_cells: usize,
    /// physical width of the band on each active edge, in metres.
    ///
    /// a cell count is not a physical depth: on a graded axis the outer
    /// cells are the coarse ones, so a band of N cells can span metres
    /// and reach past the body. when this is set, the band is cut at the
    /// physical width instead, and the cell count is the upper limit.
    pub depth_m: Option<f64>,
    /// e-folds of acoustic amplitude the band absorbs per one transit.
    pub absorption: f64,
    /// edges to damp; `None` damps all four.
    pub sides: Option<Vec<SpongeSide>>,
}

/// reference state the band relaxes toward.
#[derive(Debug, Clone, Copy)]
pub struct SpongeTarget {
    pub rho: f64,
    pub u: f64,
    pub v: f64,
    pub p: f64,
    pub gamma: f64,
}

impl SpongeTarget {
    /// the sound speed of the reference state, in metres per second.
    pub fn sound_speed(&self) -> f64 {
        (self.gamma * self.p.max(1e-12) / self.rho.max(1e-12)).sqrt()
    }
}

impl Sponge {
    pub fn new(depth_cells: usize, absorption: f64, sides: Option<Vec<SpongeSide>>) -> Self {
        Self {
            depth_cells,
            depth_m: None,
            absorption,
            sides,
        }
    }

    /// a sponge whose band is cut at a physical width as well as a cell
    /// count.
    ///
    /// the cell count remains the upper limit, so a band never grows past
    /// the configured number of cells. the physical width is what actually
    /// bounds it on a graded axis.
    pub fn with_depth_m(
        depth_cells: usize,
        depth_m: f64,
        absorption: f64,
        sides: Option<Vec<SpongeSide>>,
    ) -> Self {
        Self {
            depth_cells,
            depth_m: Some(depth_m),
            absorption,
            sides,
        }
    }

    fn active(&self, side: SpongeSide) -> bool {
        match &self.sides {
            None => true,
            Some(s) => s.contains(&side),
        }
    }

    /// the cell width normal to one edge, at depth `d` in from the
    /// boundary face. a graded axis gives every row of the band its own
    /// width, so the band's rate has to follow the real geometry.
    fn normal_width(&self, g: &Grid2d, side: SpongeSide, d: usize) -> f64 {
        match side {
            SpongeSide::Left => g.dxs[d.min(g.nx - 1)],
            SpongeSide::Right => g.dxs[g.nx - 1 - d.min(g.nx - 1)],
            SpongeSide::Top => g.dys[g.ny - 1 - d.min(g.ny - 1)],
            SpongeSide::Bottom => g.dys[d.min(g.ny - 1)],
        }
    }

    /// the band's cells ordered from the boundary face inward: each entry
    /// carries the cell's physical width and its ramp weight. the ramp
    /// weight follows the cell centre's physical distance into the band,
    /// so the profile is the same quadratic ramp in metres on every grid.
    fn band_profile(&self, g: &Grid2d, side: SpongeSide) -> Vec<(f64, f64)> {
        let n = match side {
            SpongeSide::Left | SpongeSide::Right => g.nx,
            SpongeSide::Top | SpongeSide::Bottom => g.ny,
        };
        let depth = self.depth_cells.min(n);
        let mut widths: Vec<f64> = (0..depth).map(|d| self.normal_width(g, side, d)).collect();
        if let Some(limit) = self.depth_m {
            // cut the band at the physical width: walk inward from the
            // boundary and stop at the first cell that would cross the
            // limit. a cell whose centre is inside the limit is kept, so
            // the band never reaches past the configured depth.
            let mut walked = 0.0;
            let mut cut = widths.len();
            for (i, w) in widths.iter().enumerate() {
                if walked + 0.5 * w > limit {
                    cut = i;
                    break;
                }
                walked += w;
            }
            widths.truncate(cut);
        }
        let total: f64 = widths.iter().sum();
        let mut walked = 0.0;
        let mut out = Vec::with_capacity(depth);
        for width in widths {
            let centre = walked + 0.5 * width;
            let t = if total > 0.0 {
                1.0 - centre / total
            } else {
                0.0
            };
            let t = t.max(0.0);
            out.push((width, t * t));
            walked += width;
        }
        out
    }

    /// the physical rate integral the band's ramp carries, in metres. the
    /// peak rate times this is the total damping the band applies.
    fn band_shape(&self, g: &Grid2d, side: SpongeSide) -> f64 {
        self.band_profile(g, side)
            .iter()
            .map(|(width, ramp)| width * ramp)
            .sum()
    }

    /// the peak relaxation rate at the boundary face for one edge, in
    /// 1/second.
    ///
    /// the rate is set so a wave crossing the band once collects the
    /// configured number of e-folds of amplitude.
    pub fn peak_rate(&self, g: &Grid2d, side: SpongeSide, sound_speed: f64) -> f64 {
        let shape = self.band_shape(g, side);
        if shape <= 0.0 {
            return 0.0;
        }
        self.absorption * sound_speed / shape
    }

    /// the relaxation rate at one depth in from the boundary, in 1/second.
    pub fn rate_at(&self, g: &Grid2d, side: SpongeSide, d: usize, sound_speed: f64) -> f64 {
        if d >= self.depth_cells {
            return 0.0;
        }
        let profile = self.band_profile(g, side);
        let Some(&(_, ramp)) = profile.get(d) else {
            return 0.0;
        };
        self.peak_rate(g, side, sound_speed) * ramp
    }

    /// the e-folds of acoustic amplitude a wave collects crossing the band
    /// once.
    pub fn exponent_per_transit(&self, g: &Grid2d, side: SpongeSide, sound_speed: f64) -> f64 {
        let peak = self.peak_rate(g, side, sound_speed);
        let integral: f64 = self
            .band_profile(g, side)
            .iter()
            .map(|(width, ramp)| peak * ramp * width)
            .sum();
        integral / sound_speed.max(1e-12)
    }

    /// one damping pass over the whole grid. call it once per full step,
    /// after the stage average, with the step's dt.
    pub fn relax(&self, st: &mut ConservedState2d, g: &Grid2d, target: &SpongeTarget, dt: f64) {
        let nx = g.nx;
        let ny = g.ny;
        let rho_inf = target.rho;
        let mx_inf = target.rho * target.u;
        let my_inf = target.rho * target.v;
        let e_inf = target.p / (target.gamma - 1.0)
            + 0.5 * target.rho * (target.u * target.u + target.v * target.v);
        let sound_speed = target.sound_speed();
        // the deviation decays as exp(-rate * dt), so the band removes a
        // known number of e-folds rather than a known fraction per step.
        let mut apply = |k: usize, f: f64| {
            st.rho[k] += f * (rho_inf - st.rho[k]);
            st.mx[k] += f * (mx_inf - st.mx[k]);
            st.my[k] += f * (my_inf - st.my[k]);
            st.e[k] += f * (e_inf - st.e[k]);
        };
        for side in [
            SpongeSide::Left,
            SpongeSide::Right,
            SpongeSide::Top,
            SpongeSide::Bottom,
        ] {
            if !self.active(side) {
                continue;
            }
            let peak = self.peak_rate(g, side, sound_speed);
            for (d, (_, ramp)) in self.band_profile(g, side).into_iter().enumerate() {
                let f = 1.0 - (-peak * ramp * dt).exp();
                if f <= 0.0 {
                    continue;
                }
                match side {
                    SpongeSide::Left => {
                        for j in 0..ny {
                            apply(j * nx + d, f);
                        }
                    }
                    SpongeSide::Right => {
                        for j in 0..ny {
                            apply(j * nx + (nx - 1 - d), f);
                        }
                    }
                    SpongeSide::Bottom => {
                        for i in 0..nx {
                            apply(d * nx + i, f);
                        }
                    }
                    SpongeSide::Top => {
                        for i in 0..nx {
                            apply((ny - 1 - d) * nx + i, f);
                        }
                    }
                }
            }
        }
    }
}
