//! the planar cut-cell viscous wall traction.
//!
//! the embedded boundary carries a no-slip wall, so the fluid's tangential
//! velocity vanishes there. the wall drag on the fluid is the shear stress
//! times the wall tangent, integrated over the exact embedded segment
//! length and divided by the cell's own fluid area.
//!
//! the shear stress comes from a one-sided difference across the wall
//! distance, with the distance measured to the segment rather than to its
//! supporting line. that difference is first order in the wall distance.
//! a higher-order wall reconstruction can replace it later without
//! changing the sign convention or the integration.
//!
//! the sign convention is outward-positive divergence: the wall traction
//! enters the divergence like any other outward flux, and the update
//! subtracts it.

use crate::cutcell_planar_geom::{PlanarCutGeom, WallSegment};
use crate::grid2d::Grid2d;
use crate::state2d::ConservedState2d;

/// the distance from a point to a segment, and the unit direction from the
/// point to the closest point on the segment.
fn point_to_segment(p: (f64, f64), s: &WallSegment) -> (f64, (f64, f64)) {
    let a = (s.x0, s.y0);
    let b = (s.x1, s.y1);
    let ab = (b.0 - a.0, b.1 - a.1);
    let len2 = ab.0 * ab.0 + ab.1 * ab.1;
    let t = if len2 > 0.0 {
        (((p.0 - a.0) * ab.0 + (p.1 - a.1) * ab.1) / len2).clamp(0.0, 1.0)
    } else {
        0.0
    };
    let q = (a.0 + t * ab.0, a.1 + t * ab.1);
    let delta = (q.0 - p.0, q.1 - p.1);
    let d = (delta.0 * delta.0 + delta.1 * delta.1).sqrt();
    let dir = if d > 0.0 {
        (delta.0 / d, delta.1 / d)
    } else {
        (0.0, 0.0)
    };
    (d, dir)
}

/// the wall traction a cut cell receives, in the outward-positive
/// convention: the integrated momentum flux the wall removes from the
/// cell's fluid.
///
/// the sampling point is the cell's fluid-area centroid, not the
/// cartesian cell centre. the cartesian centre can land on the wall or
/// inside the solid, which would make the wall distance degenerate and
/// leave the cell with no usable fluid sample. the centroid of the fluid
/// region is always in the fluid.
///
/// a cell whose fluid centroid still falls inside the body carries no
/// wall traction until a fluid state can be reconstructed for it. those
/// cells are counted and reported.
#[allow(clippy::too_many_arguments)]
pub fn planar_cut_wall_traction(
    state: &ConservedState2d,
    g: &Grid2d,
    cut: &PlanarCutGeom,
    mu: f64,
) -> (Vec<(f64, f64)>, usize) {
    let n = g.nx * g.ny;
    let mut out = vec![(0.0, 0.0); n];
    let mut skipped = 0usize;
    for j in 0..g.ny {
        for i in 0..g.nx {
            let k = j * g.nx + i;
            if cut.vol[k] <= 0.0 || cut.wall_segments(k).is_empty() {
                continue;
            }
            if cut.centroid_in_body[k] {
                skipped += 1;
                continue;
            }
            let rho = state.rho[k];
            if rho <= 0.0 {
                continue;
            }
            let u = state.mx[k] / rho;
            let v = state.my[k] / rho;
            let c = (cut.cx[k], cut.cy[k]);
            let area = g.dxs[i] * g.dys[j];
            let vol = cut.vol[k];
            let mut tx_total = 0.0;
            let mut ty_total = 0.0;
            for s in cut.wall_segments(k) {
                let (d, _) = point_to_segment(c, s);
                if d <= 0.0 {
                    continue;
                }
                // the unit tangent along the segment, and the wall's
                // outward normal points from the body into the fluid.
                let tx = (s.x1 - s.x0) / s.length;
                let ty = (s.y1 - s.y0) / s.length;
                let ut = u * tx + v * ty;
                // the wall-normal slope of the tangential velocity, from
                // the no-slip value at the wall to the cell's value at the
                // wall distance.
                let gt = ut / d;
                // the wall drags the fluid opposite to its tangential
                // motion, so the traction on the fluid is the negative of
                // the shear times the tangent.
                tx_total += -mu * gt * tx * s.length;
                ty_total += -mu * gt * ty * s.length;
            }
            out[k] = (tx_total / (area * vol), ty_total / (area * vol));
        }
    }
    (out, skipped)
}
