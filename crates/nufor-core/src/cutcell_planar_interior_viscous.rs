//! the planar cut-cell interior viscous momentum flux.
//!
//! the embedded wall owns the no-slip traction, while this module owns the
//! stress carried between two fluid cells. the face flux is weighted by the
//! exact open length and divided by the receiving cell's fluid volume.

use crate::cutcell_planar_geom::PlanarCutGeom;
use crate::error::Error;
use crate::grid2d::Grid2d;
use crate::state2d::ConservedState2d;

/// the cell-centred velocity gradient.
#[derive(Clone, Copy)]
struct Grads {
    ux: f64,
    uy: f64,
    vx: f64,
    vy: f64,
}

/// the derivative of the quadratic through three nodes at one position.
fn quad_deriv_at(v0: f64, v1: f64, v2: f64, x0: f64, x1: f64, x2: f64, x_eval: f64) -> f64 {
    let w0 = (2.0 * x_eval - x1 - x2) / ((x0 - x1) * (x0 - x2));
    let w1 = (2.0 * x_eval - x0 - x2) / ((x1 - x0) * (x1 - x2));
    let w2 = (2.0 * x_eval - x0 - x1) / ((x2 - x0) * (x2 - x1));
    v0 * w0 + v1 * w1 + v2 * w2
}

/// the three stencil nodes and the position where the derivative is taken.
pub struct Stencil {
    pub nodes: [usize; 3],
    pub at: f64,
    pub two_point: bool,
}

/// the fluid stencil along one axis, never reading a solid cell.
fn axis_stencil(g: &Grid2d, fluid: &[bool], i: usize, j: usize, axis: usize) -> Stencil {
    let (nx, ny) = (g.nx, g.ny);
    let k = j * nx + i;
    // the two nearest fluid cells on the low side and on the high side.
    // the walk allocates nothing: this runs once per cell per axis per
    // stage, so a per-cell allocation here costs millions of heap
    // operations on the showcase's mesh.
    let mut low = [usize::MAX; 2];
    let mut n_low = 0usize;
    let mut high = [usize::MAX; 2];
    let mut n_high = 0usize;
    if axis == 0 {
        for ii in (0..i).rev() {
            let kk = j * nx + ii;
            if fluid[kk] {
                low[n_low] = kk;
                n_low += 1;
                if n_low == 2 {
                    break;
                }
            }
        }
        for ii in i + 1..nx {
            let kk = j * nx + ii;
            if fluid[kk] {
                high[n_high] = kk;
                n_high += 1;
                if n_high == 2 {
                    break;
                }
            }
        }
    } else {
        for jj in (0..j).rev() {
            let kk = jj * nx + i;
            if fluid[kk] {
                low[n_low] = kk;
                n_low += 1;
                if n_low == 2 {
                    break;
                }
            }
        }
        for jj in j + 1..ny {
            let kk = jj * nx + i;
            if fluid[kk] {
                high[n_high] = kk;
                n_high += 1;
                if n_high == 2 {
                    break;
                }
            }
        }
    }
    let coord = |kk: usize| {
        if axis == 0 {
            g.centers_x[kk]
        } else {
            g.centers_y[kk]
        }
    };
    let at = coord(k);
    if n_low > 0 && n_high > 0 {
        Stencil {
            nodes: [low[0], k, high[0]],
            at,
            two_point: false,
        }
    } else if n_low == 2 {
        Stencil {
            nodes: [low[1], low[0], k],
            at,
            two_point: false,
        }
    } else if n_high == 2 {
        Stencil {
            nodes: [k, high[0], high[1]],
            at,
            two_point: false,
        }
    } else if n_low == 1 {
        Stencil {
            nodes: [low[0], k, k],
            at,
            two_point: true,
        }
    } else if n_high == 1 {
        Stencil {
            nodes: [k, high[0], high[0]],
            at,
            two_point: true,
        }
    } else {
        Stencil {
            nodes: [k, k, k],
            at,
            two_point: true,
        }
    }
}

/// the stencil walk, exposed so a test can pin its result.
pub fn stencil_for_test(g: &Grid2d, fluid: &[bool], i: usize, j: usize, axis: usize) -> Stencil {
    axis_stencil(g, fluid, i, j, axis)
}

/// the metric-aware velocity derivative along one axis.
fn axis_derivative(
    u: &[f64],
    v: &[f64],
    g: &Grid2d,
    fluid: &[bool],
    i: usize,
    j: usize,
    axis: usize,
) -> (f64, f64) {
    let st = axis_stencil(g, fluid, i, j, axis);
    let coord = |kk: usize| {
        if axis == 0 {
            g.centers_x[kk]
        } else {
            g.centers_y[kk]
        }
    };
    let (a, b, c) = (st.nodes[0], st.nodes[1], st.nodes[2]);
    if st.two_point {
        let other = if a != b { a } else { c };
        if other == b {
            return (0.0, 0.0);
        }
        let (x0, x1) = (coord(other), coord(b));
        let d = x1 - x0;
        if d.abs() < 1.0e-14 {
            return (0.0, 0.0);
        }
        return ((u[b] - u[other]) / d, (v[b] - v[other]) / d);
    }
    let (x0, x1, x2) = (coord(a), coord(b), coord(c));
    if (x0 - x1).abs() < 1.0e-14 || (x2 - x1).abs() < 1.0e-14 {
        return (0.0, 0.0);
    }
    (
        quad_deriv_at(u[a], u[b], u[c], x0, x1, x2, st.at),
        quad_deriv_at(v[a], v[b], v[c], x0, x1, x2, st.at),
    )
}

/// the newtonian stress components at one face.
fn stress(gux: f64, guy: f64, gvx: f64, gvy: f64, mu: f64) -> (f64, f64, f64) {
    let div = gux + gvy;
    let txx = mu * (2.0 * gux - 2.0 * div / 3.0);
    let txy = mu * (guy + gvx);
    let tyy = mu * (2.0 * gvy - 2.0 * div / 3.0);
    (txx, txy, tyy)
}

/// the averaged face gradient between two cells.
fn face_gradient(a: &Grads, b: &Grads) -> (f64, f64, f64, f64) {
    (
        0.5 * (a.ux + b.ux),
        0.5 * (a.uy + b.uy),
        0.5 * (a.vx + b.vx),
        0.5 * (a.vy + b.vy),
    )
}

/// compute the per-cell interior viscous momentum contribution.
///
/// the result is a force per unit fluid area. the caller adds it directly
/// to the momentum update after multiplying by the time step.
pub fn planar_cut_interior_viscous_momentum(
    state: &ConservedState2d,
    g: &Grid2d,
    cut: &PlanarCutGeom,
    mu: f64,
) -> Result<Vec<(f64, f64)>, Error> {
    let n = g.nx * g.ny;
    if cut.nx != g.nx || cut.ny != g.ny || cut.vol.len() != n {
        return Err(Error::InvalidArgs);
    }
    if state.rho.len() != n || state.mx.len() != n || state.my.len() != n {
        return Err(Error::InvalidArgs);
    }
    if mu < 0.0 {
        return Err(Error::InvalidArgs);
    }
    let mut u = vec![0.0; n];
    let mut v = vec![0.0; n];
    let fluid: Vec<bool> = (0..n)
        .map(|k| cut.vol[k] > 0.0 && state.rho[k] > 0.0)
        .collect();
    for k in 0..n {
        if fluid[k] {
            u[k] = state.mx[k] / state.rho[k];
            v[k] = state.my[k] / state.rho[k];
        }
    }
    let mut grads = vec![
        Grads {
            ux: 0.0,
            uy: 0.0,
            vx: 0.0,
            vy: 0.0
        };
        n
    ];
    for j in 0..g.ny {
        for i in 0..g.nx {
            let k = j * g.nx + i;
            if !fluid[k] {
                continue;
            }
            let (ux, vx) = axis_derivative(&u, &v, g, &fluid, i, j, 0);
            let (uy, vy) = axis_derivative(&u, &v, g, &fluid, i, j, 1);
            grads[k] = Grads { ux, uy, vx, vy };
        }
    }
    let mut out = vec![(0.0, 0.0); n];
    for j in 0..g.ny {
        for i in 0..g.nx {
            let k = j * g.nx + i;
            if !fluid[k] {
                continue;
            }
            // the face forces are the stress times the open face length.
            let mut fx = 0.0;
            let mut fy = 0.0;
            if i + 1 < g.nx && fluid[k + 1] {
                let (gux, guy, gvx, gvy) = face_gradient(&grads[k], &grads[k + 1]);
                let (txx, txy, _) = stress(gux, guy, gvx, gvy, mu);
                let aperture = cut.ax_at(i + 1, j);
                fx += aperture * txx;
                fy += aperture * txy;
            }
            if i > 0 && fluid[k - 1] {
                let (gux, guy, gvx, gvy) = face_gradient(&grads[k - 1], &grads[k]);
                let (txx, txy, _) = stress(gux, guy, gvx, gvy, mu);
                let aperture = cut.ax_at(i, j);
                fx -= aperture * txx;
                fy -= aperture * txy;
            }
            if j + 1 < g.ny && fluid[k + g.nx] {
                let (gux, guy, gvx, gvy) = face_gradient(&grads[k], &grads[k + g.nx]);
                let (_, txy, tyy) = stress(gux, guy, gvx, gvy, mu);
                let aperture = cut.ay_at(j + 1, i);
                fx += aperture * txy;
                fy += aperture * tyy;
            }
            if j > 0 && fluid[k - g.nx] {
                let (gux, guy, gvx, gvy) = face_gradient(&grads[k - g.nx], &grads[k]);
                let (_, txy, tyy) = stress(gux, guy, gvx, gvy, mu);
                let aperture = cut.ay_at(j, i);
                fx -= aperture * txy;
                fy -= aperture * tyy;
            }
            // the aperture-weighted face forces are divided by the cell's
            // own fluid area, so a partly filled cell sees the same force
            // over less fluid.
            let area = g.dxs[i] * g.dys[j] * cut.vol[k];
            out[k] = (fx / area, fy / area);
        }
    }
    Ok(out)
}
