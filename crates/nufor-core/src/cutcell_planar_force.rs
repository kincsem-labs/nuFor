//! the planar cut-cell surface force.
//!
//! the cut lane integrates pressure over the exact embedded wall segments
//! and reads the pressure from the cut cell that owns each segment. the
//! no-slip wall's viscous traction is integrated over the same segments,
//! so the returned force contains both loads on the body.

use crate::body_force::SurfaceForce;
use crate::cutcell_planar_geom::PlanarCutGeom;
use crate::cutcell_planar_viscous::planar_cut_wall_traction;
use crate::grid2d::Grid2d;
use crate::state2d::ConservedState2d;
use crate::Error;

/// the net force on an immersed polygon for the planar cut-cell lane.
///
/// pressure comes from the cut cell that owns each exact wall segment and
/// pushes inward on the body. when a state and viscosity are supplied, the
/// no-slip wall's viscous traction is added over the same segments. the
/// returned viscous force acts on the body, so it points in the direction
/// of a wall-parallel flow.
pub fn planar_cut_surface_force(
    g: &Grid2d,
    cut: &PlanarCutGeom,
    p_field: &[f64],
    state: Option<&ConservedState2d>,
    mu: f64,
) -> Result<SurfaceForce, Error> {
    let n = g.nx * g.ny;
    if cut.nx != g.nx || cut.ny != g.ny || cut.vol.len() != n || p_field.len() != n {
        return Err(Error::InvalidArgs);
    }
    if !mu.is_finite() || mu < 0.0 {
        return Err(Error::InvalidArgs);
    }
    if let Some(state) = state {
        if state.rho.len() != n || state.mx.len() != n || state.my.len() != n {
            return Err(Error::InvalidArgs);
        }
    }

    let wall_traction = match state {
        Some(state) if mu > 0.0 => Some(planar_cut_wall_traction(state, g, cut, mu).0),
        _ => None,
    };

    let mut out = SurfaceForce::default();
    for j in 0..g.ny {
        for i in 0..g.nx {
            let k = j * g.nx + i;
            if cut.vol[k] <= 0.0 {
                continue;
            }
            let pressure = p_field[k];
            for segment in cut.wall_segments(k) {
                out.fx -= pressure * segment.nx * segment.length;
                out.fy -= pressure * segment.ny * segment.length;
                out.surface += segment.length;
            }
            if let Some(traction) = &wall_traction {
                let fluid_area = g.dxs[i] * g.dys[j] * cut.vol[k];
                out.fx -= traction[k].0 * fluid_area;
                out.fy -= traction[k].1 * fluid_area;
            }
        }
    }
    Ok(out)
}
