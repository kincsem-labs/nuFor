//! the planar cut-cell euler step with cartesian face divergence.
//!
//! the open-face fluxes are shared with the staircase march, but each
//! face is weighted by the exact fluid aperture and each cell is divided
//! by its own fluid area fraction. the immersed wall uses the reflected
//! ghost pair in the wall-local frame, with no annular metric or source.

use crate::axi::compute_axi_fluxes;
use crate::cutcell_planar_geom::PlanarCutGeom;
use crate::grid2d::Grid2d;
use crate::hllc2d::{hllc_flux, FacePrim, Flux4};
use crate::state2d::{cons_to_prim2d, ConservedState2d};
use crate::thermo::ThermoModel;
use crate::{Boundaries2d, Error};

fn gamma_of(model: ThermoModel) -> Result<f64, Error> {
    match model {
        ThermoModel::Perfect { gamma } => Ok(gamma),
        ThermoModel::EqAir { .. } => Ok(1.4),
        ThermoModel::Park5 { .. } | ThermoModel::Combustion { .. } => Err(Error::InvalidArgs),
    }
}

/// the wall flux in the wall-local frame, with the local x axis along the
/// wall's outward-from-fluid normal. the mirrored ghost pair is the
/// impermeable adiabatic wall's reflected riemann problem, and the
/// pressure-only slip flux replaces it once the wall-frame normal speed
/// exceeds the local sound speed.
fn wall_flux(gamma: f64, rho: f64, un: f64, ut: f64, p: f64) -> Flux4 {
    let a = (gamma * p.max(1.0e-12) / rho.max(1.0e-12)).sqrt();
    if un.abs() > a {
        return Flux4 {
            mass: 0.0,
            mx: p,
            my: 0.0,
            e: 0.0,
        };
    }
    let left = FacePrim::perfect(rho, un, ut, p, gamma);
    let right = FacePrim::perfect(rho, -un, ut, p, gamma);
    let mut q = hllc_flux(gamma, left, right, 0);
    q.mass = 0.0;
    q.e = 0.0;
    q
}

/// one cartesian planar cut-cell euler step.
///
/// a positive `mu` adds the no-slip wall's viscous traction to the
/// cut-cell update. the traction is integrated over the exact embedded
/// segment and divided by the cell's own fluid area, so it is consistent
/// with the aperture-weighted open-face fluxes around it.
#[allow(clippy::too_many_arguments)]
pub fn advance2d_planar_cut_step(
    state: &mut ConservedState2d,
    g: &Grid2d,
    cut: &PlanarCutGeom,
    model: ThermoModel,
    cfl: f64,
    muscl: bool,
    bc: &Boundaries2d,
    nthreads: usize,
    mu: f64,
) -> Result<(f64, f64), Error> {
    if cut.nx != g.nx || cut.ny != g.ny || cut.vol.len() != g.nx * g.ny {
        return Err(Error::InvalidArgs);
    }
    if cfl <= 0.0 {
        return Err(Error::InvalidArgs);
    }
    let gamma = gamma_of(model)?;
    let (nx, ny) = (g.nx, g.ny);
    let n = nx * ny;
    let (u, v, et) = cons_to_prim2d(&state.rho, &state.mx, &state.my, &state.e)?;
    let mut e_int = vec![0.0; n];
    for k in 0..n {
        e_int[k] = et[k] - 0.5 * (u[k] * u[k] + v[k] * v[k]);
    }
    let p = crate::thermo::pressure(model, &state.rho, &e_int, &u, &v)?;
    let a = crate::thermo::sound_speed(model, &state.rho, &et, &u, &v)?;

    let mut dt = f64::INFINITY;
    for j in 0..ny {
        for i in 0..nx {
            let k = j * nx + i;
            if cut.vol[k] <= 0.0 {
                continue;
            }
            let speed = u[k].abs().max(v[k].abs()) + a[k];
            let local = cfl * (g.dxs[i].min(g.dys[j])) / speed.max(1.0e-12);
            dt = dt.min(local);
        }
    }
    if !dt.is_finite() {
        return Err(Error::InvalidArgs);
    }

    let (fx, fy) = compute_axi_fluxes(
        model, state, g, muscl, bc, &p, &e_int, None, nthreads, None, dt,
    )?;

    // the no-slip wall's viscous traction, computed from the state's own
    // velocity before the update. it is an outward-positive flux, so it
    // joins the divergence with the same sign as the open faces.
    let wall_traction = if mu > 0.0 {
        let (t, _) = crate::cutcell_planar_viscous::planar_cut_wall_traction(state, g, cut, mu);
        Some(t)
    } else {
        None
    };

    let mut drho = vec![0.0; n];
    let mut dmx = vec![0.0; n];
    let mut dmy = vec![0.0; n];
    let mut de = vec![0.0; n];
    for (j, fxrow) in fx.iter().enumerate() {
        for (i, fycol) in fy.iter().enumerate() {
            let k = j * nx + i;
            if cut.vol[k] <= 0.0 {
                continue;
            }
            let area = g.dxs[i] * g.dys[j];
            let scale = dt / (area * cut.vol[k]);

            // the open-face fluxes carry the exact fluid apertures.
            let face_mass = cut.ax_at(i + 1, j) * fxrow.mass[i + 1]
                - cut.ax_at(i, j) * fxrow.mass[i]
                + cut.ay_at(j + 1, i) * fycol.mass[j + 1]
                - cut.ay_at(j, i) * fycol.mass[j];
            let face_mx = cut.ax_at(i + 1, j) * fxrow.mx[i + 1] - cut.ax_at(i, j) * fxrow.mx[i]
                + cut.ay_at(j + 1, i) * fycol.mx[j + 1]
                - cut.ay_at(j, i) * fycol.mx[j];
            let face_my = cut.ax_at(i + 1, j) * fxrow.my[i + 1] - cut.ax_at(i, j) * fxrow.my[i]
                + cut.ay_at(j + 1, i) * fycol.my[j + 1]
                - cut.ay_at(j, i) * fycol.my[j];
            let face_e = cut.ax_at(i + 1, j) * fxrow.e[i + 1] - cut.ax_at(i, j) * fxrow.e[i]
                + cut.ay_at(j + 1, i) * fycol.e[j + 1]
                - cut.ay_at(j, i) * fycol.e[j];

            // the wall flux joins the divergence with the same outward
            // sign as the open faces: the local x axis points from the
            // fluid into the body, so a positive normal flux leaves the
            // cell.
            let mut wall_mass = 0.0;
            let mut wall_mx = 0.0;
            let mut wall_my = 0.0;
            let mut wall_e = 0.0;
            for segment in cut.wall_segments(k) {
                let (enx, eny) = (-segment.nx, -segment.ny);
                let un = u[k] * enx + v[k] * eny;
                let ut = -u[k] * eny + v[k] * enx;
                let q = wall_flux(gamma, state.rho[k], un, ut, p[k]);
                wall_mass += q.mass * segment.length;
                wall_mx += (q.mx * enx - q.my * eny) * segment.length;
                wall_my += (q.mx * eny + q.my * enx) * segment.length;
                wall_e += q.e * segment.length;
            }

            // the viscous wall traction is a force on the fluid, already
            // divided by the cell's fluid area, so it is added after the
            // scale rather than multiplied by it. the inviscid wall
            // pressure joins the divergence with the same outward sign as
            // the open faces.
            let (vis_mx, vis_my) = match &wall_traction {
                Some(t) => t[k],
                None => (0.0, 0.0),
            };
            drho[k] = -scale * (face_mass + wall_mass);
            dmx[k] = -scale * (face_mx + wall_mx) + dt * vis_mx;
            dmy[k] = -scale * (face_my + wall_my) + dt * vis_my;
            // a stationary no-slip wall does no work, so the wall's
            // viscous contribution to the energy flux is zero.
            de[k] = -scale * (face_e + wall_e);
        }
    }

    let mut resid = 0.0f64;
    for k in 0..n {
        if cut.vol[k] <= 0.0 {
            continue;
        }
        state.rho[k] += drho[k];
        state.mx[k] += dmx[k];
        state.my[k] += dmy[k];
        state.e[k] += de[k];
        resid = resid
            .max(drho[k].abs())
            .max(dmx[k].abs())
            .max(dmy[k].abs())
            .max(de[k].abs());
    }
    Ok((dt, resid))
}
