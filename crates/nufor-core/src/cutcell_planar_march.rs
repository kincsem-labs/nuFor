//! the planar cut-cell euler step with cartesian face divergence.
//!
//! the open-face fluxes are shared with the staircase march, but each
//! face is weighted by the exact fluid aperture and each cell is divided
//! by its own fluid area fraction. the immersed wall uses the reflected
//! ghost pair in the wall-local frame, with no annular metric or source.
//!
//! the step comes in two forms. the single-stage form advances every cell
//! by one global increment, which is what the conservation gates use. the
//! heun form advances each cell at its own increment and evaluates the
//! operator twice, at the current state and at the half-stepped state.
//! the two-stage form is what the graded mesh needs: the showcase mesh
//! spans a 1225x aspect ratio, so a single global increment is pinned by
//! the finest cell while a one-stage per-cell sweep diverges on the same
//! field.

use crate::cutcell_planar_geom::PlanarCutGeom;
use crate::grid2d::Grid2d;
use crate::hllc2d::{hllc_flux, FacePrim, Flux4};
use crate::state2d::{cons_to_prim2d, ConservedState2d};
use crate::thermo::ThermoModel;
use crate::{Boundaries2d, Error};

/// the fluid's primitive fields: the velocity components, the internal
/// energy, the pressure and the sound speed.
type CutPrimitives = (Vec<f64>, Vec<f64>, Vec<f64>, Vec<f64>, Vec<f64>);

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

/// the per-cell increments the cut step makes, without applying them.
///
/// the increments are per unit cell volume already, so the caller can
/// apply them at any increment it likes. `dts` gives each cell's own
/// increment; a uniform march passes the same value everywhere.
struct CutIncrements {
    drho: Vec<f64>,
    dmx: Vec<f64>,
    dmy: Vec<f64>,
    de: Vec<f64>,
}

/// the fluid's pressure, internal energy and sound speed on the cut mesh.
fn cut_primitives(
    state: &ConservedState2d,
    g: &Grid2d,
    model: ThermoModel,
) -> Result<CutPrimitives, Error> {
    let n = g.nx * g.ny;
    let (u, v, et) = cons_to_prim2d(&state.rho, &state.mx, &state.my, &state.e)?;
    let mut e_int = vec![0.0; n];
    for k in 0..n {
        e_int[k] = et[k] - 0.5 * (u[k] * u[k] + v[k] * v[k]);
    }
    let p = crate::thermo::pressure(model, &state.rho, &e_int, &u, &v)?;
    let a = crate::thermo::sound_speed(model, &state.rho, &et, &u, &v)?;
    Ok((u, v, e_int, p, a))
}

/// the global scalars the step's operator evaluation reads besides the
/// state itself: the field's largest per-cell increment (the
/// characteristic boundary's relaxation time) and the reference lengths
/// its ghosts relax over. a serial march derives them from its own grid
/// and increments; the windowed mpi lane injects the full-domain values
/// so its ghosts answer exactly what the serial march answers.
#[derive(Clone, Copy)]
pub struct CutStepRefs {
    pub dt_face: f64,
    pub l_ref_x: f64,
    pub l_ref_y: f64,
}

/// the cut step's increments over one evaluation of the operator.
///
/// the open-face fluxes carry the exact fluid apertures, the wall flux
/// joins the divergence with the same outward sign, and the no-slip
/// wall's viscous traction is added after the volume scale because it is
/// already divided by the cell's fluid area.
#[allow(clippy::too_many_arguments)]
fn cut_increments(
    state: &ConservedState2d,
    g: &Grid2d,
    cut: &PlanarCutGeom,
    model: ThermoModel,
    muscl: bool,
    bc: &Boundaries2d,
    nthreads: usize,
    mu: f64,
    dts: &[f64],
) -> Result<CutIncrements, Error> {
    // the characteristic boundary's relaxation uses the field's largest
    // pseudo-time step, which is the face's own increment at the cells
    // that march slowest.
    let dt_face = dts.iter().copied().fold(0.0f64, f64::max);
    let refs = CutStepRefs {
        dt_face,
        l_ref_x: g.faces_x[g.nx] - g.faces_x[0],
        l_ref_y: g.faces_y[g.ny] - g.faces_y[0],
    };
    cut_increments_with_refs(state, g, cut, model, muscl, bc, nthreads, mu, dts, &refs)
}

#[allow(clippy::too_many_arguments)]
#[allow(clippy::type_complexity)]
fn cut_increments_with_refs(
    state: &ConservedState2d,
    g: &Grid2d,
    cut: &PlanarCutGeom,
    model: ThermoModel,
    muscl: bool,
    bc: &Boundaries2d,
    nthreads: usize,
    mu: f64,
    dts: &[f64],
    refs: &CutStepRefs,
) -> Result<CutIncrements, Error> {
    let gamma = gamma_of(model)?;
    let (nx, ny) = (g.nx, g.ny);
    let n = nx * ny;
    let (u, v, e_int, p, _a) = cut_primitives(state, g, model)?;

    let (fx, fy) = crate::axi::compute_axi_fluxes_with_refs(
        model,
        state,
        g,
        muscl,
        bc,
        &p,
        &e_int,
        None,
        nthreads,
        None,
        refs.dt_face,
        refs.l_ref_x,
        refs.l_ref_y,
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

    // the viscous stress the fluid carries between its own neighbouring
    // fluid cells. the result is a force per unit fluid area, so it is
    // added after the volume scale rather than multiplied by it.
    // the diagnostic gate separates the interior viscous term from the
    // wall traction, so a divergence can be attributed to one of them.
    let interior_viscous = if mu > 0.0 {
        Some(
            crate::cutcell_planar_interior_viscous::planar_cut_interior_viscous_momentum(
                state, g, cut, mu,
            )?,
        )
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
            let dt = dts[k];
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
            // the interior viscous stress is already divided by the cell's
            // own fluid area, so it joins the wall traction on the same
            // footing: a force per unit area, multiplied by the increment.
            let (int_mx, int_my) = match &interior_viscous {
                Some(t) => t[k],
                None => (0.0, 0.0),
            };
            drho[k] = -scale * (face_mass + wall_mass);
            dmx[k] = -scale * (face_mx + wall_mx) + dt * (vis_mx + int_mx);
            dmy[k] = -scale * (face_my + wall_my) + dt * (vis_my + int_my);
            // a stationary no-slip wall does no work, so the wall's
            // viscous contribution to the energy flux is zero.
            de[k] = -scale * (face_e + wall_e);
        }
    }
    Ok(CutIncrements { drho, dmx, dmy, de })
}

/// the per-cell increment the cut lane's steady march uses.
///
/// the acoustic bound follows the cell's own width, and the diffusive
/// bound follows the cell's own kinematic viscosity.
///
/// the cut update divides by the cell's fluid area, so a cell holding a
/// small fraction of its volume sees its increment amplified by the
/// inverse of that fraction. the increment therefore also has to fit
/// inside the fraction: a cell holding a tenth of its volume cannot take
/// a full cell's increment without overshooting. this is the same
/// constraint the axisymmetric cut lane carries, and without it the
/// sliver cells along the wall blow up within one sweep. the volume
/// bound is the acoustic bound scaled by the cell's own fluid fraction.
pub fn planar_cut_local_dts(
    state: &ConservedState2d,
    g: &Grid2d,
    cut: &PlanarCutGeom,
    model: ThermoModel,
    cfl: f64,
    mu: f64,
) -> Result<Vec<f64>, Error> {
    let n = g.nx * g.ny;
    let (u, _v, _e_int, _p, a) = cut_primitives(state, g, model)?;
    let mut out = vec![0.0; n];
    for k in 0..n {
        if cut.vol[k] <= 0.0 {
            continue;
        }
        let (i, j) = (k % g.nx, k / g.nx);
        let h = g.dxs[i].min(g.dys[j]);
        let speed = u[k].abs() + a[k];
        let dt_ac = cfl * h / speed.max(1.0e-9);
        let dt = if mu > 0.0 {
            let rho = state.rho[k].max(1.0e-6);
            let nu = mu / rho;
            dt_ac.min(0.25 * h * h / nu.max(1.0e-14))
        } else {
            dt_ac
        };
        // the volume bound: the cell's increment scales with the inverse
        // of its fluid fraction, so the fraction caps the increment.
        out[k] = dt * cut.vol[k].clamp(0.0, 1.0);
    }
    Ok(out)
}

/// the global physical step for the cut lane.
///
/// the step comes from the full-cell wave speeds, so the clock advances
/// at the rate the bulk of the field takes. the per-cell increments carry
/// their own volume-fraction bound inside the update.
pub fn planar_cut_global_dt(
    state: &ConservedState2d,
    g: &Grid2d,
    cut: &PlanarCutGeom,
    model: ThermoModel,
    cfl: f64,
    mu: f64,
) -> Result<f64, Error> {
    let n = g.nx * g.ny;
    if cut.nx != g.nx || cut.ny != g.ny || cut.vol.len() != n {
        return Err(Error::InvalidArgs);
    }
    let (u, _v, _e_int, _p, a) = cut_primitives(state, g, model)?;
    let mut dt = f64::INFINITY;
    for j in 0..g.ny {
        for i in 0..g.nx {
            let k = j * g.nx + i;
            if cut.vol[k] <= 0.0 {
                continue;
            }
            let h = g.dxs[i].min(g.dys[j]);
            let speed = u[k].abs() + a[k];
            let dt_ac = cfl * h / speed.max(1.0e-12);
            let dt_cell = if mu > 0.0 {
                let rho = state.rho[k].max(1.0e-6);
                let nu = mu / rho;
                dt_ac.min(0.25 * h * h / nu.max(1.0e-14))
            } else {
                dt_ac
            };
            dt = dt.min(dt_cell);
        }
    }
    if !dt.is_finite() {
        return Err(Error::InvalidArgs);
    }
    Ok(dt)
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
    let n = g.nx * g.ny;
    let (_u, _v, _e_int, _p, a) = cut_primitives(state, g, model)?;
    let mut dt = f64::INFINITY;
    for j in 0..g.ny {
        for i in 0..g.nx {
            let k = j * g.nx + i;
            if cut.vol[k] <= 0.0 {
                continue;
            }
            let speed = u_abs(state, k) + a[k];
            let local = cfl * (g.dxs[i].min(g.dys[j])) / speed.max(1.0e-12);
            dt = dt.min(local);
        }
    }
    if !dt.is_finite() {
        return Err(Error::InvalidArgs);
    }
    let dts = vec![dt; n];
    let inc = cut_increments(state, g, cut, model, muscl, bc, nthreads, mu, &dts)?;
    let mut resid = 0.0f64;
    for k in 0..n {
        if cut.vol[k] <= 0.0 {
            continue;
        }
        state.rho[k] += inc.drho[k];
        state.mx[k] += inc.dmx[k];
        state.my[k] += inc.dmy[k];
        state.e[k] += inc.de[k];
        resid = resid
            .max(inc.drho[k].abs())
            .max(inc.dmx[k].abs())
            .max(inc.dmy[k].abs())
            .max(inc.de[k].abs());
    }
    Ok((dt, resid))
}

/// the absolute x velocity of a cell.
fn u_abs(state: &ConservedState2d, k: usize) -> f64 {
    (state.mx[k] / state.rho[k].max(1.0e-12)).abs()
}

/// one two-stage heun sweep of the planar cut-cell lane.
///
/// each cell advances at its own increment, and the operator is evaluated
/// twice: once at the current state and once at the state the first stage
/// produced. the sweep then averages the two. the one-stage per-cell form
/// diverges on the showcase's graded mesh, where this one holds its
/// density ratio, so the cut lane takes the two-stage form.
///
/// returns the smallest cell increment for progress accounting.
#[allow(clippy::too_many_arguments)]
pub fn advance2d_planar_cut_heun(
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
    let dts = planar_cut_local_dts(state, g, cut, model, cfl, mu)?;
    let dt_min = dts.iter().cloned().fold(f64::INFINITY, f64::min);
    if !dt_min.is_finite() {
        return Err(Error::InvalidArgs);
    }
    // the physical step is the global acoustic step, not the smallest
    // per-cell increment. a cut cell's increment is capped by its own
    // fluid fraction, so the smallest per-cell increment belongs to a
    // sliver cell and is many orders of magnitude below the step the
    // rest of the field takes. reporting that as the clock would advance
    // the physical time at a millionth of the field's own rate.
    //
    // the axisymmetric cut lane reports the same thing: its clock comes
    // from the full-cell wave speeds, and the small cells ride the
    // redistribution instead of shrinking it.
    let dt_physical = planar_cut_global_dt(state, g, cut, model, cfl, mu)?;
    let refs = CutStepRefs {
        dt_face: dts.iter().copied().fold(0.0f64, f64::max),
        l_ref_x: g.faces_x[g.nx] - g.faces_x[0],
        l_ref_y: g.faces_y[g.ny] - g.faces_y[0],
    };
    let resid = heun_core(state, g, cut, model, muscl, bc, nthreads, mu, &dts, &refs)?;
    Ok((dt_physical, resid))
}

/// the two-stage sweep itself, given the per-cell increments and the
/// global scalars the caller derived. [`advance2d_planar_cut_heun`] feeds
/// them from its own grid and state; the windowed mpi lane feeds the
/// full-domain values so its operator evaluation answers exactly what the
/// serial march answers on the same state. the arithmetic below is the
/// serial lane's, untouched: every rank's window applies these steps to
/// its owned columns bit for bit.
#[allow(clippy::too_many_arguments)]
pub(crate) fn cut_heun_step_with(
    state: &mut ConservedState2d,
    g: &Grid2d,
    cut: &PlanarCutGeom,
    model: ThermoModel,
    muscl: bool,
    bc: &Boundaries2d,
    nthreads: usize,
    mu: f64,
    dts: &[f64],
    refs: &CutStepRefs,
) -> Result<(), Error> {
    if cut.nx != g.nx || cut.ny != g.ny || cut.vol.len() != g.nx * g.ny {
        return Err(Error::InvalidArgs);
    }
    if dts.len() != g.nx * g.ny {
        return Err(Error::InvalidArgs);
    }
    let _ = heun_core(state, g, cut, model, muscl, bc, nthreads, mu, dts, refs)?;
    Ok(())
}

#[allow(clippy::too_many_arguments)]
fn heun_core(
    state: &mut ConservedState2d,
    g: &Grid2d,
    cut: &PlanarCutGeom,
    model: ThermoModel,
    muscl: bool,
    bc: &Boundaries2d,
    nthreads: usize,
    mu: f64,
    dts: &[f64],
    refs: &CutStepRefs,
) -> Result<f64, Error> {
    let n = g.nx * g.ny;
    let mut s1 = state.clone();
    let inc1 = cut_increments_with_refs(&s1, g, cut, model, muscl, bc, nthreads, mu, dts, refs)?;
    apply_increments(&mut s1, g, cut, &inc1);
    let inc2 = cut_increments_with_refs(&s1, g, cut, model, muscl, bc, nthreads, mu, dts, refs)?;
    apply_increments(&mut s1, g, cut, &inc2);
    let mut resid = 0.0f64;
    for k in 0..n {
        if cut.vol[k] <= 0.0 {
            continue;
        }
        state.rho[k] = 0.5 * state.rho[k] + 0.5 * s1.rho[k];
        state.mx[k] = 0.5 * state.mx[k] + 0.5 * s1.mx[k];
        state.my[k] = 0.5 * state.my[k] + 0.5 * s1.my[k];
        state.e[k] = 0.5 * state.e[k] + 0.5 * s1.e[k];
        // the averaged state needs the positivity floor too. the two
        // stages can straddle zero in a sliver cell, so their average
        // can land below the density floor even when each stage passed.
        floor_state(state, k);
        resid = resid
            .max(inc1.drho[k].abs())
            .max(inc1.dmx[k].abs())
            .max(inc1.dmy[k].abs())
            .max(inc1.de[k].abs())
            .max(inc2.drho[k].abs())
            .max(inc2.dmx[k].abs())
            .max(inc2.dmy[k].abs())
            .max(inc2.de[k].abs());
    }
    Ok(resid)
}

/// apply one set of cut increments to the fluid cells.
///
/// the increments already carry their own cell increment, because the
/// per-cell increment enters the divergence scale, so the apply step
/// only adds them.
fn apply_increments(
    state: &mut ConservedState2d,
    g: &Grid2d,
    cut: &PlanarCutGeom,
    inc: &CutIncrements,
) {
    for k in 0..g.nx * g.ny {
        if cut.vol[k] <= 0.0 {
            continue;
        }
        state.rho[k] += inc.drho[k];
        state.mx[k] += inc.dmx[k];
        state.my[k] += inc.dmy[k];
        state.e[k] += inc.de[k];
        floor_state(state, k);
    }
}

/// the positivity floor the local-time-stepping lanes need: a cell that
/// steps past its own density or energy floor would poison the closure
/// that reads it.
fn floor_state(state: &mut ConservedState2d, k: usize) {
    if !(state.rho[k].is_finite() && state.rho[k] > 0.0) {
        state.rho[k] = 1.0e-10;
        state.mx[k] = 0.0;
        state.my[k] = 0.0;
        state.e[k] = 1.0e-6;
        return;
    }
    let rho = state.rho[k].max(1.0e-12);
    let ke = crate::state2d::specific_kinetic_energy(rho, state.mx[k], state.my[k]);
    if !state.e[k].is_finite() || state.e[k] / rho - ke < 1.0e-9 {
        state.e[k] = ke * state.rho[k] + 1.0e-9;
    }
}
