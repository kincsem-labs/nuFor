//! the serial planar march loop, extracted from `run_case_2d` in
//! `main.rs` (the main.rs decomposition, brick 3).
//!
//! this is a byte-identical move: the loop below is the same code that
//! ran inline in `main.rs`, taken verbatim so the arithmetic and the
//! output are unchanged. the lane fn owns the loop and returns its
//! outcome (the `ok` flag plus the final state, time, step count,
//! combustion state, species state, turbulence field, park field, and
//! grid); the caller keeps the exit-code and stand-down discipline
//! (`mpi_shutdown` / `return`) in `run_case_2d`.
//!
//! this is the oracle loop: every other exact guard (mpi_cli_cut_parity,
//! mpi_cli_body_seam) compares the mpi lanes against the results this
//! loop produces, so a drift here would surface as those compares
//! failing. the move keeps the kernel call sequence, the termination
//! checks, the `t`/`steps` updates, the `ok`-flag handling, and the
//! interval-snapshot writes exactly as they were.

use crate::case_dir;
use crate::catalytic_wall_choice;
use crate::keep_numbered_snapshot;
use crate::progress;
use crate::progress_readout;
use crate::termination::Termination2d;
use crate::wall_duty_sample;
use crate::write_case_vtk2d_model;
use crate::write_run_log_2d;
use crate::write_wall_duty_row;
use crate::CaseBodyFns;
use crate::WALL_DUTY_STRIDE;
use nufor_config::CaseConfig;
use nufor_core::combustion_march::CombustionState;
use nufor_core::cutcell_planar_geom::PlanarCutGeom;
use nufor_core::park2t;
use nufor_core::park2t::Park2tState;
use nufor_core::species::SpeciesState;
use nufor_core::{
    advance2d_model_rk2, advance2d_model_visc_rk2, advance2d_sa_model_rk2, apply_solid_fn,
    apply_solid_ref, write_restart2d, write_restart2d_aux, write_restart2d_species, Boundaries2d,
    ConservedState2d, Grid2d, Restart2dMeta, Sponge, SpongeTarget, ThermoModel, TurbState,
};
use std::path::Path;
use std::time::Instant;

/// march the serial planar lane: every 2d kernel family the serial path
/// serves (combustion viscous/inviscid, park5 viscous/inviscid, planar
/// cut heun, sa, lts heun, model viscous, model rk2), one step per
/// iteration, with the solid fill, sponge relax, park2t substep,
/// residual tracking, progress heartbeat, wall duty, and interval
/// outputs riding the loop.
///
/// every value the loop reads is a parameter; the only `main.rs` items
/// it names are the march-summary and output helpers it calls, which
/// come in through the crate root. the caller owns the termination
/// tracker and the progress heartbeat (passed as `&mut`, updated in
/// place) and keeps them after the march for the summary lines. `st`,
/// `t`, `steps`, `combustion_state`, `park5_species`, `turb`, `park`,
/// and `g` are moved in and returned so the caller can keep working on
/// them.
#[allow(clippy::too_many_arguments, clippy::type_complexity)]
pub fn march(
    mut st: ConservedState2d,
    mut t: f64,
    mut steps: usize,
    mut combustion_state: Option<CombustionState>,
    mut park5_species: Option<SpeciesState>,
    mut turb: Option<TurbState>,
    mut park: Park2tState,
    term: &mut Termination2d,
    prog: &mut Option<progress::Progress>,
    g: Grid2d,
    bc: Boundaries2d,
    body: Option<CaseBodyFns>,
    planar_cut: Option<PlanarCutGeom>,
    sponge: Option<(Sponge, SpongeTarget)>,
    park_solid: Vec<bool>,
    fs_ref: Option<(f64, f64, f64)>,
    band_no_slip: bool,
    visc_no_slip: bool,
    park_lane: bool,
    combustion_react: bool,
    cfl: f64,
    gamma: f64,
    model: ThermoModel,
    restart_step: u64,
    t0: &Instant,
    cfg: &CaseConfig,
    path: &str,
) -> (
    bool,
    ConservedState2d,
    f64,
    usize,
    Option<CombustionState>,
    Option<SpeciesState>,
    Option<TurbState>,
    Park2tState,
    Grid2d,
) {
    let mut ok = true;
    loop {
        if !term.keep_going(t, steps) {
            break;
        }
        // the pre-step state: the residual is the change the step made,
        // so it has to be measured against the field the step started
        // from.
        term.snapshot(&st);
        let stepped = if let Some(sp) = combustion_state.as_mut() {
            let mu_case = cfg.physics.mu.unwrap_or(0.0);
            if mu_case > 0.0 {
                let tw = cfg.physics.wall_temperature.unwrap_or(0.0);
                nufor_core::combustion_viscous::advance2d_combustion_visc_rk2(
                    &mut st,
                    sp,
                    &g,
                    cfl,
                    true,
                    &bc,
                    tw,
                    cfg.numerics.threads,
                    combustion_react,
                )
            } else {
                nufor_core::combustion_march::advance2d_combustion_rk2(
                    &mut st,
                    sp,
                    &g,
                    cfl,
                    true,
                    &bc,
                    cfg.numerics.threads,
                    combustion_react,
                )
            }
        } else if let Some(sp) = park5_species.as_mut() {
            // the park5 lane first: a park5 case with mu > 0 routes to
            // the species viscous march, and the generic mu branch below
            // must never see a park5 model (it rejects it).
            let mu_case = cfg.physics.mu.unwrap_or(0.0);
            if mu_case > 0.0 {
                let tw = cfg.physics.wall_temperature.unwrap_or(0.0);
                let cat = match catalytic_wall_choice(cfg) {
                    Ok(cat) => cat,
                    Err(msg) => {
                        eprintln!("{msg}");
                        ok = false;
                        break;
                    }
                };
                nufor_core::species_march::advance2d_park5_visc_rk2(
                    &mut st,
                    sp,
                    &g,
                    cfl,
                    true,
                    &bc,
                    tw,
                    cat,
                    cfg.numerics.threads,
                    body.as_ref()
                        .map(|b| b.0.as_ref() as &dyn Fn(f64, f64) -> f64),
                )
            } else {
                nufor_core::species_march::advance2d_park5_rk2(
                    &mut st,
                    sp,
                    &g,
                    cfl,
                    true,
                    &bc,
                    cfg.numerics.threads,
                    body.as_ref()
                        .map(|b| b.0.as_ref() as &dyn Fn(f64, f64) -> f64),
                )
            }
        } else if let Some(cut) = planar_cut.as_ref() {
            // the planar cut-cell lane. the wall is an exact embedded
            // boundary, so the open faces carry the real fluid apertures
            // and the no-slip wall's traction enters the cut cells'
            // momentum update directly.
            //
            // the cut lane and the sa turbulence lane do not combine yet:
            // the sa closure needs the staircase's crossed faces, and the
            // cut lane brings its own immersed boundary. a case that asks
            // for both says so, and the run refuses rather than
            // pretending.
            if turb.is_some() {
                eprintln!("the planar cut-cell lane does not serve sa turbulence");
                ok = false;
                break;
            }
            let mu_cut = cfg.physics.mu.unwrap_or(0.0);
            // the cut lane always takes the two-stage heun form with the
            // per-cell increments, regardless of the case's local time
            // stepping flag.
            //
            // a cut cell's update is divided by its own fluid area, so
            // the increment has to fit inside the cell's volume
            // fraction. a single global increment cannot serve a mesh
            // whose cells hold different fractions of fluid, and the
            // one-stage per-cell form diverges on the showcase's graded
            // mesh even with the volume bound. the heun form is the cut
            // lane's production path.
            nufor_core::cutcell_planar_march::advance2d_planar_cut_heun(
                &mut st,
                &g,
                cut,
                model,
                cfl,
                cfg.numerics.reconstruction == nufor_config::Reconstruction::Muscl,
                &bc,
                cfg.numerics.threads,
                mu_cut,
            )
        } else if let Some(mu0) = cfg.physics.mu {
            if mu0 > 0.0 {
                let tw = cfg.physics.wall_temperature.unwrap_or(0.0);
                if let Some(tb) = turb.as_mut() {
                    advance2d_sa_model_rk2(
                        &mut st,
                        tb,
                        &g,
                        model,
                        cfl,
                        true,
                        &bc,
                        mu0,
                        273.15,
                        110.4,
                        tw,
                        cfg.numerics.threads,
                        body.as_ref()
                            .map(|b| b.0.as_ref() as &dyn Fn(f64, f64) -> f64),
                    )
                    .map(|dt| (dt, 0.0))
                } else if cfg.numerics.local_time_stepping {
                    // steady-state acceleration: per-cell increments, so
                    // only the converged state is meaningful.
                    nufor_core::advance2d_model_visc_lts_heun(
                        &mut st,
                        &g,
                        model,
                        cfl,
                        true,
                        &bc,
                        mu0,
                        273.15,
                        110.4,
                        cfg.physics.pr,
                        tw,
                        cfg.numerics.threads,
                        body.as_ref()
                            .map(|b| b.0.as_ref() as &dyn Fn(f64, f64) -> f64),
                    )
                    .map(|(dt, _)| (dt, 0.0))
                } else {
                    // sutherland reference: air at 273.15 K with S = 110.4 K.
                    advance2d_model_visc_rk2(
                        &mut st,
                        &g,
                        model,
                        cfl,
                        true,
                        &bc,
                        mu0,
                        273.15,
                        110.4,
                        cfg.physics.pr,
                        tw,
                        cfg.numerics.threads,
                        body.as_ref()
                            .map(|b| b.0.as_ref() as &dyn Fn(f64, f64) -> f64),
                    )
                    .map(|(dt, _)| (dt, 0.0))
                }
            } else {
                advance2d_model_rk2(
                    &mut st,
                    &g,
                    model,
                    cfl,
                    true,
                    &bc,
                    cfg.numerics.threads,
                    body.as_ref()
                        .map(|b| b.0.as_ref() as &dyn Fn(f64, f64) -> f64),
                )
            }
        } else {
            advance2d_model_rk2(
                &mut st,
                &g,
                model,
                cfl,
                true,
                &bc,
                cfg.numerics.threads,
                body.as_ref()
                    .map(|b| b.0.as_ref() as &dyn Fn(f64, f64) -> f64),
            )
        };
        match stepped {
            Ok((dt, _)) => t += dt,
            Err(e) => {
                eprintln!("solver error at step {steps}: {e}");
                ok = false;
                break;
            }
        }
        // the cut lane owns the wall itself: its cut cells hold live
        // fluid, so the staircase's per-step solid fill would overwrite
        // the very cells the cut step just advanced.
        if let Some((dist, normal)) = &body {
            if planar_cut.is_none() {
                if let Some((rho_fs, p_fs, _u_fs)) = fs_ref {
                    apply_solid_ref(
                        &mut st,
                        &g,
                        dist.as_ref(),
                        normal.as_ref(),
                        gamma,
                        Some((rho_fs, p_fs)),
                        band_no_slip,
                    );
                } else {
                    apply_solid_fn(&mut st, &g, dist.as_ref(), normal.as_ref(), gamma);
                }
            }
        }
        if let Some((sp, target)) = &sponge {
            let dt_last = match stepped {
                Ok((dt, _)) => dt,
                Err(_) => 0.0,
            };
            sp.relax(&mut st, &g, target, dt_last);
        }
        if park_lane {
            let dt_last = match stepped {
                Ok((dt, _)) => dt,
                Err(_) => break,
            };
            park2t::park2t_substep(&mut st, &mut park, &g, gamma, dt_last, &park_solid, false)
                .map_err(|e| eprintln!("park2t substep error: {e}"))
                .ok();
        }
        // the residual is the change the step made to the conserved
        // field, measured against the field the step started from. it
        // is measured after the solid fill and the park2t substep, so
        // it covers everything the step wrote rather than the
        // inviscid stage alone.
        term.measure(&st);
        steps += 1;
        if let Some(p) = prog.as_mut() {
            let dt_last = match stepped {
                Ok((dt, _)) => dt,
                Err(_) => 0.0,
            };
            // the cae readout rides the emit cadence only: on the steps
            // the heartbeat actually samples, integrate the surface
            // forces and the peak wall heat flux. off steps pay a
            // branch and nothing else. the cadence emits at step 1
            // then every 50th (1, 51, 101, ...), so the same gate
            // keeps the readout aligned with a kept sample.
            if steps % 50 == 1 {
                // the cadence sample: full extrema scan plus the cae
                // readout, then the heavy tick.
                let extra = progress_readout(
                    cfg,
                    &g,
                    &st,
                    &body,
                    model,
                    park5_species.as_ref(),
                    combustion_state.as_ref(),
                    visc_no_slip,
                    term.residual(),
                    planar_cut.as_ref(),
                );
                p.tick(steps as u64, t, dt_last, &st, extra);
            } else {
                // every other step: refresh the header the progress
                // box reads, without walking the field.
                p.step_tick(steps as u64, t, dt_last);
            }
        }
        if steps % 200 == 0 {
            eprintln!(
                "step {steps} t={t:.4} wall={:.1}s",
                t0.elapsed().as_secs_f64()
            );
        }
        // the wall duty is the bracket's discriminating observable. it
        // costs a wall stencil walk, so it rides the kept sample's
        // fifty step cadence rather than every step, and it does NOT
        // wait for the vtk interval: the interval is an output choice,
        // and the duty's cadence belongs to the measurement, not to the
        // output volume.
        if steps % WALL_DUTY_STRIDE == 0 {
            if let Some(sample) = wall_duty_sample(cfg, &st, &g, combustion_state.as_ref()) {
                write_wall_duty_row(&case_dir(path), steps, t, &sample);
            }
        }
        // interval snapshots: a long march should not lose everything
        // when a late step goes bad; the interval vtk keeps the last
        // checkpoint on disk (same name as the final write).
        let iv = cfg.output.interval_steps as usize;
        if iv > 0 && steps % iv == 0 {
            let rc = write_case_vtk2d_model(
                path,
                &cfg.metadata.name,
                &g,
                &st,
                model,
                park5_species.as_ref(),
                combustion_state.as_ref(),
            );
            if rc != 0 {
                eprintln!("interval output failed at step {steps}");
            }
            if cfg.output.keep_interval_fields {
                keep_numbered_snapshot(path, &cfg.metadata.name, steps, t);
            }
            // the run-log ride-along is the expensive half of the
            // interval write (it walks the field again); keep it on
            // the 200-step cadence even when the vtk writes faster.
            if steps % 200 == 0 {
                write_run_log_2d(
                    cfg,
                    path,
                    &g,
                    &st,
                    model,
                    park5_species.as_ref(),
                    combustion_state.as_ref(),
                    steps,
                    t,
                    t0.elapsed().as_secs_f64(),
                );
                let dst = case_dir(path).join("run-log-last.txt");
                let _ = std::fs::rename(case_dir(path).join("run-log.txt"), dst);
            }
            // the checkpoint rides the interval cadence: a march that runs
            // for hours must be resumable after a kill, not only after a
            // clean finish. the final write below stays as the last word.
            if let Some(rpath) = &cfg.time.restart_out {
                let meta = Restart2dMeta {
                    nx: g.nx,
                    ny: g.ny,
                    mesh_faces: Some(g.faces_x.clone()),
                    mesh_faces_y: Some(g.faces_y.clone()),
                    gamma,
                    time: t,
                    step: restart_step + steps as u64,
                };
                let wr = match (&turb, park5_species.as_ref()) {
                    (_, Some(sp)) => write_restart2d_species(Path::new(rpath), &st, meta, &sp.y),
                    (Some(tb), None) => {
                        write_restart2d_aux(Path::new(rpath), &st, meta, &tb.nu_tilde)
                    }
                    (None, None) => write_restart2d(Path::new(rpath), &st, meta),
                };
                if let Err(e) = wr {
                    eprintln!("interval restart write error at step {steps}: {e}");
                }
            }
        }
    }
    (
        ok,
        st,
        t,
        steps,
        combustion_state,
        park5_species,
        turb,
        park,
        g,
    )
}
