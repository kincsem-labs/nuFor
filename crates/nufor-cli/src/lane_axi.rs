//! the axisymmetric march loop, extracted from `run_case_axi` in
//! `main.rs` (the main.rs decomposition, brick 2).
//!
//! this is a byte-identical move: the loop below is the same code that
//! ran inline in `main.rs`, taken verbatim so the arithmetic and the
//! output are unchanged. the lane fn owns the loop and returns its
//! outcome (the `ok` flag plus the final state, time, step count, feed
//! draw total, combustion state, and grid); the caller keeps the
//! exit-code and stand-down discipline (`mpi_shutdown` / `return`) in
//! `run_case_axi`.

use crate::case_dir;
use crate::combustion_fill;
use crate::combustion_lane;
use crate::inlet_column_mean_pressure;
use crate::keep_numbered_snapshot;
use crate::progress;
use crate::progress_readout;
use crate::spray_wiring::SprayLeg;
use crate::termination::Termination2d;
use crate::wall_duty_sample;
use crate::wall_options;
use crate::write_case_vtk2d_model;
use crate::write_run_log_2d;
use crate::write_wall_duty_row;
use crate::CaseBodyFns;
use crate::FeedTankSample;
use crate::WALL_DUTY_STRIDE;
use nufor_config::{CaseConfig, ReservoirModulation};
use nufor_core::combustion_march::CombustionState;
use nufor_core::cutcell_axi_geom::AxiCutGeom;
use nufor_core::feed_system::TankFeed;
use nufor_core::settle::SettleWatch;
use nufor_core::{
    advance2d_axi_lts, advance2d_axi_rk2, apply_solid_combustion, apply_solid_fn, Bc2d,
    Boundaries2d, ConservedState2d, Grid2d, ThermoModel,
};
use std::sync::Arc;
use std::time::Instant;

/// march the axisymmetric lane: the euler_axi kernels (staircase,
/// viscous, combustion, cut-cell, and the engine-cut mpi windowed
/// step), one step per iteration, with the tank feed, harmonic drive,
/// spray leg, settle watcher, and interval outputs riding the loop.
///
/// every value the loop reads is a parameter; the only `main.rs` items
/// it names are the march-summary and output helpers it calls, which
/// come in through the crate root. the caller owns the termination
/// tracker, the settle watcher, and the progress heartbeat (passed as
/// `&mut`, updated in place) and keeps them after the march for the
/// summary lines. `st`, `t`, `steps`, `feed_draw_total`,
/// `combustion_state`, and `g` are moved in and returned so the caller
/// can keep working on them.
#[allow(clippy::too_many_arguments)]
pub fn march(
    mut st: ConservedState2d,
    mut t: f64,
    mut steps: usize,
    mut feed_draw_total: f64,
    term: &mut Termination2d,
    settle_watch: &mut SettleWatch,
    prog: &mut Option<progress::Progress>,
    g: Grid2d,
    model: ThermoModel,
    cfl: f64,
    gamma: f64,
    is_root: bool,
    engine_mpi: bool,
    combustion_react: bool,
    cfg: &CaseConfig,
    path: &str,
    t0: &Instant,
    body: Option<CaseBodyFns>,
    cut_geom: Option<AxiCutGeom>,
    settle_solid: Option<Arc<Vec<bool>>>,
    mut bc: Boundaries2d,
    drive_modulation: Option<ReservoirModulation>,
    drive_base: Option<(f64, f64)>,
    solid_rho_p: (f64, f64),
    mut solid_fill_cache: Option<Vec<f64>>,
    mut combustion_state: Option<CombustionState>,
    spray_leg: &mut Option<SprayLeg>,
    tank_slot: &mut Option<TankFeed>,
    mut feed_prev_t: f64,
    feed_trajectory: &mut Vec<FeedTankSample>,
) -> (
    bool,
    ConservedState2d,
    f64,
    usize,
    f64,
    Option<CombustionState>,
    Grid2d,
) {
    let mut ok = true;
    loop {
        if !term.keep_going(t, steps) || settle_watch.should_break() {
            break;
        }
        // the harmonic drive: rewrite the reservoir's stagnation state for
        // this step's ghost build, which reads pt and rho_t fresh from the
        // boundary every step. the factor is exactly 1.0 off the drive
        // window and at zero amplitude, and the write is skipped then, so
        // the unforced march never touches the reservoir and stays
        // bit-identical to the run with no modulation at all. the drive
        // and the tank feed cannot combine (the validator rejects the
        // pairing), so this and the tank step below never fight over pt.
        if let (Some(modu), Some((pt_base, rho_base))) = (drive_modulation, drive_base) {
            let factor = nufor_core::feed_system::reservoir_modulation_factor(
                modu.amplitude,
                modu.frequency_hz,
                modu.start_time,
                modu.stop_time,
                t,
            );
            if let Bc2d::ReservoirInflowRealGas { pt, rho_t, .. } = &mut bc.west {
                if factor != 1.0 {
                    // the drive is on: modulate the stagnation state. the
                    // temperature and the composition stay fixed, so the
                    // density follows the pressure at fixed temperature.
                    *pt = pt_base * factor;
                    *rho_t = rho_base * factor;
                } else if *pt != pt_base || *rho_t != rho_base {
                    // the drive is off (or has crossed zero) but the
                    // reservoir still holds the last modulated value: put
                    // the base state back, so the drive-off phase marches
                    // the unforced reservoir. at zero amplitude the factor
                    // is always 1.0 and the reservoir was never written,
                    // so this branch never fires and the march is untouched.
                    *pt = pt_base;
                    *rho_t = rho_base;
                }
            }
        }
        term.snapshot(&st);
        // the viscosity scale is computed BEFORE the mutable borrows: it
        // needs the state and the composition, and the march needs both
        // mutably.
        let vis_scale_pre = match (&st, &combustion_state) {
            (_, Some(spec)) => nufor_core::cutcell_viscous::viscosity_scale(
                &st,
                spec,
                cfg.physics.mu.unwrap_or(0.0),
            ),
            _ => 1.0,
        };
        let stepped_axi = if let Some(sp) = combustion_state.as_mut() {
            // the CUT-CELL lane. the staircase quantises the throat's
            // area to whole radial rows and the marched gas pays for it
            // with a lost total pressure, so the wall can instead be
            // resolved by real apertures: each cell cut against the
            // body's exact signed distance function.
            //
            // the cut-cell lane and the viscous lane do not combine
            // yet: the viscous wall stencil wants the staircase's
            // crossed faces, and the cut-cell lane brings its own
            // immersed-boundary flux. a case that asks for both says
            // so, and the run refuses rather than pretending.
            let mu_case = cfg.physics.mu.unwrap_or(0.0);
            let cut_wall = cfg.physics.wall_representation.as_deref() == Some("cut");
            if cut_wall {
                let cut = cut_geom.as_ref().expect("the cut geometry was built above");
                // the windowed engine lane under mpirun; the serial
                // kernel otherwise. both call the SAME shared stage
                // functions (closures, increments, srd, guard, scaffold,
                // transport), so a byte difference between np=1 and np>=2
                // would be a wiring error, not a scheme drift.
                let stepped_cut = if engine_mpi {
                    nufor_core::cutcell_combustion_mpi::engine_cut_step_merged_rk2(
                        &mut st,
                        sp,
                        &g,
                        cut,
                        cfl,
                        // the cut lane honours the case's reconstruction order
                        // like every other lane: a case that asks for
                        // first_order gets the first-order update.
                        cfg.numerics.reconstruction == nufor_config::Reconstruction::Muscl,
                        &bc,
                        cfg.numerics.threads,
                        body.as_ref()
                            .map(|b| b.0.as_ref() as &dyn Fn(f64, f64) -> f64),
                        cfg.physics.wall_temperature.unwrap_or(0.0),
                        cfg.physics.wall_emissivity.unwrap_or(0.0),
                        cfg.physics.wall_film_coefficient.unwrap_or(0.0),
                        // the case's viscosity is an ABSOLUTE value, while
                        // the closure's is the molecule's. the scale is the
                        // ratio, so the cut-cell lane transports the gas
                        // with the viscosity the case asked for and the
                        // molecular diffusivities in proportion.
                        vis_scale_pre,
                        combustion_react,
                    )
                } else {
                    nufor_core::cutcell_combustion::advance2d_combustion_axi_cut_rk2(
                        &mut st,
                        sp,
                        &g,
                        cut,
                        cfl,
                        // the cut lane honours the case's reconstruction order
                        // like every other lane: a case that asks for
                        // first_order gets the first-order update.
                        cfg.numerics.reconstruction == nufor_config::Reconstruction::Muscl,
                        &bc,
                        cfg.numerics.threads,
                        body.as_ref()
                            .map(|b| b.0.as_ref() as &dyn Fn(f64, f64) -> f64),
                        cfg.physics.wall_temperature.unwrap_or(0.0),
                        cfg.physics.wall_emissivity.unwrap_or(0.0),
                        cfg.physics.wall_film_coefficient.unwrap_or(0.0),
                        // the case's viscosity is an ABSOLUTE value, while
                        // the closure's is the molecule's. the scale is the
                        // ratio, so the cut-cell lane transports the gas
                        // with the viscosity the case asked for and the
                        // molecular diffusivities in proportion.
                        vis_scale_pre,
                        combustion_react,
                    )
                };
                stepped_cut
            } else if mu_case > 0.0 {
                let tw = cfg.physics.wall_temperature.unwrap_or(0.0);
                nufor_core::combustion_viscous_axi::advance2d_combustion_axi_visc_rk2(
                    &mut st,
                    sp,
                    &g,
                    cfl,
                    true,
                    &bc,
                    nufor_core::combustion_viscous_axi::AxiWallOpts {
                        temperature: tw,
                        emissivity: cfg.physics.wall_emissivity.unwrap_or(0.0),
                        film_coefficient: cfg.physics.wall_film_coefficient.unwrap_or(0.0),
                        ..wall_options(cfg)
                    },
                    cfg.numerics.threads,
                    body.as_ref()
                        .map(|b| b.0.as_ref() as &dyn Fn(f64, f64) -> f64),
                    combustion_react,
                )
            } else {
                nufor_core::combustion_march::advance2d_combustion_axi_rk2(
                    &mut st,
                    sp,
                    &g,
                    cfl,
                    true,
                    &bc,
                    cfg.numerics.threads,
                    body.as_ref()
                        .map(|b| b.0.as_ref() as &dyn Fn(f64, f64) -> f64),
                    combustion_react,
                )
            }
        } else if cfg.numerics.local_time_stepping {
            advance2d_axi_lts(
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
        } else {
            advance2d_axi_rk2(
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
        let dt_step = match stepped_axi {
            Ok((dt, _)) => dt,
            Err(e) => {
                eprintln!("solver error at step {steps}: {e}");
                ok = false;
                break;
            }
        };
        t += dt_step;
        // the operator-split spray leg: the gas step has run, so the
        // parcels read the post-step gas state and the vapor they
        // compose onto the gas burns in the next step's chemistry
        // substep. the drag channel composes here too: every parcel
        // with relative velocity pushes the gas through the per-cell
        // momentum rates, and the off leg's zero parcels leave every
        // slot bitwise untouched (the no-spray baseline).
        if let (Some(leg), Some(sp)) = (spray_leg.as_mut(), combustion_state.as_mut()) {
            if let Err(e) = leg.step(&mut st, sp, &g, dt_step, combustion_lane(model)) {
                eprintln!("spray leg error at step {steps}: {e}");
                ok = false;
                break;
            }
        }
        // feed-tank coupling: sample the chamber-side pressure averaged over
        // the west (inflow) column, step the tank against it for the elapsed
        // dt, and rewrite the reservoir ghost's stagnation state for the
        // next step. off when the case declares no tank_feed.
        if let Some(tank) = tank_slot.as_mut() {
            let p_face = inlet_column_mean_pressure(&st, &g, combustion_state.as_ref());
            match tank.step(p_face, t - feed_prev_t) {
                Ok(step) => {
                    feed_prev_t = t;
                    if let Bc2d::ReservoirInflowRealGas { pt, rho_t, tt, .. } = &mut bc.west {
                        // mirror the tank state into the reservoir ghost:
                        // pt = rho_t * R_mix * tt holds by construction.
                        *pt = tank.pressure();
                        *tt = tank.t;
                        *rho_t = tank.rho;
                    }
                    feed_draw_total += step.dm;
                    feed_trajectory.push(FeedTankSample {
                        time: t,
                        p_tank: tank.pressure(),
                        rho_tank: tank.rho,
                        p_down: p_face,
                        drawn: feed_draw_total,
                    });
                }
                Err(err) => {
                    // a failed tank step is a failed run: swallowing it here
                    // left the reservoir pumping mass no reservoir could supply.
                    eprintln!("tank feed step failed at t {:e}: {}", t, err);
                    ok = false;
                    break;
                }
            }
        }
        // the cut-cell lane resolves the wall itself through real
        // apertures: a cell whose centre sits in the body can still be
        // mostly fluid, and stamping the stagnant fill onto those puts
        // a high-pressure plug inside the throat jet, so the generic
        // solid restore only runs for the staircase lanes.
        let wall_stomp = if cfg.physics.wall_representation.as_deref() == Some("cut") {
            None
        } else {
            body.as_ref()
        };
        if let Some((dist, normal)) = wall_stomp {
            if matches!(model, ThermoModel::Combustion { .. }) {
                // the combustion closure reads the perfect-gas inert
                // reference as burned gas at an absurd temperature; the
                // solid cells keep the case's own fill state instead.
                if std::env::var("NUFOR_TRACE_SOLID").is_ok() {
                    eprintln!("trace: per-step solid restore (combustion fill)");
                }
                let lane = combustion_lane(model);
                let fill = solid_fill_cache.get_or_insert_with(|| {
                    combustion_fill(cfg, lane).unwrap_or_else(|_| lane.zero_fill())
                });
                apply_solid_combustion(
                    &mut st,
                    &g,
                    dist.as_ref(),
                    normal.as_ref(),
                    solid_rho_p.0,
                    0.0,
                    solid_rho_p.1,
                    lane,
                    fill,
                );
            } else {
                apply_solid_fn(&mut st, &g, dist.as_ref(), normal.as_ref(), gamma);
            }
        }
        // the residual is the change the step made to the conserved
        // field, measured against the field the step started from and
        // after the wall restore, so it covers everything the step wrote.
        term.measure(&st);
        steps += 1;
        // the settle sample rides the post-step replicated state: one
        // observable, the sonic station's mass flow, judged against the
        // window the case set. the residual screen gates the latch when
        // the case also asked for a residual. inert unless active.
        if settle_watch.active() {
            let sample = nufor_core::settle::sonic_station_mass_flow(
                &g,
                &st,
                model,
                combustion_state.as_ref(),
                cut_geom.as_ref(),
                settle_solid.as_ref().map(|arc| arc.as_slice()),
            );
            settle_watch.observe(steps, sample, !term.wanted() || term.converged());
        }
        if let Some(p) = prog.as_mut() {
            let dt_last = match stepped_axi {
                Ok((dt, _)) => dt,
                Err(_) => 0.0,
            };
            // the readout comes from the lane's own closure: the
            // perfect-gas form misreads the combustion and equilibrium
            // air lanes. the field scan is the expensive part, so it
            // rides the kept-sample cadence.
            let extra = if steps % 50 == 1 {
                progress_readout(
                    cfg,
                    &g,
                    &st,
                    &body,
                    model,
                    None,
                    combustion_state.as_ref(),
                    false,
                    term.residual(),
                    None,
                )
            } else {
                progress::SampleExtra::default()
            };
            p.tick(steps as u64, t, dt_last, &st, extra);
        }
        if is_root && steps % 200 == 0 {
            println!(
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
        if is_root && steps % WALL_DUTY_STRIDE == 0 {
            if let Some(sample) = wall_duty_sample(cfg, &st, &g, combustion_state.as_ref()) {
                write_wall_duty_row(&case_dir(path), steps, t, &sample);
            }
        }
        // interval snapshots: a long march should not lose everything
        // when a late step goes bad; the interval vtk keeps the last
        // checkpoint on disk (same name as the final write).
        let iv = cfg.output.interval_steps as usize;
        if is_root && iv > 0 && steps % iv == 0 {
            let rc = write_case_vtk2d_model(
                path,
                &cfg.metadata.name,
                &g,
                &st,
                model,
                None,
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
                    None,
                    combustion_state.as_ref(),
                    steps,
                    t,
                    t0.elapsed().as_secs_f64(),
                );
                let dst = case_dir(path).join("run-log-last.txt");
                let _ = std::fs::rename(case_dir(path).join("run-log.txt"), dst);
            }
        }
    }
    (ok, st, t, steps, feed_draw_total, combustion_state, g)
}
