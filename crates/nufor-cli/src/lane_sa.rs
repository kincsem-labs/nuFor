//! the serial sa (spalart-allmaras) march loop, extracted from
//! `run_case_2d_sa` in `main.rs` (the main.rs decomposition, brick 4).
//!
//! this is a byte-identical move: the loop below is the same code that
//! ran inline in `main.rs`, taken verbatim so the arithmetic and the
//! output are unchanged. the lane fn owns the loop and returns its
//! outcome (the `ok` flag plus the final state, turbulence field,
//! time, step count, grid, and boundaries); the caller keeps the
//! exit-code and output-writing discipline (`if ok { ... }` summary,
//! cf report, restart and vtk writes) in `run_case_2d_sa`.
//!
//! the loop carries both sa kernel branches: `advance2d_sa_lts` (the
//! local-time-stepping branch) and `nufor_core::advance2d_sa_model_rk2`
//! (the closure-aware branch), plus the per-step solid band fill
//! (`apply_solid_ref` / `apply_solid_fn`), the termination tracker
//! (`term.keep_going` / `term.snapshot` / `term.measure`), and the
//! progress heartbeat (`prog` tick).

use crate::progress;
use crate::termination::Termination2d;
use crate::CaseBodyFns;
use nufor_config::CaseConfig;
use nufor_core::{
    advance2d_sa_lts, apply_solid_fn, apply_solid_ref, Boundaries2d, ConservedState2d, Grid2d,
    ThermoModel, TurbState,
};

/// march the serial sa lane: one sa step per iteration, with the
/// local-time-stepping branch, the closure-aware rk2 branch, the solid
/// band fill, residual tracking, and the progress heartbeat riding the
/// loop.
///
/// every value the loop reads is a parameter; nothing is reached from
/// `main.rs` globals. the caller owns the termination tracker and the
/// progress heartbeat (passed as `&mut`, updated in place) and keeps
/// them after the march for the summary lines. `st`, `turb`, `t`,
/// `steps`, `g`, and `bc` are moved in and returned so the caller can
/// keep working on them.
#[allow(clippy::too_many_arguments)]
pub fn march(
    mut st: ConservedState2d,
    mut turb: TurbState,
    mut t: f64,
    mut steps: usize,
    term: &mut Termination2d,
    prog: &mut Option<progress::Progress>,
    g: Grid2d,
    bc: Boundaries2d,
    body: Option<CaseBodyFns>,
    fs_ref: Option<(f64, f64, f64)>,
    band_no_slip: bool,
    lts: bool,
    gamma: f64,
    cfl: f64,
    model: ThermoModel,
    mu: f64,
    cfg: &CaseConfig,
) -> (
    bool,
    ConservedState2d,
    TurbState,
    f64,
    usize,
    Grid2d,
    Boundaries2d,
) {
    let mut ok = true;
    loop {
        if !term.keep_going(t, steps) {
            break;
        }
        term.snapshot(&st);
        let stepped = if lts {
            match advance2d_sa_lts(&mut st, &mut turb, &g, gamma, cfl, true, &bc) {
                Ok(dt) => {
                    t += dt;
                    true
                }
                Err(e) => {
                    eprintln!("solver error: {e}");
                    ok = false;
                    break;
                }
            }
        } else {
            // the closure-aware sa driver: per-cell sutherland viscosity and
            // the case's eos for pressure/temperature, threaded on
            // cfg.numerics.threads. matches the fortran mpi rans lane.
            match nufor_core::advance2d_sa_model_rk2(
                &mut st,
                &mut turb,
                &g,
                model,
                cfl,
                true,
                &bc,
                mu,
                273.15,
                110.4,
                cfg.physics.wall_temperature.unwrap_or(0.0),
                cfg.numerics.threads.max(1),
                body.as_ref()
                    .map(|(dist, _)| &**dist as &dyn Fn(f64, f64) -> f64),
            ) {
                Ok(dt) => {
                    t += dt;
                    true
                }
                Err(e) => {
                    eprintln!("solver error: {e}");
                    ok = false;
                    break;
                }
            }
        };
        if !stepped {
            break;
        }
        // the residual is measured after the band projection, so it
        // covers everything the step wrote.
        term.measure(&st);
        steps += 1;
        // the band projection runs after every step, so the solid cells and
        // the first fluid row carry the wall closure into the next step.
        // the mpi lane re-projects between its single-step chunks, and the
        // serial lane has to do the same or the two drift apart.
        // the band projection runs after every step, so the solid cells and
        // the first fluid row carry the wall closure into the next step.
        // the mpi lane re-projects between its single-step chunks, and the
        // serial lane has to do the same or the two drift apart. the fill
        // has to match the mpi lane's too: a serial lane that filled with
        // the inert reference and an mpi lane that filled with the
        // freestream held different states inside the same body.
        if let Some((dist, normal)) = &body {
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
        if let Some(p) = prog.as_mut() {
            p.tick(steps as u64, t, 0.0, &st, progress::SampleExtra::default());
        }
    }
    (ok, st, turb, t, steps, g, bc)
}
