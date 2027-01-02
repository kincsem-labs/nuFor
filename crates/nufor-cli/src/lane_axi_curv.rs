//! the axi-curvilinear mpi march loop, extracted from `run_case_axi_curv`
//! in `main.rs` (the main.rs decomposition, brick 6).
//!
//! this is a byte-identical move: the loop below is the same code that
//! ran inline in `main.rs`, taken verbatim so the arithmetic and the
//! output are unchanged. the lane fn owns the loop and returns its
//! outcome (the `ok` flag plus the final state, time, step count, and
//! grid); the caller keeps the exit-code and reporting discipline (the
//! `stand_down` / `mpi_shutdown` rank dance, the `if ok` summary tail,
//! and the vtk write) in `run_case_axi_curv`.
//!
//! the loop is the explicit-step march the runner drives: under mpirun
//! every rank advances its owned column slab of the replicated state
//! through the merged curvilinear step (`nufor_core::curvilinear_mpi`),
//! and a plain launch runs the untouched serial kernel
//! (`advance2d_axi_curv`). the merge moves bytes, never arithmetic, so
//! the np field is byte-identical to the serial march. the termination
//! tracker (`term.keep_going` / `term.snapshot` / `term.measure`) and
//! the progress heartbeat (`prog` tick) ride the loop.
//!
//! mpi discipline: only the `loop { ... }` block moved. the `is_root`
//! gate on the progress object, the grid/model/state/freestream setup,
//! the `stand_down` for non-root ranks, and the vtk write all stay in
//! `run_case_axi_curv`. the moved code changes no rank-visibility
//! behavior.

use crate::progress;
use crate::termination::Termination2d;
use nufor_core::curvilinear::{advance2d_axi_curv, CurvGrid, Freestream};
use nufor_core::{ConservedState2d, ThermoModel};
use std::time::Instant;

/// march the axi-curvilinear lane: one explicit step per iteration,
/// the merged curvilinear step under mpirun and the untouched serial
/// kernel on a plain launch, with the termination tracker, the
/// progress heartbeat, and the rank-0 step heartbeat riding the loop.
///
/// every value the loop reads is a parameter; nothing is reached from
/// `main.rs` globals. the caller owns the termination tracker and the
/// progress heartbeat (passed as `&mut`, updated in place) and keeps
/// them after the march for the summary lines. `st`, `t`, `steps`, and
/// `g` are moved in and returned so the caller can keep working on
/// them; `model`, `cfl`, `fs`, `mpi_ogrid`, and `is_root` are read by
/// value (all Copy), and `t0` is borrowed (the caller keeps it for the
/// summary wall time).
#[allow(clippy::too_many_arguments)]
pub fn march(
    mut st: ConservedState2d,
    mut t: f64,
    mut steps: usize,
    term: &mut Termination2d,
    prog: &mut Option<progress::Progress>,
    g: CurvGrid,
    model: ThermoModel,
    cfl: f64,
    fs: Freestream,
    t0: &Instant,
    mpi_ogrid: bool,
    is_root: bool,
) -> (bool, ConservedState2d, f64, usize, CurvGrid) {
    let mut ok = true;
    loop {
        if !term.keep_going(t, steps) {
            break;
        }
        term.snapshot(&st);
        // one explicit step. the mpi lane advances this rank's owned
        // columns of the replicated state and the gather/bcast merge
        // hands every rank the same full state back; the serial launch
        // runs the untouched kernel. the runner reads dt only — the
        // termination residual is measured from the field snapshot.
        let dt_last = if mpi_ogrid {
            match nufor_core::curvilinear_mpi::curv_step_merged(&mut st, &g, model, cfl, fs) {
                Ok(dt) => dt,
                Err(e) => {
                    eprintln!("solver error at step {steps}: {e}");
                    ok = false;
                    break;
                }
            }
        } else {
            match advance2d_axi_curv(&mut st, &g, model, cfl, fs) {
                Ok((dt, _)) => dt,
                Err(e) => {
                    eprintln!("solver error at step {steps}: {e}");
                    ok = false;
                    break;
                }
            }
        };
        t += dt_last;
        term.measure(&st);
        steps += 1;
        if let Some(p) = prog.as_mut() {
            p.tick(
                steps as u64,
                t,
                dt_last,
                &st,
                progress::SampleExtra::default(),
            );
        }
        if is_root && steps % 200 == 0 {
            println!(
                "step {steps} t={t:.4} wall={:.1}s",
                t0.elapsed().as_secs_f64()
            );
        }
    }
    (ok, st, t, steps, g)
}
