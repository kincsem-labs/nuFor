//! the windowed mpi cut march loop, extracted from `run_case_2d` in
//! `main.rs` (the main.rs decomposition, brick 5).
//!
//! this is a byte-identical move: the loop below is the same code that
//! ran inline in `main.rs`, taken verbatim so the arithmetic and the
//! output are unchanged. the lane fn owns the loop and returns its
//! outcome (the `ok` flag plus the final state, time, step count, and
//! grid); the caller keeps the exit-code and reporting discipline
//! (`if !ok { ... }` tail, the `stand_down` / `mpi_shutdown` rank
//! dance, and the restart and vtk writes) in `run_case_2d`.
//!
//! the loop is inviscid-only (the viscous cut term is not windowable
//! yet and falls back to the serial rank-0 march in the caller), so it
//! carries no turbulence state. it rides the single windowed kernel
//! `nufor_core::cutcell_planar_mpi::cut_step_merged`, the termination
//! tracker (`term.keep_going` / `term.snapshot` / `term.measure`), the
//! sponge relax, and the progress heartbeat (`prog` tick).
//!
//! mpi discipline: only the `loop { ... }` block moved. the `is_root`
//! gate on the progress object, the `mu_cut` / `muscl` / `t0m` setup,
//! the `if !ok` reporting tail, the `stand_down` for non-root ranks,
//! and the restart / vtk writes all stay in `run_case_2d`. the moved
//! code changes no rank-visibility behavior.

use crate::progress;
use crate::termination::Termination2d;
use nufor_config::CaseConfig;
use nufor_core::cutcell_planar_geom::PlanarCutGeom;
use nufor_core::{Boundaries2d, ConservedState2d, Grid2d, Sponge, SpongeTarget, ThermoModel};

/// march the windowed mpi cut lane: one `cut_step_merged` call per
/// iteration over the rank-gated windowed slab decomposition, with the
/// sponge relax, residual tracking, and the progress heartbeat riding
/// the loop.
///
/// every value the loop reads is a parameter; nothing is reached from
/// `main.rs` globals. the caller owns the termination tracker and the
/// progress heartbeat (passed as `&mut`, updated in place) and keeps
/// them after the march for the summary lines. `st`, `t`, `steps`, and
/// `g` are moved in and returned so the caller can keep working on
/// them; `bc` and `sponge` are consumed by the march (the cut tail
/// reads neither back).
#[allow(clippy::too_many_arguments)]
pub fn march(
    mut st: ConservedState2d,
    mut t: f64,
    mut steps: usize,
    term: &mut Termination2d,
    prog: &mut Option<progress::Progress>,
    g: Grid2d,
    cut: &PlanarCutGeom,
    model: ThermoModel,
    bc: Boundaries2d,
    cfl: f64,
    muscl: bool,
    cfg: &CaseConfig,
    mu_cut: f64,
    sponge: Option<(Sponge, SpongeTarget)>,
) -> (bool, ConservedState2d, f64, usize, Grid2d) {
    let mut ok = true;
    loop {
        if !term.keep_going(t, steps) {
            break;
        }
        term.snapshot(&st);
        let dt = nufor_core::cutcell_planar_mpi::cut_step_merged(
            &mut st,
            &g,
            cut,
            model,
            &bc,
            cfl,
            muscl,
            cfg.numerics.threads,
            mu_cut,
        );
        #[allow(unused_assignments)]
        let mut dt_chunk = 0.0f64;
        match dt {
            Ok(dt) => {
                t += dt;
                dt_chunk = dt;
            }
            Err(e) => {
                eprintln!("cut solver error at step {steps}: {e}");
                ok = false;
                break;
            }
        }
        // the cut lane owns the wall itself: the staircase's solid
        // fill would overwrite the very cells the cut step advanced.
        // the sponge sees the full replicated state, so it answers
        // identically on every rank; the park2t substep is refused
        // above, so it cannot reach here.
        if let Some((sp, target)) = &sponge {
            sp.relax(&mut st, &g, target, dt_chunk);
        }
        term.measure(&st);
        steps += 1;
        if let Some(p) = prog.as_mut() {
            p.tick(
                steps as u64,
                t,
                dt_chunk,
                &st,
                progress::SampleExtra::default(),
            );
        }
    }
    (ok, st, t, steps, g)
}
