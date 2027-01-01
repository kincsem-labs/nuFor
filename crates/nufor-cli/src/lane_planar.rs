//! the generic planar march loop, extracted from `run_case_2d` in
//! `main.rs` (the main.rs decomposition, blueprint full-tier step 4).
//!
//! this is a byte-identical move: the loop below is the same code that
//! ran inline in `main.rs`, taken verbatim so the arithmetic and the
//! output are unchanged. the lane fn owns the loop and returns its
//! outcome (the `ok` flag plus the final state, time, step count, and
//! turbulence field); the caller keeps the exit-code and stand-down
//! discipline (`mpi_shutdown` / `return`) in `run_case_2d`.

use crate::progress;
use crate::termination::Termination2d;
use crate::CaseBodyFns;
use nufor_core::ffi_mpi::{
    march_euler2d_mpi, march_perfect2d_mpi, march_perfect_rans2d_mpi, march_perfect_viscous2d_mpi,
    march_rans2d_mpi, march_viscous2d_mpi, mpi_bcast_state,
};
use nufor_core::{
    apply_solid_fn, apply_solid_ref, Boundaries2d, ConservedState2d, Grid2d, ThermoModel, TurbState,
};

/// march the generic planar lane: the fortran euler / viscous / rans
/// kernels, one chunked step per iteration, broadcasting the full state
/// after every step so every rank carves identical slabs.
///
/// every value the loop reads is a parameter; nothing is reached from
/// `main.rs` globals. the caller owns the termination tracker and the
/// progress heartbeat (passed as `&mut`, updated in place) and keeps
/// them after the march for the summary lines. `st`, `t`, `steps`,
/// `turb`, and `g` are moved in and returned so the caller can keep
/// marching on them.
#[allow(clippy::too_many_arguments)]
pub fn march(
    mut st: ConservedState2d,
    mut t: f64,
    mut steps: usize,
    term: &mut Termination2d,
    mut turb: Option<TurbState>,
    mu0: Option<f64>,
    model: ThermoModel,
    prog: &mut Option<progress::Progress>,
    g: Grid2d,
    bc: Boundaries2d,
    cfl: f64,
    solid_mask: Vec<bool>,
    pr: f64,
    tw: f64,
    body: Option<CaseBodyFns>,
    fs_ref: Option<(f64, f64, f64)>,
    band_no_slip: bool,
    gamma: f64,
    is_root: bool,
) -> (
    bool,
    ConservedState2d,
    f64,
    usize,
    Option<TurbState>,
    Grid2d,
) {
    let mut ok = true;
    loop {
        if !term.keep_going(t, steps) {
            break;
        }
        term.snapshot(&st);
        let pr_t = turb.as_ref().map_or(0.9, |tb| tb.params.pr_t);
        let r = match (&mu0, &turb) {
            (Some(m), Some(tb)) => match model {
                // the perfect-gas lane has its own coupled sa kernel;
                // the eqair lane uses the eqair one.
                ThermoModel::Perfect { .. } => march_perfect_rans2d_mpi(
                    &st,
                    tb,
                    &g,
                    model,
                    &bc,
                    cfl,
                    1,
                    &solid_mask,
                    *m,
                    pr,
                    pr_t,
                    tw,
                ),
                _ => march_rans2d_mpi(
                    &st,
                    tb,
                    &g,
                    model,
                    &bc,
                    cfl,
                    1,
                    &solid_mask,
                    *m,
                    pr,
                    pr_t,
                    tw,
                ),
            },
            (Some(m), None) => {
                // the perfect-gas viscous lane has its own fortran
                // kernel; the eqair lane uses the eqair one.
                let r = match model {
                    ThermoModel::Perfect { .. } => march_perfect_viscous2d_mpi(
                        &st,
                        &g,
                        model,
                        &bc,
                        cfl,
                        f64::INFINITY,
                        1,
                        &solid_mask,
                        *m,
                        pr,
                        tw,
                    ),
                    _ => march_viscous2d_mpi(
                        &st,
                        &g,
                        model,
                        &bc,
                        cfl,
                        f64::INFINITY,
                        1,
                        &solid_mask,
                        *m,
                        pr,
                        tw,
                    ),
                };
                r.map(|r| (r, None))
            }
            (None, _) => {
                // the perfect-gas lane runs its own fortran kernel
                // (nuforpg2d); the eqair lane runs the eqair one.
                let r = match model {
                    ThermoModel::Perfect { .. } => {
                        march_perfect2d_mpi(&st, &g, model, &bc, cfl, f64::INFINITY, 1, &solid_mask)
                    }
                    _ => march_euler2d_mpi(&st, &g, model, &bc, cfl, f64::INFINITY, 1, &solid_mask),
                };
                r.map(|r| (r, None))
            }
        };
        if let Some(nt) = r.as_ref().ok().and_then(|(_, nt)| nt.clone()) {
            // keep the local turb field in lockstep with the gathered
            // fortran transport output
            if let Some(tb) = turb.as_mut() {
                tb.nu_tilde = nt;
            }
        }
        #[allow(unused_assignments)]
        let mut dt_chunk = 0.0f64;
        match r {
            Ok((mr, _)) => {
                if let Some(gathered) = mr.state {
                    st = gathered;
                }
                // one step per call: the march's internal clock starts
                // at zero each call, so accumulate the step's dt here.
                t += mr.dt_last;
                dt_chunk = mr.dt_last;
                if is_root {
                    eprintln!(
                        "chunk {steps}: t={t:.6e} dt_last={:.6e} rho_min={:.6} rho_max={:.6}",
                        mr.dt_last,
                        st.rho.iter().cloned().fold(f64::INFINITY, f64::min),
                        st.rho.iter().cloned().fold(f64::NEG_INFINITY, f64::max),
                    );
                }
            }
            Err(e) => {
                eprintln!("solver error at step {steps}: {e}");
                ok = false;
                break;
            }
        }
        if let Some((dist, normal)) = &body {
            // the solid fill has to match the serial lane's: the eqair
            // closure reads the scalar inert reference as a cold dense
            // slug, so a solid cell holding that reference is a rho=1
            // blob inside a rho=0.01 flow and the band stencil reads
            // it. the serial lane fills the solid with the freestream
            // for the same reason.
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
        // refresh every rank's full state from rank 0 so the next chunk
        // carves identical slabs (and band projection lands everywhere)
        let _ = mpi_bcast_state(&mut st);
        // the residual is the change the step made to the conserved
        // field. every rank now holds the same full state, so the
        // residual and the stop decision are the same on every rank.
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
    (ok, st, t, steps, turb, g)
}
