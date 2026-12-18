---
title: The near-wall u+ checkerboard
---

The grid convergence study banked an open item: the turbulent flat plate's inner-scaled velocity profile carries an even-odd oscillation on the log layer, ten to twenty-five percent of the local mean, undamped by halving every cell. This page works the item. Numbers come from `crates/nufor-core/examples/sa_uplus_probe.rs`, which reproduces the accepted plate setup and banks wall-normal columns of five fields at three stations; the t = 6.0 arm comparison is frozen with md5 receipts in `cases/uplus-validation/` (PROVENANCE.md, gates.py).

## What was measured

Setup: 160x60 cells clustered at the wall (first cell 5.18e-5, growth 1.2), Blasius inflow anchored 0.2 downstream of a virtual leading edge, U = 0.2, mu = 4.8e-7, coupled Heun SA at CFL 0.3 with MUSCL. Stations x = 0.24, 0.60, 1.08. Score: `uplus_metric::alternating_amplitude`, detrended alternating residual over twice the column mean (0 monotone, 1 saturated checkerboard).

Growth history at x = 0.60 (`cases/uplus-validation/data/sim_cf_series.csv`):

| t | cf/cf_mid | u+ band | alternation |
|---|---|---|---|
| 0.50 | 1.927 | 0.19% | 0.00 |
| 1.00 | 1.762 | 1.31% | 0.20 |
| 2.00 | 1.547 | 8.71% | 1.00 |
| 3.00 | 1.346 | 19.86% | 1.00 |
| 4.00 | 1.311 | 23.68% | 1.00 |
| 5.00 | 1.397 | 23.81% | 1.00 |
| 6.00 | 1.330 | 20.78% | 1.00 |

Full cadence in the receipt. The score saturates at 21-24 percent while mid-plate skin friction hovers near its converged value (1.31-1.40 over t = 3.5-6.0): the mode rides a physically settled flow. Not transient sloshing; not unbounded growth either (alternation pinned at 1.00).

Field-by-field at the last dump: velocity owns the checkerboard (alternation 1.00 everywhere, signed amplitude tens of percent); nu_tilde and mu_t/mu carry 1-2 percent of parity incoherently (alternation 0.0-0.3, preferring same-parity pairs); production/destruction alternate strongly in the log layer but their parity follows u's, never leads it. At t = 6.0 the stations read u+ 11.3 / 20.8 / 28.0 percent, production still 70.6 percent at x=0.24 relaxing to +0.48 coherence downstream as destruction damping takes over.

## Ablations: what does NOT drive it

| hypothesis | test | result |
|---|---|---|
| reconstruction limiter | `UP_MUSCL=0`, resumed arms t=2.25 to 2.5 | 14.95 vs 14.84% band, identical signed modes; exonerated |
| diffusion instability | explicit number 4Ddt/h^2 <= 0.018 every row | Nyquist parity needs ~1 to be marginal; mode survives ~50x per-step damping |
| free eigenmode decay | injected +-2% coherent even-odd perturbation | re-amplifies along the base trajectory; forced response, not free mode |

## Mechanism

Three observations pin it:

1. Directionality: corr(u second-difference residual, production residual) = +0.98; corr(u residual, nu_tilde residual) = +0.05. Chain runs u -> production sampling -> net momentum forcing, not nu_tilde -> eddy viscosity -> u.
2. Location: single-cell residual peak sits deep in the log layer, y+ ~= 94 / 200 / 242 at the three stations, carrying 15-50 percent of twice the column mean. Wall rows stay quiet (<1 percent through y+ ~= 3.4; the clustered grid gives every row dy/nu* >= 1.2, so no sub-viscous aliasing). Property of the resolved shear layer's discrete representation, not of wall treatment or first-cell height.
3. Growth signature: round-off-level at t = 0.5 (0.2%), superexponential early, saturating ~23% with sign pattern locked across stations (pairwise coherence +0.83 to +1.00). Saturation without decay says nonlinear balance caps the ripple once O(10%) of the local mean.

Picture that fits: the collocated centered finite-volume pair (momentum stencil + SA source at cell centers) admits a weakly unstable parity-selective discrete mode in the log region of strong shear. Turbulence feedback follows; the production term, evaluated from centered differences of the alternating u itself, regenerates the mode in phase. Refinement shrinks h but keeps collocation and centering, which is why the fine grid carried the same signature instead of damping it.

Verdict class: discretization artifact of the collocated centered scheme under strong shear, resonantly forced by its own production sampling. Not modeling error, not limiter, not diffusion instability, not wall-distance tied. Bounded fixes would target the parity-selective stencil interaction (staggered production evaluation, or an even-odd filter inside the log band); both change numerics, so the diagnosis ships alone and the roadmap item reads "identified artifact, fix deferred". No solver behavior changed here; only diagnostics.

Reproduction:

```bash
cargo build --release --example sa_uplus_probe -p nufor-core
target/release/examples/sa_uplus_probe 160 60 5.18e-5 1.2 6.0 4 run_dir march
# knobs: UP_MUSCL=0, UP_NT0=1, UP_FIRSTCELL=S, UP_GROWTH=G, UP_PFILT=even_odd
# resumes from <run_dir>/ckpt.bin; telemetry probe.jsonl
```

Laminar control (`UP_NT0=1`, nu_tilde seeded zero) holds band score under 0.21 percent at every dump to t = 3.5 while the turbulent arm passes 23 percent on the identical grid and schedule: the mode requires the active turbulence closure loop somewhere in its feed.

## The gated even-odd production filter

The bounded fix landed behind a flag: one binomial wall-normal pass on the u/v samples feeding the production shear stencil, in both serial (`advance_turb`) and threaded (`viscous2d_par`) kernels, selected by `[physics.turbulence] sa_production_filter = "off" | "even_odd"` (default off). Operator `u_j <- u_j + (u_{j-1} - 2 u_j + u_{j+1}) / 4`: transfer cos^2(theta/2), annihilates the nyquist mode exactly, passes constants and ramps exactly, never amplifies. Default off reproduces the pre-fix march byte-for-byte (checkpoint md5 equal). Serial-rust lane only; mpi fortran keeps the bare sampler and refuses non-default settings loudly.

Before/after at x = 0.60 (same binary, grid, schedule; full table in `cases/uplus-validation/tables/`):

| t | off | even_odd | reduction |
|---|---|---|---|
| 2.00 | 8.71% | 5.26% | 1.7x |
| 3.00 | 19.86% | 3.79% | 5.2x |
| 4.00 | 23.68% | 1.05% | 22.6x |
| 6.00 | 20.78% | 2.60% | 8.0x |

The mode grows only part way (peak ~5%) and never reaches saturation; the runaway station x = 1.08 (>55% unfiltered) stays under 5%. Honest footnotes: early transient (t <= 1.5) reads marginally higher filtered (sub-noise, mode not locked); a weak coherent residual re-emerges at t = 6.0 (~2.6%, about a tenth of unfiltered amplitude, far below the saturation band). Skin friction splits up to ~20% late: filtered holds cf ~6.9e-3 flat from t = 3.5 while unfiltered slides toward 5.5e-3 as the saturated mode takes hold. Which reading is closer to reality is outside this change (neither arm is experimentally validated here), but the filtered number comes off a column no longer carrying an odd-even oscillation, so it is the defensible one. Time integration was also taxed: unfiltered needed 837,839 steps to t = 6.0 against filtered 535,457 (late-run dt 2.5e-6 vs 1.1e-5, ~4.5x tighter) because the saturated mode drives coupled-source stiffness. Verification behind the flag: cargo test --workspace clean, clippy/fmt clean, tools/case_gates.sh exit 0, default-off bit-exactness above.

## Experimental cross-check

Question left open by the merge: is filtered cf closer to real flat-plate measurement? Answered analysis-only against staged references; everything derives from the archived t = 6.0 dumps frozen into `cases/uplus-validation/` with md5 receipts, regenerated by `analyze.py`, pinned bitwise by `gates.py`.

Coverage first. Both arms share grid and schedule with virtual leading edge x = -0.2, so Re_x counts from there: 1.82e5 / 3.32e5 / 5.35e5 at the stations. Filtered arm occupies Re_theta 303-821, H 1.33-1.42. Staged experiments: ERCOFTAC T3A spans Re_theta 219-1192 but transitional throughout (in-band stations keep shape factors >= 2.5, cf within ~6% of laminar Blasius there: overlaps numerically, nothing else); Princeton Smith & Smits is fully turbulent ZPG but starts 5.6x above the band ceiling; ITTC-57/Schoenhauer/Prandtl-1/7 lines evaluate ~2 decades below their classical range. Honest statement before any comparison: no staged fully turbulent ZPG reference exists inside the sim's Re_theta band. Usable yardsticks are the analytic lines plus internal-consistency adjudication between arms.

At t = 6.0, cf from the solver's own wall-derivative route (`tables/comparison_t6.csv`):

| x | Re_x | cf off | cf on | ITTC-57 | off/ITTC | on/ITTC | u+ band off/on | profile valid off/on |
|---|---|---|---|---|---|---|---|---|
| 0.236 | 1.82e5 | 7.154e-3 | 7.861e-3 | 7.059e-3 | 1.01 | 1.11 | 11.3%/4.8% | yes/yes |
| 0.596 | 3.32e5 | 5.403e-3 | 6.864e-3 | 6.050e-3 | 0.89 | 1.13 | 20.8%/2.6% | NO/yes |
| 1.084 | 5.35e5 | 7.405e-3 | 6.588e-3 | 5.396e-3 | 1.37 | 1.22 | 28.0%/6.0% | NO/yes |

Unfiltered profiles fail admissibility at two stations (max u/U 1.046 mid, 1.30 downstream with theta < 0); filtered is 3/3. Settle behavior separates the arms further: over the march's last half the unfiltered mid-station cf slides -16.9% (t = 3 to 6) and the downstream station swings 23.5% peak-to-trough with sign flips, while filtered upstream settles inside 0.1% and mid/downstream decay monotonically (-7.6%, -12.1%) with no flips.

![Skin friction at t=6.0: both arms against the analytic lines](../img/uplus-validation-cf.png)

Verdict on the ~20% cf-split question: filtering moves cf away from artifact-driven scatter, not toward proved experiment.

1. Downstream, the choice is forced without any experiment: the unfiltered column overshoots the freestream by 30% and its momentum integral goes negative (theta = -1.0e-3); a profile disagreeing with its own budget cannot support a wall-shear claim. Saturated mode corrupted the resolved layer, not just the diagnostic.
2. Elsewhere the filtered arm clusters (+11/+13/+22% over ITTC-57, a tight family) while unfiltered straddles 0.89x-1.37x with scatter tracking its band score. With both lines extrapolated ~2 decades down, clustering is consistency evidence, not accuracy proof.
3. Split magnitude brackets the earlier "~20%" estimate: +9.9 / +27.0 / -11.0%, sign set by whether the mode pushed the local layer toward collapse or overshot it.

Caveat, plain: absolute level is not experimentally closed. Both arms sit 11-22% above an extrapolated correlation, and no staged reference reaches Re_theta 303-821 to arbitrate. Closing takes a run, not an analysis: lower-mu or longer-plate march landing in the Smith survey band (~5k-13k), or a low-Re turbulent reference set staged here. The claim register carries the bounded result; the open row is the higher-Re march, not the filter.