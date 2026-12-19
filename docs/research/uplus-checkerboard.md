---
title: The near-wall u+ checkerboard
---

u+ checkerboard (even-odd osc on log layer, 10-25% of mean, undamped by refinement) from the convergence study. Probe: `sa_uplus_probe.rs`. Frozen t=6.0 dumps: `cases/uplus-validation/` (md5, PROVENANCE.md, gates.py).

## What was measured

Setup: 160×60 clustered (first 5.18e-5, growth 1.2), Blasius inflow @ VLE−0.2, U=0.2, μ=4.8e-7, Heun SA CFL 0.3 MUSCL. Stations 0.24/0.60/1.08. Score: `alternating_amplitude` (detrended alt residual / 2×col mean; 0 monotone, 1 saturated).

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

Score saturates 21-24% while cf converges (1.31-1.40, t≥3.5) → mode rides settled flow. Not transient, not unbounded.

At t=6: velocity owns the checkerboard (alt 1.00 everywhere); ν̃/μₜ follow 1-2%, alt 0.0-0.3. Parity follows u, never leads. u+ bands 11.3/20.8/28.0%; production coherence +0.48 downstream.

## Ablations: what does NOT drive it

| hypothesis | test | result |
|---|---|---|
| reconstruction limiter | `UP_MUSCL=0`, resumed arms t=2.25 to 2.5 | 14.95 vs 14.84% band, identical signed modes; exonerated |
| diffusion instability | explicit number 4Ddt/h^2 <= 0.018 every row | Nyquist parity needs ~1 to be marginal; mode survives ~50x per-step damping |
| free eigenmode decay | injected +-2% coherent even-odd perturbation | re-amplifies along the base trajectory; forced response, not free mode |

## Mechanism

Pinning observations:
1. Direction: corr(∂²u resid, prod resid) = +0.98; corr(u resid, ν̃ resid) = +0.05 → chain u→prod→forcing, NOT ν̃→eddy→u.
2. Location: peaks deep in log layer (y+≈94/200/242), 15-50% of 2×mean; wall quiet (<1% thru y+≈3.4, dy/ν*≥1.2 → no subviscous aliasing).
3. Growth: roundoff@t=0.5 (0.2%) → superexp → saturate ~23%, sign locked (+0.83..+1.00 coherence). Nonlinear cap O(10%).

Mechanism: collocated FV admits parity-selective mode in log-region shear; centered production sampling regenerates it in phase; refinement keeps collocation, signature survives.

Verdict: discretization artifact forced by own production sampling. NOT model/limiter/diffusion/wall-treatment. Fixes (staggered prod, even-odd filter) change numerics; diagnosis ships alone, fix deferred.

Reproduction:

```bash
cargo build --release --example sa_uplus_probe -p nufor-core
target/release/examples/sa_uplus_probe 160 60 5.18e-5 1.2 6.0 4 run_dir march
# knobs: UP_MUSCL=0, UP_NT0=1, UP_FIRSTCELL=S, UP_GROWTH=G, UP_PFILT=even_odd, UP_MUFAC=S
# resumes from <run_dir>/ckpt.bin; telemetry probe.jsonl
```

Laminar control (`UP_NT0=1`, ν̃=0): <0.21% at every dump to t=3.5 vs turbulent 23% same grid/schedule → mode needs active closure loop.

## The gated even-odd production filter

Fix (flagged): one binomial wall-normal pass on u/v before the production stencil, `[physics.turbulence] sa_production_filter = "even_odd"` (default off). Op: uⱼ += (uⱼ₋₁−2uⱼ+uⱼ₊₁)/4 → transfer cos²(θ/2); kills Nyquist exactly, passes constants/ramps, never amplifies. Default off = byte-for-byte pre-fix (md5 eq). Rust-only; MPI Fortran refuses non-default loudly.

Before/after at x = 0.60 (same binary, grid, schedule; full table in `cases/uplus-validation/tables/`):

| t | off | even_odd | reduction |
|---|---|---|---|
| 2.00 | 8.71% | 5.26% | 1.7x |
| 3.00 | 19.86% | 3.79% | 5.2x |
| 4.00 | 23.68% | 1.05% | 22.6x |
| 6.00 | 20.78% | 2.60% | 8.0x |

![the mid-station wall-normal u column at t=6.0, filter off and on](../img/uplus-profiles-t6.png)

<!-- receipt: cases/uplus-validation/data/sim_profiles_t6.csv + sim_stations_t6.csv -->

Filtered: peaks ~5%, never saturates; x=1.08 <5% (unfiltered <55%). Residual @t=6 = ⅑ of unfiltered (table above). cf splits ~20% late: filtered flat 6.9e-3 vs unfiltered sliding 5.5e-3 (mode collapse); filtered arm = defensible one. Steps to t=6: 837k off vs 535k on (dt 4.5x tighter; mode drives stiffness). Tests/clippy/fmt/gates clean; default-off bit-exact.

## Experimental cross-check

Q: is filtered cf closer to real measurement? Analysis-only vs staged refs; all from frozen t=6 dumps (`cases/uplus-validation/`, md5, `analyze.py`, `gates.py`).

Coverage: both arms span Re_x 1.82e5-5.35e5 (VLE x=-0.2). Filtered Re_θ 303-821 published (-52..-54% certified low; corrected 666-1788), H 1.33-1.42. T3A overlaps numerically only (transitional, H>=2.5); ITTC-57-family lines sit ~2 dec below; in-band refs below.

At t = 6.0, cf from the solver's own wall-derivative route (`tables/comparison_t6.csv`):

| x | Re_x | cf off | cf on | ITTC-57 | off/ITTC | on/ITTC | u+ band off/on | profile valid off/on |
|---|---|---|---|---|---|---|---|---|
| 0.236 | 1.82e5 | 7.154e-3 | 7.861e-3 | 7.059e-3 | 1.01 | 1.11 | 11.3%/4.8% | yes/yes |
| 0.596 | 3.32e5 | 5.403e-3 | 6.864e-3 | 6.050e-3 | 0.89 | 1.13 | 20.8%/2.6% | NO/yes |
| 1.084 | 5.35e5 | 7.405e-3 | 6.588e-3 | 5.396e-3 | 1.37 | 1.22 | 28.0%/6.0% | NO/yes |

Admissibility/settle detail: claim register (gated rows over `cases/uplus-validation/` CSVs).

![Skin friction at t=6.0: both arms against the analytic lines](../img/uplus-validation-cf.png)

Verdict on cf split: filtering moves cf away from artifact scatter, not toward proved experiment.
1. Unfiltered downstream overshoots U∞ 30% with θ=-1.0e-3: negative budget cannot support wall-shear; mode corrupted the resolved layer.
2. Filtered clusters vs ITTC-57, unfiltered straddles; both lines ~2 dec extrapolated, so clustering = consistency, not accuracy.

## In-band DNS references

Staged verbatim 2026-12-18; md5 + citations in `cases/uplus-validation/PROVENANCE.md`. Refs: JAXA ZPG-TBL DNS (Abe; Re_θ 300-1000, source-provided Cf), KTH Li 2009 (Re_θ 670/800). Datasets agree ±0.9%, −1..−3% vs Schlatter cf = 0.024·Re_θ^(−1/4) (fits to Re_θ 2500). Matched on filtered published-basis Re_θ, JAXA linear in Re_θ (`tables/inband_comparison.csv`):

| x | Re_θ | cf off | cf on | JAXA | off err | on err | Schlatter | off err | on err |
|---|---|---|---|---|---|---|---|---|---|
| 0.236 | 303 | 7.15e-3 | 7.86e-3 | 5.60e-3 | +27.8% | +40.4% | 5.75e-3 | +24.3% | +36.6% |
| 0.596 | 516 | 5.40e-3 | 6.86e-3 | 5.03e-3 | +7.5% | +36.5% | 5.04e-3 | +7.3% | +36.3% |
| 1.084 | 821 | 7.40e-3 | 6.59e-3 | 4.41e-3 | +68.0% | +49.5% | 4.48e-3 | +65.1% | +46.9% |

Findings (`gates.py` check 4, bands mapped to these numbers):
1. Both arms above both refs at all three stations → filtering did not move cf toward DNS.
2. Upstream, both arms admissible: filtered +40%, unfiltered +28% vs DNS.
3. Mid-station unfiltered near-match (+7.5%) is coincidence: that profile is inadmissible (U∞ overshoot). Downstream unfiltered error peaks +68% where the mode collapses cf.
4. Residual = solver lane, not reference choice. Register row settled via its second disjunct; first disjunct (high-Re march) activated 2026-12-18 and found BLOCKED: see bridge below.

## High-Re bridge attempt

Two mu-factor arms toward Re_theta >= 4601, identical scenario (`UP_MUFAC` knob). Both failed before any admissible settled state; this case ships void tables, no invented cf cells (receipts: `cases/uplus-smith-band/`).

| factor | terminal state | steps at kill | cpu-h |
|---|---|---|---|
| 0.10 | diverged: cf<0 all stations, u* floored 1e-15 | 177871 | 0.76 |
| 0.25 | parity-saturated despite even_odd: band 1.03 at t=1.0 | 93758 | 0.49 |

Crossing envelope (corrected basis, p in {0.8, 0.857}): downstream enters span [4601, 13189] only at factor <= 0.306-0.331; mid <= 0.175-0.196 and upstream <= 0.089-0.105 sit inside the measured dead zone. Factor 0.25 saturates hard, pinning the sliver (0.25, 0.33]. Blocker is the #30 parity mode, not Re: the same filter holds band 0.026 at baseline mu thru t=6. Prerequisite for retry: staggered production sampling. The #37 verdict stays local-to-low-Re, untested above it.

## What the absolute-cf gap is made of

Diagnosis case `cases/uplus-cf-diagnosis/` (committed gate, frozen inputs only, zero new marches). Receipts: PROVENANCE.md + 11 tables.

| question | measurement | verdict |
|---|---|---|
| extraction route? | cf replica matches receipts to 1.4e-7 rel | exonerated |
| wall resolution? | first-cell y+ 0.56-0.68, sublayer linear within 0.2% | exonerated |
| thickness quadrature? | published rule runs -52..-54% low vs analytic integrals | defect found, analysis-side |
| corrected Re_theta? | 666 / 1134 / 1788 vs published 303 / 516 / 821 | gap widens to +59..+68% |
| momentum budget? | grad/integral cf 1.00-1.28 on filtered arm | closes internally |
| layer structure? | matched-y+ u+ 18-33% below ref mean everywhere | structure deficit, not bookkeeping |

What stands after elimination: filtered layer carries H 1.33-1.44 vs DNS 1.47-1.51, delta* 3-9% thin, internal von Karman budget closing. Attribution: SA model form at Re_theta ~700-1800, honestly closed, no constant tuned. Quadrature defect lives in sibling analyze.py; corrected values ride this case's tables. Caution: fixed-constant log fits are not shape-neutral here (slope ratios 1.03..1.40 x 1/kappa), so log-implied u* splits need the calibration table.