---
title: The near-wall u+ checkerboard
---

Open item from convergence study: u+ checkerboard (even-odd osc on log layer, 10-25% of mean, undamped by refinement). Probe: `sa_uplus_probe.rs` (plate setup + wall-normal cols, 3 stations). Frozen t=6.0 dumps: `cases/uplus-validation/` (md5 receipts, PROVENANCE.md, gates.py).

## What was measured

Setup: 160×60 clustered (first 5.18e-5, growth 1.2), Blasius inflow @ VLE−0.2, U=0.2, μ=4.8e-7, Heun SA CFL 0.3 MUSCL. Stations 0.24/0.60/1.08. Score: `alternating_amplitude` (detrended alt residual / 2×col mean; 0=monotone, 1=saturated).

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

At t=6: velocity owns checkerboard (alt 1.00 everywhere, ±tens %). ν̃/μₜ follow 1-2% incoherently (alt 0.0-0.3). Production/destruction alternate in log layer but parity follows u, never leads. Stations: u+ 11.3/20.8/28.0%; production 70.6% @x=0.24 → +0.48 coherence downstream.

## Ablations: what does NOT drive it

| hypothesis | test | result |
|---|---|---|
| reconstruction limiter | `UP_MUSCL=0`, resumed arms t=2.25 to 2.5 | 14.95 vs 14.84% band, identical signed modes; exonerated |
| diffusion instability | explicit number 4Ddt/h^2 <= 0.018 every row | Nyquist parity needs ~1 to be marginal; mode survives ~50x per-step damping |
| free eigenmode decay | injected +-2% coherent even-odd perturbation | re-amplifies along the base trajectory; forced response, not free mode |

## Mechanism

Pinning observations:
1. Direction: corr(∂²u resid, prod resid) = +0.98; corr(u resid, ν̃ resid) = +0.05 → chain u→prod→forcing, NOT ν̃→eddy→u.
2. Location: peak deep in log layer (y+≈94/200/242), 15-50% of 2×mean. Wall quiet (<1% thru y+≈3.4; dy/ν*≥1.2 → no subviscous aliasing). Shear-layer discretization, not wall treatment.
3. Growth: roundoff@t=0.5 (0.2%) → superexp → saturate ~23%, sign locked (coherence +0.83..+1.00). Nonlinear cap at O(10%).

Mechanism: collocated FV (momentum + SA at cell centers) admits weakly unstable parity-selective mode in log-region shear. Production eval'd from centered Δ of alternating u regenerates mode in phase. Refinement shrinks h but keeps collocation → same signature survives.

Verdict: discretization artifact (collocated centered + strong shear), forced by own production sampling. NOT model/limiter/diffusion/wall-treatment. Fixes = staggered prod or even-odd filter (both change numerics → diagnosis ships alone; roadmap = "identified, fix deferred"). Only diagnostics changed.

Reproduction:

```bash
cargo build --release --example sa_uplus_probe -p nufor-core
target/release/examples/sa_uplus_probe 160 60 5.18e-5 1.2 6.0 4 run_dir march
# knobs: UP_MUSCL=0, UP_NT0=1, UP_FIRSTCELL=S, UP_GROWTH=G, UP_PFILT=even_odd
# resumes from <run_dir>/ckpt.bin; telemetry probe.jsonl
```

Laminar control (`UP_NT0=1`, ν̃=0): <0.21% at every dump to t=3.5 vs turbulent 23% same grid/schedule → mode needs active closure loop.

## The gated even-odd production filter

Fix (flagged): one binomial wall-normal pass on u/v before production stencil, serial+threaded, `[physics.turbulence] sa_production_filter = "even_odd"` (default off). Op: uⱼ += (uⱼ₋₁−2uⱼ+uⱼ₊₁)/4 → transfer cos²(θ/2), kills Nyquist exactly, passes constants/ramps, never amplifies. Default off = byte-for-byte pre-fix (md5 eq). Serial-rust only; MPI Fortran refuses non-default loudly.

Before/after at x = 0.60 (same binary, grid, schedule; full table in `cases/uplus-validation/tables/`):

| t | off | even_odd | reduction |
|---|---|---|---|
| 2.00 | 8.71% | 5.26% | 1.7x |
| 3.00 | 19.86% | 3.79% | 5.2x |
| 4.00 | 23.68% | 1.05% | 22.6x |
| 6.00 | 20.78% | 2.60% | 8.0x |

![the mid-station wall-normal u column at t=6.0, filter off and on](../img/uplus-profiles-t6.png)

<!-- receipt: cases/uplus-validation/data/sim_profiles_t6.csv + sim_stations_t6.csv -->

Filtered: mode peaks ~5%, never saturates; x=1.08 (<55% unfiltered) stays <5%. Weak residual @t=6 (~2.6%, ⅑ unfiltered). cf splits ~20% late: filtered flat ~6.9e-3 vs unfiltered sliding 5.5e-3 (mode collapse). Filtered = defensible (no osc). Steps: unfiltered 837k vs filtered 535k to t=6 (dt 4.5× tighter; mode drives stiffness). Verification: tests/clippy/fmt/gates clean; default-off bit-exact.

## Experimental cross-check

Q: is filtered cf closer to real measurement? Analysis-only vs staged refs; all from frozen t=6 dumps (`cases/uplus-validation/`, md5, `analyze.py`, `gates.py`).

Coverage: both arms VLE x=−0.2 → Re_x 1.82e5/3.32e5/5.35e5. Filtered: Re_θ 303-821 as published (certified -52..-54% low; corrected 666-1788; cases/uplus-cf-diagnosis), H 1.33-1.42. Staged: T3A (Re_θ 219-1192, transitional, H≥2.5 in-band = numerical overlap only); Smith&Smits (fully turb ZPG, starts 5.6× above ceiling); ITTC-57 etc (~2 dec below range). Yardsticks = analytic lines + internal consistency; in-band DNS refs added below.

At t = 6.0, cf from the solver's own wall-derivative route (`tables/comparison_t6.csv`):

| x | Re_x | cf off | cf on | ITTC-57 | off/ITTC | on/ITTC | u+ band off/on | profile valid off/on |
|---|---|---|---|---|---|---|---|---|
| 0.236 | 1.82e5 | 7.154e-3 | 7.861e-3 | 7.059e-3 | 1.01 | 1.11 | 11.3%/4.8% | yes/yes |
| 0.596 | 3.32e5 | 5.403e-3 | 6.864e-3 | 6.050e-3 | 0.89 | 1.13 | 20.8%/2.6% | NO/yes |
| 1.084 | 5.35e5 | 7.405e-3 | 6.588e-3 | 5.396e-3 | 1.37 | 1.22 | 28.0%/6.0% | NO/yes |

Admissibility: unfiltered fails 2/3 stations (u/Umax 1.046 mid, 1.30 downstream w/ θ<0); filtered 3/3. Settle: unfiltered mid −16.9% (t3→6), downstream ±23.5% w/ flips; filtered upstream <0.1%, mid/down mono decay (−7.6%/−12.1%), no flips.

![Skin friction at t=6.0: both arms against the analytic lines](../img/uplus-validation-cf.png)

Verdict on cf split: filtering moves cf away from artifact scatter, not toward proved experiment.
1. Downstream forced w/o experiment: unfiltered overshoots U∞ 30%, θ=−1.0e-3 (negative budget → can't support wall-shear). Mode corrupted resolved layer.
2. Filtered clusters vs ITTC-57, unfiltered straddles it; both lines ~2 dec extrapolated → clustering = consistency, not accuracy.
3. Split: +9.9/+27.0/−11.0% (sign = mode collapse vs overshoot).

Absolute level now has an in-band yardstick: staged low-Re DNS refs close the register row's second disjunct.

## In-band DNS references

Staged verbatim 2026-12-18; md5 + citations in `cases/uplus-validation/PROVENANCE.md`. Refs: JAXA ZPG-TBL DNS (H. Abe; Re_θ 300/600/900/1000, source-provided Cf), KTH Li et al. 2009 (Re_θ 670/800). Fully turbulent ZPG inside the envelope; the datasets agree ±0.9% with each other, −1..−3% vs the Schlatter fit cf = 0.024·Re_θ^(−1/4) (Phys. Fluids 21, 051702, 2009, fits through Re_θ 2500). Matched on filtered-arm Re_θ (published basis); JAXA linear in Re_θ (`tables/inband_comparison.csv`):

| x | Re_θ | cf off | cf on | JAXA | off err | on err | Schlatter | off err | on err |
|---|---|---|---|---|---|---|---|---|---|
| 0.236 | 303 | 7.15e-3 | 7.86e-3 | 5.60e-3 | +27.8% | +40.4% | 5.75e-3 | +24.3% | +36.6% |
| 0.596 | 516 | 5.40e-3 | 6.86e-3 | 5.03e-3 | +7.5% | +36.5% | 5.04e-3 | +7.3% | +36.3% |
| 1.084 | 821 | 7.40e-3 | 6.59e-3 | 4.41e-3 | +68.0% | +49.5% | 4.48e-3 | +65.1% | +46.9% |

Findings (`gates.py` check 4, bands mapped to these numbers):
1. Both arms above both refs at all three stations → filtering did not move cf toward DNS.
2. Upstream, both arms admissible: filtered +40%, unfiltered +28% vs DNS.
3. Mid-station unfiltered near-match (+7.5%) is coincidence: that profile is inadmissible (U∞ overshoot). Downstream unfiltered error peaks +68% where the mode collapses cf.
4. Residual = solver lane, not reference choice. Register row settled via its second disjunct; higher-Re march disjunct stays available but unneeded.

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

What stands after elimination: the filtered layer carries H 1.33-1.44 vs DNS 1.47-1.51, delta* 3-9% thin, while its own von Karman budget closes. Attribution: SA model form at Re_theta ~700-1800; honestly closed, no constant tuned. The quadrature defect sits in the sibling analyze.py; corrected values ride in this case's tables, frozen ones untouched. Caution: fixed-constant log fits are not shape-neutral on these refs (slope ratios 1.03..1.40 x 1/kappa), so log-implied u* splits need the calibration table beside them.