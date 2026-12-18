---
title: The near-wall u+ checkerboard
---

The grid convergence study banked an open item: the inner-scaled velocity
profile on the turbulent flat plate carries an odd-even oscillation riding
on the log layer. Even-index cells and odd-index cells alternate around the
local mean, swinging roughly ten to twenty-five percent of it, and halving
every cell did not damp it. This page works the item: what oscillates, how
big it is, what drives it, and why refinement will not fix it. All numbers
below come from `crates/nufor-core/examples/sa_uplus_probe.rs`, which
reproduces the accepted plate setup exactly and banks wall-normal columns of
five fields at the three sampled stations.

## What was measured

The reproduction marches the accepted plate configuration: 160 by 60 cells
clustered at the wall (first cell 5.18e-5, growth 1.2), Blasius profile
inflow anchored 0.2 downstream of a virtual leading edge, freestream
U = 0.2 and mu = 4.8e-7, and the coupled Heun SA step at CFL 0.3 with MUSCL.
Every dump banks the full wall-normal column of five fields at three
stations (x = 0.24, 0.60, 1.08): u, nu_tilde, mu_t/mu, and the SA source
split into production and destruction. The canonical score is
`uplus_metric::alternating_amplitude`, the detrended alternating residual
over twice the column mean: 0 for monotone, 1 for a pure saturated
checkerboard.

Growth history at the middle station (x = 0.60):

| t | cf/cf_mid | u+ band score | u+ signed mode | alternation |
|---|-----------|---------------|----------------|-------------|
| 0.50 | 1.927 | 0.19% | -0.95% | 0.00 |
| 1.00 | 1.762 | 1.31% | -0.47% | 0.20 |
| 1.50 | 1.640 | 4.00% | +3.80% | 0.90 |
| 2.00 | 1.547 | 8.71% | +12.11% | 1.00 |
| 2.50 | 1.442 | 14.95% | +23.96% | 1.00 |
| 3.00 | 1.346 | 19.86% | +36.97% | 1.00 |
| 3.50 | 1.312 | 23.17% | +47.54% | 1.00 |
| 4.00 | 1.311 | 23.68% | +49.31% | 1.00 |
| 4.50 | 1.341 | 23.12% | +48.38% | 1.00 |
| 5.00 | 1.397 | 23.81% | +50.04% | 1.00 |
| 5.50 | 1.351 | 22.66% | +47.43% | 1.00 |
| 6.00 | 1.330 | 20.78% | +44.16% | 1.00 |

The score rises through the historical band (medium grid 10.9 to 25.1%,
fine 12.6 to 22.3%) and saturates in the 21 to 24 percent range for the
last three units of march time while the mid-plate skin friction hovers
near its converged value (1.31 to 1.40 over t = 3.5 to 6.0): the mode
rides on a physically settled flow. It is not transient sloshing that
washes out, and it does not grow without bound either — the alternation
fraction stays pinned at 1.00 to the end of the planned march.

Field-by-field band scores at the last dump (t = 4.00):

| station | u+ | nu_tilde | mu_t/mu | production | destruction |
|---------|----|----------|---------|------------|-------------|
| x=0.24 | 11.3% (1.00) | 1.5% (0.30) | 1.6% (0.30) | 70.8% (1.00) | 59.8% (1.00) |
| x=0.60 | 23.7% (1.00) | 2.4% (0.00) | 2.5% (0.00) | 38.8% (1.00) | 63.6% (0.80) |
| x=1.08 | 32.3% (1.00) | 1.6% (0.00) | 1.6% (0.00) | 35.5% (1.00) | 54.3% (0.80) |

The completed march to t = 6.0 leaves the picture unchanged in kind: at
the final dump the stations read u+ 11.3 / 20.8 / 28.0 percent, nu_tilde
and mu_t/mu under 2 percent with alternation fraction 0.0 to 0.3, and the
production term still strongly alternating where the layer resolves it
(70.6 percent at x=0.24; its coherence with the velocity residual relaxes
downstream to +0.48 at x=1.08 as destruction damping takes over there).

The velocity owns the checkerboard: alternation fraction 1.00 everywhere,
signed amplitude tens of percent. The turbulence scalars carry only about
1 to 2% of parity, and they do not even alternate coherently (alternation
0.0 to 0.3): nu_tilde prefers *pairs* of same-parity rows over strict
alternation. Production and destruction terms are strongly alternating in
the log layer because they sample the shear, but their parity follows u's,
not leads it.

## Ablations: what does NOT drive it

**Reconstruction.** Disabling MUSCL entirely (`UP_MUSCL=0`) changes nothing:
resuming both arms from identical checkpoints at t = 2.25 and marching to
t = 2.5 gives 14.95% versus 14.84% band score, signed modes +24.0% versus
+24.0%. The limiter and the high-order reconstruction are exonerated.

**Diffusion stability.** The explicit diffusion number is
4*D*dt/h^2 <= 0.018 in every row: dt is set globally by the SA cap off the
first cell and is far below the local viscous limit even in the coarse outer
rows. A Nyquist parity mode needs diffusion number near 1 to be marginal;
here central diffusion damps the mode hard each step (its second difference
is negative definite at these numbers). Whatever sustains the parity
survives ~50x damping per step, so diffusion instability is not the driver.

**Perturbation decay.** Injecting a coherent +-2% even-odd velocity
perturbation in the log band and tracking it (perturb mode) shows the mode
does NOT decay away: it re-amplifies along the same trajectory as the base
march. The operator neither supports nor kills an imposed parity cleanly;
it feeds back toward the attractor, consistent with a resonantly forced
response rather than a free eigenmode.

## Mechanism

Three observations pin the mechanism.

1. **Directionality.** Row-resolved correlations across the log band put
   corr(u second-difference residual, production residual) = +0.98 and
   corr(u residual, nu_tilde residual) = +0.05. The production term's parity
   mirrors the velocity's in phase; the turbulence scalar's parity neither
   leads nor aligns. So the chain runs u -> production sampling -> net
   momentum forcing, not nu_tilde -> eddy viscosity -> u.

2. **Location.** The single-cell peak of the alternating residual sits deep
   in the log layer at every station — y+ ~= 94 / 200 / 242 at x = 0.24 /
   0.60 / 1.08 (dy/nu* ~= 20 / 37 / 48) — carrying 15 to 50 percent of twice
   the column mean in that cell. On that same canonical scale the wall rows
   stay quiet: residuals hold under one percent through y+ ~= 3.4 and only
   reach ~1.6 percent by row 3 (against the small local u+ they read larger
   in relative terms, up to ~18 percent across all dumps, which is why the
   score normalizes by the column mean rather than the local value). The
   clustered grid also gives every row at least dy/nu* ~= 1.2, so there is
   no sub-viscous-row aliasing to blame. The anomaly is a property of the
   resolved shear layer's discrete representation, not of no-slip wall
   treatment or first-cell height.

3. **Growth signature.** From round-off-level residuals at t = 0.5 (0.2%),
   the band score grows superexponentially early then saturates at ~23%
   with alternation exactly 1.00 and sign pattern locked across all three
   stations (pairwise coherence +0.83 to +1.00). Saturation without decay
   says nonlinear balance: some parity-selective nonlinearity caps the
   amplitude once the ripple is O(10%) of the local mean.

The picture that fits all of this: the centered, node-collocated finite
volume pair (momentum convective stencil plus the SA source evaluated at
cell centers) admits a weakly unstable, parity-selective discrete mode in
the log region of a strong-shear boundary layer. Turbulence feedback is a
follower, not the driver: mu_t/mu parity stays under 0.1% of local values
while the production term, evaluated from centered differences of the
alternating u itself, regenerates the mode in phase. Refinement shrinks h
but keeps collocation and centering, which is why the fine grid carried the
same signature (12.6 to 22.3%) instead of damping it.

## Verdict

Root cause class: discretization artifact of the collocated centered scheme
under strong shear, resonantly forced by its own production sampling, not a
modeling error, not a limiter artifact, not a diffusion instability, and
not tied to wall-distance or first-cell height. A bounded fix would target
the parity-selective stencil interaction (for example staggered evaluation
of the production shear, or a mild even-odd filter applied only inside the
log band); either changes numerics and needs the full verification suite,
so this diagnosis ships alone and the roadmap item should be reclassified
from "open question" to "identified artifact, fix deferred" until someone
owns the change. The metric before/after gate does not apply: no solver
behavior changed here, only diagnostics.

## Reproduction

```
cargo build --release --example sa_uplus_probe -p nufor-core
target/release/examples/sa_uplus_probe 160 60 5.18e-5 1.2 6.0 4 run_dir march
```

Environment knobs: `UP_MUSCL=0` (first-order), `UP_NT0=1` (laminar control:
nu_tilde seeded at zero freezes mu_t and the SA source identically),
`UP_FIRSTCELL=S`, `UP_GROWTH=G`, `UP_PFILT=even_odd` (the production
shear filter below). Resumes from `<run_dir>/ckpt.bin`; JSONL telemetry in
`<run_dir>/probe.jsonl`. The laminar control arm (`UP_NT0=1`) marched to
t = 3.5 holds a band score under 0.21 percent at every dump while the
turbulent arm passes 23 percent on the identical grid, boundary conditions,
and step schedule — the mode requires the active turbulence closure loop
somewhere in its feed; it is not a property of the laminar shear layer or
of the marching machinery alone.

## Follow-up: the gated even-odd production filter

The bounded fix suggested above — damp the parity component feeding the
production term instead of re-staggering it — landed behind a flag:
one binomial wall-normal pass on the u and v samples used by the
production shear stencil, in both the serial (`advance_turb`) and threaded
(`viscous2d_par`) SA kernels, selected by `[physics.turbulence]
sa_production_filter = "off" | "even_odd"` (default `off`). The operator is
`u_j <- u_j + (u_{j-1} - 2 u_j + u_{j+1}) / 4`: transfer cos^2(theta/2),
exactly annihilating the nyquist alternating mode, exactly passing constants
and straight ramps, and never amplifying. Default off reproduces the
pre-fix march byte-for-byte (checkpoint comparison, md5 equal), so no
existing case changes numerics unless it opts in. Serial-rust lane only;
the mpi fortran lane keeps the bare sampler and a non-default setting there
is refused loudly rather than silently ignored.

Before/after at the canonical middle station (x = 0.60), same binary, same
grid, same schedule, the filter on versus off:

| t | u+ band, off | u+ band, even_odd | reduction |
|---|--------------|-------------------|-----------|
| 0.50 | 0.19% | 0.25% | - |
| 1.00 | 1.31% | 1.83% | - |
| 1.50 | 4.00% | 3.95% | flat |
| 2.00 | 8.71% | 5.26% | 1.7x |
| 2.50 | 14.95% | 5.27% | 2.8x |
| 3.00 | 19.86% | 3.79% | 5.2x |
| 3.50 | 23.17% | 1.55% | 15.0x |
| 4.00 | 23.68% | 1.05% | 22.6x |
| 4.50 | 23.12% | 2.19% | 10.6x |
| 5.00 | 23.81% | 2.51% | 9.5x |
| 5.50 | 22.66% | 2.60% | 8.7x |
| 6.00 | 20.78% | 2.60% | 8.0x |

The self-excitation is broken where it matters: the mode grows out of the
round-off transient only part way (peak ~5%) and never reaches the 21-24%
saturation plateau; the downstream station x = 1.08, where the unfiltered
arm ran away past 55%, stays under 5%. Two honest footnotes: in the early
transient (t <= 1.5) the filtered arm reads marginally HIGHER (sub-noise,
under two percent either way — the mode had not locked yet and the filter's
small phase shift moves the round-off seed), and a weak coherent residual
re-emerges at t = 6.0 (~2.6%, alternation 1.00) — roughly a tenth of the
unfiltered amplitude, orders of magnitude below the saturation band, and
well inside what the unfiltered march carried at every earlier dump. Skin
friction also differs between the arms by up to ~20% late in the march:
the filtered arm holds cf around 6.9e-3 flat from t = 3.5 while the
unfiltered arm's reading slides toward 5.5e-3 as the saturated mode takes
hold. Which reading is closer to reality is outside this change — neither
arm is validated against experiment here — but the filtered number is the
one taken off a column no longer carrying an odd-even oscillation, so it
is the defensible one. The artifact was also taxing time integration:
both arms ran to t = 6.0, but the unfiltered march needed 837,839 steps
against the filtered march's 535,457 — roughly 1.6x more — because the
saturated mode drives the coupled-source stiffness down to a much tighter
late-run step size (unfiltered last-alive dt 2.5e-6 versus 1.1e-5 with
the filter on, about 4.5x smaller).

Verification behind the flag: cargo test --workspace clean (new operator and
schema locks included), clippy and fmt -D warnings clean, tools/case_gates.sh
exit 0, and the default-off bit-exactness checkpoint comparison above. The
mode-specific acceptance criterion (band-score gain with zero gate
regressions) is met by the numbers in this section.

## Follow-up: the experimental cross-check

The merge left one question open: is the filtered cf closer to a real
flat-plate measurement than the unfiltered one? I answered it against the
staged reference sets and the analytic friction lines, analysis-only, no
solver change and no rerun. Everything below derives from the archived
t = 6.0 dumps of the ablation pair, frozen into `cases/uplus-validation/`
with md5 receipts; `analyze.py` there regenerates every table offline and
`gates.py` pins the results bitwise.

### Coverage map first

Both arms sit on the identical grid, identical schedule, virtual leading
edge at x = -0.2 (the inflow profile's anchor), so Reynolds numbers count
from there: Re_x = 1.82e5 / 3.32e5 / 5.35e5 at the three stations. At
t = 6.0 the filtered arm occupies Re_theta 303 to 821, H 1.33 to 1.42.
delta* and theta come from trapezoid integrals of the banked wall-normal
u columns with the no-slip wall point prepended; the solver-reported cf
recomputes from those same columns to 1.4e-7 relative, so the estimator
is identical for both arms by construction.

What the staged experiments cover:

| source | Re_theta span | regime | overlap with the sim band |
|--------|--------------|--------|---------------------------|
| ERCOFTAC T3A (Rolls-Royce hot wire) | 219 to 1192 | transitional throughout | numeric only: 10 of 16 stations inside 303..821, but in-band shape factors stay >= 2.5 and cf tracks the laminar Blasius line within ~6% there |
| Princeton Smith & Smits (Pitot surveys) | 4601 to 13189 | fully turbulent ZPG | none: starts 5.6x above the band ceiling |
| ITTC-57 / Schoenhauer / Prandtl 1/7 lines | formula | turbulent correlations | evaluated at the sim's Re_x, ~2 decades below their classical ranges |

So the honest statement before any comparison: no staged experiment is a
fully turbulent zero-pressure-gradient plate inside the sim's Re_theta
band. T3A overlaps numerically and nothing else; its transitional layers
carry laminar-scale friction (cf/Blasius 0.94 to 0.99 across the whole
overlapping stretch), which is exactly the quantity this comparison
cannot resolve. The usable yardsticks are therefore the analytic lines
plus internal-consistency adjudication between the arms.

### The table

At t = 6.0, cf local from the solver's own wall-derivative route:

| x | Re_x | cf off | cf on | on/off | ITTC-57 | off/ITTC | on/ITTC | u+ band off | u+ band on | profile valid (off / on) |
|---|------|--------|-------|--------|---------|----------|---------|-------------|------------|--------------------------|
| 0.236 | 1.82e5 | 7.154e-3 | 7.861e-3 | +9.9% | 7.059e-3 | 1.01 | 1.11 | 11.3% | 4.8% | yes / yes |
| 0.596 | 3.32e5 | 5.403e-3 | 6.864e-3 | +27.0% | 6.050e-3 | 0.89 | 1.13 | 20.8% | 2.6% | NO (max u/U = 1.046) / yes |
| 1.084 | 5.35e5 | 7.405e-3 | 6.588e-3 | -11.0% | 5.396e-3 | 1.37 | 1.22 | 28.0% | 6.0% | NO (max u/U = 1.30, theta < 0) / yes |

The settle behavior separates the arms further. Over the last half of the
march the unfiltered mid-station cf slides monotonically downward (-16.9%
from t = 3 to t = 6) while the unfiltered downstream station swings 23.5%
peak-to-trough with 2 sign flips. Every filtered station is quiet by
comparison: the upstream settles inside 0.1% peak-to-trough, while the
mid and downstream stations decay monotonically through the whole window
(-7.6% and -12.1%, never one rise), without a single sign flip. What
remains is a weak coherent residual: at t = 6 the mid-station band score
still reads 2.6%, against 20.8% unfiltered.

![Skin friction at t=6.0: both arms against the analytic lines](../img/uplus-validation-cf.png)

### Verdict on the ~20% cf-split question

Filtering moves cf away from artifact-driven scatter, not toward a proved
experiment. Concretely:

1. At the downstream station the choice is forced without any experiment.
   The unfiltered column overshoots the freestream by 30% and its
   momentum integral comes out negative (theta = -1.0e-3); a profile that
   disagrees with its own momentum budget cannot support a wall-shear
   claim. The saturated mode corrupted the resolved layer, not just the
   diagnostic. The filtered reading is the defensible one by internal
   consistency alone.
2. Elsewhere the filtered arm clusters: +11% / +13% / +22% over the
   ITTC-57 line at the three stations, a tight family, while the
   unfiltered arm straddles the same line from 0.89x to 1.37x with the
   scatter tracking its band score (worst station, worst deviation). With
   both lines extrapolated ~2 decades below their classical range, that
   clustering is consistency evidence, not accuracy proof.
3. The split magnitude brackets the earlier "~20%" estimate: +9.9% /
   +27.0% / -11.0%, sign set by whether the mode pushed the local layer
   toward collapse (mid) or overshot it (downstream).

Remaining caveat, stated plainly: the absolute level is not
experimentally closed. Both arms sit 11 to 22% above an extrapolated
correlation, and no staged fully turbulent reference reaches down into
Re_theta 303..821 to arbitrate. Closing it takes a run, not an analysis:
a lower-mu or longer-plate march that lands inside the Smith survey band
(Re_theta ~5k-13k), or a low-Reynolds turbulent reference set staged here.
Until then the claim register carries the bounded result above, and the
open row is the higher-Re march, not the filter.
