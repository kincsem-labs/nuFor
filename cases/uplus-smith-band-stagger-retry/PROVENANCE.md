# Staggered-sampler retry: negative result

Attempt to unblock the #38 high-Re bridge by implementing its stated
prerequisite: a staggered production-shear sampler for the SA transport
(the deferred #30 fix idea). The fix was implemented, passed every
engineering gate including bit-exactness-when-off and a canonical-case
regression pair, then FAILED PHYSICS: both killed factors reproduced the
#38 failure family FASTER. Code was reverted to main unchanged; this
case archives the attempt as a committed receipt so the register's old
"retry prerequisite: staggered production sampling" guidance cannot waste
another 8-core-hour budget.

## What was built (then reverted)

A third `production_filter` variant, `even_odd_stagger`: the binomial
wall-normal smoothing step (u_j += (u_j-1 - 2u_j + u_j+1)/4) applied to
ODD interior rows only, splitting the production-shear sampling by row
parity; even rows and edge rows pass through raw. Intended mechanism:
break the one-row-shift invariance the near-wall u+ checkerboard needs to
reinforce coherently, WITHOUT touching physics constants. Wired through
config schema (`sa_production_filter = "even_odd_stagger"`), CLI mapping,
serial + threaded kernels, and the probe knob `UP_PFILT=even_odd_stagger`.
Default OFF preserved byte-for-byte pre-change numerics. Constants frozen;
no SA parameter tuned. Full workspace tests, clippy -D warnings, fmt and
repo hygiene were green at implementation time.

## Engineering gates: PASSED

1. Bit-exact-when-OFF, proven at runtime: the pre-change binary (md5
   6f61c66df088f54ec447f7aa9fd728f7) and the post-change binary (md5
   f805948d8cb807fd98f63276efb8ca94) each marched the canonical setup
   (160x60, first_cell 5.18e-5, growth 1.2, MU_BASE, filter unset) to
   t=0.5; both banks are byte-identical: probe.jsonl md5
   d02ac46b35320f19061806ce8616c6c4, ckpt.bin md5
   b6e7c6ab4ad7b95a9f2fe5b95cbd4cc0, confirmed by md5 AND cmp. Archive
   dirs: bitexact-pre, bitexact-post.

2. Baseline regression pair at factor 1.0 to t=1.0 (archive dirs reg-off,
   reg-evenodd, reg-stag): off vs stagger per-station final cf agrees
   within 0.406% worst case; stagger band <= 0.0187 vs off <= 0.0132;
   both arms worst umax/Uinf <= 1.0002; the off leg reproduces the
   frozen #30 series value (cf_ratio_mid 1.761999 vs the published t=1.00
   entry 1.762). The canonical case is NOT degraded by the variant.
   Numbers: data/reg-off/sim_stations_final.csv,
   data/reg-stag/sim_stations_final.csv, tables/runs_inventory.csv.

## Physics: FAILED (both factors, faster than #38)

Both killed factors ran under `UP_PFILT=even_odd_stagger` supervised by
the #38 kill criteria (negative-cf persistence, parity-lock, overshoot
growth). Terminal states at the last banked dump:

| factor | archive dir | terminal state | steps |
|---|---|---|---|
| 0.25 | surv-025 | KILLED k3-overshoot-growth, t=0.500006, umax/Uinf=1.837920; parity lock INTACT: band 0.983168-0.992105, alternation 1.00 at all three stations, cf still positive | 46169 |
| 0.10 | surv-010 | KILLED k3-overshoot-growth, t=0.500001, umax/Uinf=8.657035; upstream station already inverted (cf=-3.873356e-3, u_star floored 1e-15), mid/downstream bands 3.197759/2.342578 | 23828 |

Contrast with #38 (frozen, sibling case): the filtered arm-on-010 held
positive cf at ALL stations through t=1.0 before collapsing to -2.57e-2;
the filtered arm-on-025 saturated to band 1.03 only AT t=1.0. Under the
stagger sampler the 0.10 factor inverted BEFORE the first dump past t=0.5
completed, and the 0.25 factor locked at band ~0.99 with alternation 1.00
whereas the whole-field filter had shown 0.536 at t=0.5 growing later.
Phase-splitting the sampling stencil did not remove the coherent
regeneration path; the whole-field binomial evidently supplied more
regularization than the phase-alternation hypothesis assumed. Reading:
lowering mu strengthens the production-shear feedback regardless of which
sub-stencil phase evaluates it. This attribution is an INFERENCE from the
signatures; the gate pins the signatures, not the cause.

## Budget ledger

tables/runs_inventory.csv: 5.85 core-h EST upper bound of an 8 core-h
budget (basis wall_s * threads / 3600; supervised children exited before
ps could sample TIME, so every row is flagged EST upper bound). All arms
ran nice -19, serialized, with free-memory checks before launch. Raw
march archives (STATUS.txt, T0/T1 epochs, command.txt, probe.jsonl,
ckpt.bin with UPPRKPT1 headers) stay in the operator's march-archive
workspace outside the repo, named per the inventory's source column.

## Non-claims (explicit)

- No accuracy claim anywhere: no arm reached an admissible settled state;
  band_comparison.csv ships six void rows, zero error percents, zero Smith
  interpolations. The admissibility rule embedded in the table: admissible
  iff max(u) <= 1.02 U_inf AND cf > 0 (#37 clause); theta<0 is not a
  discriminator (#37 finding f).
- No convergence claim: nothing here settled.
- No extrapolation into the Smith span: the frozen sibling envelope
  (../uplus-smith-band/tables/crossing_envelope.csv) remains the authority;
  nothing was recomputed or extended.
- No claim about the unfiltered (filter-unset) arms at lowered mu under
  this implementation: those were not marched (budget arithmetic above).
- The register row "bridge blocker ... retry prerequisite: staggered
  production sampling" is FALSIFIED as guidance: the prerequisite was
  built and tested; it does not unlock the bridge. The blocker itself
  (#30 parity mode blocking every candidate factor) stands UNRESOLVED.
  Any future attempt needs a different mechanism, not a re-run of this one.

## Reproduction

    python3 cases/uplus-smith-band-stagger-retry/gates.py

reruns derive_tables.py and compares bytes; the bounded findings (locked
signature at 0.25, fast-divergence signature at 0.10, regression pair
tolerances, budget closure) fail red if any frozen number moves.
Distilled inputs regenerate from the archived march dirs with
scripts/distill_march.py <march-dir> --arm <name>, conventions verbatim
from the sibling case.