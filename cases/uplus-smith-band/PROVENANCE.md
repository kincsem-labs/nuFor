# Provenance - high-Re bridge march into the Smith band

Settles WHERE the #37 SA model-form verdict stops applying. Register #37
(main tip 0bd0fb5) attributes the absolute-cf gap to SA model form at
Re_theta ~700-1800, a LOW-Re verdict: the staged JAXA refs top out at
Re_theta 1000 while the frozen Smith survey files
(`../uplus-validation/data/smith_{4601..13189}.UMN`) start at 4601.
Bridging the sim INTO the Smith band tests regime-specificity: high-Re cf
landing near experiment confirms the verdict local to low Re; a persistent
gap escalates it.

OUTCOME OF THIS ATTEMPT: HONEST PARTIAL. Both commissioned low-mu arms
failed before reaching any admissible settled state; no valid sim-vs-Smith
cf cell exists and none was invented. What ships: the pilot/march receipts,
the failure signatures (a mechanism finding tying this case back to #30),
the crossing envelope showing where a feasible factor window would even
live, and the corrected-basis convention inherited from #37. See
`tables/band_comparison.csv` (void rows), `tables/crossing_envelope.csv`,
`tables/runs_inventory.csv`.

Analysis-only downstream of the archived marches. The frozen sibling
`cases/uplus-validation/**` is read, never edited; quadrature conventions
are replicated from `../uplus-cf-diagnosis/scripts/derive_cf_diagnosis.py`
(cited, not imported). No SA constant was touched.

## Route decision (pilots logged before commitment)

Two candidate routes to Re_theta >= 4601 were piloted per the brief:

| route | idea | pilot result | decision |
|---|---|---|---|
| R-A | lower mu on the identical grid/scenario (`UP_MUFAC` knob added to the probe; default 1.0 bit-identical) | 50k-step pilot clean, 103.9 steps/s, projected 1.43 h/arm <= 2 h gate | CHOSEN, then both factors failed mid-march (below) |
| R-B | longer/x-extent march at original mu | analytic rejection below | REJECTED |

R-B arithmetic (from the frozen baseline receipts, read-only): reaching
Re_theta 4601 at the downstream station needs x ~ 4.67 m on the canonical
grid family (theta ~ 4.07e-3 * x^0.648 fit of the frozen filtered-arm
profile set, corrected trapezoid basis). The canonical domain ends at
x = 1.2 with a FIXED 60-row clustered grid whose clustering is tied to the
wall physics, not to x: extending x ~4x multiplies cells ~4x AND march
time ~4x (same dt), i.e. ~16x the one-arm cost of R-A, projected ~90
core-hours against an 8 core-hour total. Edge-asymptote clearance at that
extent is fine (delta99/Y_TOP ~ 0.23 extrapolated), so the rejection is
pure budget, not physics. Skipped-with-arithmetic per the brief's R-B
clause.

## Step-budget arithmetic (pre-commitment)

Step count to t = 6.0 is acoustic/SA-source-locked and mu-independent:
pilot at MUFAC=0.25 advanced t = 0.05 in 4452 steps (dt_bar ~ 1.12e-5),
matching the #30 receipt's 535457 steps-to-t=6 filtered arm. Pilot B at
MUFAC=0.10 (filtered config): 50000 steps in 481.25 s = 103.9 steps/s.

- projected wall per arm: 535k / 103.9 ~ 5150 s ~ 1.43 h (<= 2 h gate) OK
- projected core-hours per arm: 1.43 h x 4 threads ~ 5.7 (<= 8 total) OK
- TWO arms would project ~11.4 core-hours > 8: the unfiltered (off) arm
  was NOT marched. Its column in `tables/band_comparison.csv` carries a
  structural note, never a number. Scientifically the filtered arm is the
  correct carrier anyway: #37 attributed the layer deficit ON the filtered
  arm, the defensible arm.

## The two attempted arms (both terminated early, receipts archived)

Full machine-readable ledger with sources per row: `tables/runs_inventory.csv`.
Archives live outside the repo under ~/smith-band-runs/ (arm-on-010-DIVERGED/,
arm-on-025-DIVERGED/: probe.jsonl, ckpt.bin, md5 receipts, summaries); the
distilled columns committed here are their format transplants.

| attempt | factor | terminal state | steps at kill | wall | cpu |
|---|---|---|---|---|---|
| arm-on-010 | 0.10 | DIVERGED: cf negative all 3 stations at t=1.0 (-2.8e-3/-8.6e-4/-2.6e-2), u_star floored at the solver's 1e-15, near-wall u sign-alternating up to 3.5x U_inf; umax/U already 3.47/4.70/4.70 at t=0.5 | 177871 (t=1.0) | 1725 s | 45:52 ps-TIME |
| arm-on-025 | 0.25 | PARITY-SATURATED despite UP_PFILT=even_odd: band scores 0.536/0.536/0.536 at t=0.5 with umax/U=1.286-1.287 (inadmissible under the #37 clause), growing to 0.97/1.03/1.03 at t=1.0 with alternation 1.00 everywhere | 93758 (t=1.0) | 1068 s | 29:35 ps-TIME |

Box handling notes (receipt hygiene): arm-on-010 launched under nice 19 and
was starved by external bursts (~2 effective cores; reniced to 0 mid-run);
divergence onset sits between the clean t=0.05 pilot and the t=0.5 dump, so
starvation is not the cause, but the honest record keeps the priority change
visible. arm-on-025 ran at plain priority, ~112 steps/s sustained, healthy
until the parity mode saturated it.

CPU spend vs budget: 2.0 core-hours total against the 8 core-hour cap
(0.76 arm-on-010 + 0.49 arm-on-025 measured ps-TIME; benches/pilots small
upper bounds). The stop-line fired after the second failure: the retry-one-
notch-soft clause was honored (0.10 -> 0.25), and the third-attempt option
was evaluated and declined on expected value:

- crossing envelope (table `crossing_envelope.csv`): a station crosses into
  the staged span when mu_factor <= (Re_theta_baseline_corrected / 4601)^(1/p)
  with p in {0.8, 0.857} (turbulent thickness-scaling bracket). Downstream
  station: factor <= 0.306-0.331. Mid station: <= 0.175-0.196 (deep inside
  the measured dead zone). Upstream: <= 0.089-0.105 (dead zone).
- the untested sliver (0.25, 0.33] is bounded BELOW by a measured HARD
  saturation at exactly 0.25 (band 1.03, worse than the UNFILTERED
  baseline's 0.28). A third attempt there has dominated expected value:
  die (likely, monotone worsening across the tested range) confirms the
  block; survive (unlikely) yields ONE marginal station, ambiguous verdict.
- factors >= 0.33 cannot cross by arithmetic at any station. Budget left
  unspent rather than spent on a dominated bet.

## Mechanism finding (connects #30, #37, this case)

The #30 parity-mode artifact blocks the bridge, not the Reynolds-number
physics. At baseline mu the even-odd production filter holds the band at
0.026 through t=6 (frozen receipt). As mu drops the SAME filter fails:
at factor 0.25 the mode saturates the band within t=0.5-1.0 despite being
enabled (measured above); at factor 0.10 the coupled march diverges hard.
Reading: lowering mu strengthens the production-shear feedback loop that
forces the collocated-grid parity mode (the #30 mechanism: centered
production sampling regenerates the alternating u), until the linear-
stability picture the filter was tuned at no longer holds. Consequence for
the register: the "higher-Re march" disjunct is not merely unrun, it is
BLOCKED at every factor that could reach the band, pending the deferred
#30 fix (staggered production sampling or equivalent). That makes the
model-form attribution of #37 harder to escape upward in Re, and gives the
next attempt a concrete prerequisite: land the staggered-production fix,
re-test the filter margin, THEN re-pilot the bridge.

## First-cell y+ consequence (RECORDED, per the brief)

nu drops 10x/4x, so first-cell y+ rises proportionally over the baseline
0.56-0.68 band at similar u*. Measured per station where u_star survived
(`tables/band_comparison.csv`, `yplus_first_cell`): factor 0.25 shows
2.51-2.68 (under the soft ceiling 7, because its u_star collapsed toward
the floor faster than 1:1); factor 0.10 rows carry NO y+ value because
u_star sat at the solver floor (1e-15) where wall units are meaningless.
Blank rather than misleading.

## Derivation chain

~/smith-band-runs/arm-*-DIVERGED/probe.jsonl (march telemetry, archived
outside the repo) -> `scripts/distill_march.py --arm <name>` ->
`data/<arm>/*.csv` (committed frozen inputs, format transplants only,
including the per-dump failure-signature timeline) ->
`scripts/derive_band_comparison.py` -> `tables/*.csv`. The gate
`gates.py` re-runs the derivation bitwise and asserts bounded findings
matched to these numbers. Nothing in this directory depends on the march
archives at gate time; the distilled CSVs are the committed input surface.

Smith reference handling: source-provided Cf headers parsed verbatim from
the frozen .UMN files (Clauser chart k=0.41 C=5.2 per the sibling
provenance note); linear interpolation in Re_theta between bracketing
files; NO extrapolation outside [4601, 13189] (out-of-span stations get
an empty value and a flag, never a clamped number). The 4980/4981 pair
are distinct ports 1 Re_theta apart; both stay in the table
(`tables/smith_ref_table.csv`).

## What this case does NOT claim

- No valid high-Re sim-vs-experiment comparison exists yet; every cf cell
  in band_comparison.csv is labelled measured-then-void. No rel_err
  percent is earned anywhere in this case.
- No SA constant was tuned toward any target (forbidden, untouched).
- The off-filter arm at this viscosity was not marched (budget); no
  statement is made about the unfiltered arm's high-Re behavior.
- The verdict logic (local vs systemic) lives in the docs page; gated
  bands here stay mechanical.
- Convergence in the strict dual-gate sense was never reached by either
  attempt (both terminated pre-settle); nothing here is presented as
  converged.