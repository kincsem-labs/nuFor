---
title: Gap 2 - multi-rank engine settle scoping
---

Question: how do we define and detect "settled" for a multi-rank engine
march, riding existing collective patterns without breaking determinism or
the step-count induction contract? Refs are at base e2363ee258ca (origin/main
at study time). IMPORTANT STATUS UPDATE versus the commission brief: #46
(Candidate A chemistry bands) MERGED mid-study as e2363ee, so this file
scopes against landed code, not an assumption; its implementation receipt is
`cases/engine-cut-chem-bands/PROVENANCE.md` with the byte-gate PASS excerpt
in `gate-pass.txt` (serial vs np=2,3,4 restart-bitwise, 244 s run). All
projections labeled; nothing benched here. Local survey labels G1-G6 resolve
to URLs in `citations.md`.

## What "settled" means operationally today (repo-visible quantities)

| quantity | where it lives | granularity | rank scope |
|---|---|---|---|
| per-step conserved residual (max abs change) | `crates/nufor-core/src/convergence.rs:107` `Convergence2d`; `measure` at `:147`; underlying `state_change2d` at `state2d.rs:88` | every step | EVERY rank (loop-level, `run_case_axi` at `main.rs:1419`, `term.measure(&st)` at `:1929`) |
| residual streak termination | `crates/nufor-cli/src/termination.rs:27` `Termination2d`; `keep_going` at `:52`; schema `residual_target`/`residual_streak` (`nufor-config/src/schema.rs:771,775`, streak default `:755`) | consecutive steps | every rank (same verdict by replication) |
| progress readout w/ residual | `main.rs:2512` `progress_readout`, on kept-sample cadence (`steps % 50 == 1`, `:1940`) | 50 steps | root print only (`is_root` gate `:1665`), value replicated |
| throat/chamber state history | `cases/chamber-throat/watch.py` sidecar -> `throat-history.csv`: step,t,throat_col,throat_area,throat_mdot,throat_p,throat_T,throat_M,chamber_* (`watch.py:24-27`) | output interval | CLI-side reader, post-run |
| wall-duty series | stride `WALL_DUTY_STRIDE = 50` (`main.rs:51`); sampled root-only at `:1970-1972` | 50 steps | rank 0 (state replicated, so lossless) |
| committed settle contracts | `cases/chamber-throat/gates.py`: choked/throat-contracts/CEA-agreement over the SHIPPED settled record (`settled/settled.json`, `gates.py:43-44`, docstring `:1-26`); `cases/engine-wall-bracket/gates.json` `settlement_criterion` block with qualified window fields + explicit `secondary_unsettled` reasons; claim-register rows | per campaign | CI-readable artifacts |
| stationarity criterion (drift/noise/slope-significance, Bartlett neff) | `cases/engine-wall-bracket/stationarity.py:135` `stationarity`, `best_window` at `:276`, `ols_fit` `:82`, `bartlett_neffective` `:103`; consumer `settled_observables.py:71` `settle`, `measure_all` `:152` | per observable series | offline analysis |

The load-bearing fact for multi-rank: the engine lane holds FULL REPLICATED
STATE on every rank (`cutcell_combustion_mpi.rs:6-7` module doc), and after
#46 the module doc now spells the widened induction: chemistry integrates
only each rank's own column band, its species planes ride the same plane
collectives, its stiffness report reduces by plain f64 MAX (exact,
order-free), and "every other stage -- the dt probe and the stop decision
included -- reads the replicated full state, so they agree across ranks bit
for bit and every rank marches the same number of steps"
(`cutcell_combustion_mpi.rs:100-106`). The residual tracker already sits in
the per-step loop OUTSIDE any rank gate (`main.rs:1696-1929` region:
snapshot/step/measure unconditional; printing/output root-gated at `:1665`,
non-root workers exit at `:2021`). A settle detector reading ONLY replicated
full state therefore produces a bit-identical verdict on every rank with
ZERO new communication. That is the structural gift this gap gets for free,
and it is why the candidates below add no collectives.

What today's residual is NOT: a normalized norm floor. It is the largest
absolute change the step made to the conserved field (`termination.rs:18`
says exactly this). Production codes floor NORMALIZED residuals; the delta
is named below, not silently imported.

## What production codes use (survey; G-numbered, cited)

| # | practice | citation | nuFor delta |
|---|---|---|---|
| G1 | steady SIMPLE loops terminate when initial residuals of listed fields fall below absolute thresholds (`residualControl`; `simpleControl::criteriaSatisfied` checks each against `absTol`) | G1, G2 | nuFor's streak tracker is the analog; missing piece is per-field normalization |
| G2 | transient mode: relTol + tolerance per corrector, capped outer correctors | G2 | no direct analog: nuFor engine lane is explicit time-marching, no inner correctors to count |
| G3 | residual floor on a monitored field, log10 scale (`CONV_FIELD=RMS_DENSITY`, `CONV_RESIDUAL_MINVAL=-8`), monitoring delay (`CONV_STARTITER`) | G3, G4 | nuFor residual is absolute max-change, not RMS-normalized; STARTITER analog = warm-up exclusion |
| G4 | coefficient-based settle: Cauchy consecutive-element criterion on DRAG/LIFT (`CONV_CAUCHY_ELEMS`, `CONV_CAUCHY_EPS`); all-fields conjunction stops only when EVERY monitored field passes | G3, G4 | nuFor analog: throat mdot / chamber p window stationarity; brackets already ship this pattern offline |
| G5 | periodic-flow windowing: `WINDOW_CAUCHY_CRIT`, `CONV_WINDOW_FIELD=(TAVG_DRAG,...)` | G4 | bracket `stationarity.py` is the richer form (drift vs noise vs slope significance, Bartlett effective count) |
| G6 | double-gate culture: a tripped convergence flag can fire mid-transient; require an independent observable agreement before declaring settled | in-repo evidence: the bracket's own gate recorded `qualified: false` for two legs whose drift biased the mean beyond noise (`gates.json` `secondary_unsettled`); stationarity docstring records the periodic-orbit premise REFUTED by measurement | adopt verbatim as settle doctrine |

Pattern distilled: production settle detection is a CONJUNCTION of a field
residual screen and an integral-quantity screen, with a warm-up exclusion
and a window-length rule. nuFor already owns both halves in pieces:
`convergence.rs` (screen 1) and the bracket stationarity machinery (screen
2). The gap is integration, not invention. Note SU2's conjunction semantics
(G3/G4: stops only when ALL fields pass) independently validate the
conjunctive design below.

## Interaction with #46 Candidate A chemistry bands (NOW MERGED)

#45 designed it; #46 (e2363ee) landed it: `chem_band_indices` tiles the grid
across ranks (`combustion_march.rs:687`), `chemistry_substep9_band` is the
index-set sibling sharing the `advance_cell` dispatch character-for-character
(`combustion_march.rs:712`, advance_cell call at `:735`; the disjoint-and-
covering partition invariant is tested at `:1097`), and the MPI call site
swapped to `chemistry_band_merge` (`cutcell_combustion_mpi.rs:649`, fn at
`:672`) with species planes riding MERGE 2's gather/bcast layout verbatim.
Consequences for settle:

1. NEUTRALITY. Settle quantities read the MERGED full state post-merge. Band
   partitioning changes evaluation locality, never merged bytes, so every
   settle detector input is invariant under #46. No coupling to design away.
   The gate-pass receipt shows the merged bytes are bitwise unchanged
   (`gate-pass.txt`), which is exactly the invariance settle needs.
2. BENCH COMPARABILITY. #46's exit criterion re-runs the #33 protocol at
   fixed step counts. A settle-driven early stop makes arms stop at
   DIFFERENT steps, poisoning the speedup comparison. Rule for the bench
   phase: settle detector OFF (or target unreachable) during #33-protocol
   reruns; evaluate settle savings as a separate measurement afterward.
3. COMPOUNDING. Per-step cost drops after #46 (projected class, unmeasured:
   ~1.5-1.8x vs np=1 at np=2, ceiling ~2.2-2.8x at np=4, per
   `cases/engine-chem-design/20-design-candidates.md:67-71`, PROJECTED,
   UNMEASURED), but post-settle waste does not shrink with per-step cost.
   The settle detector is what converts cheaper steps into a shorter march;
   its value grows exactly when #46 pays off. Sequencing consequence: build
   the settle criterion BEFORE any large-grid bench campaign, so campaigns
   can terminate on data instead of taste.

## Interaction with the #33 measured baseline

Measured, release build, 60-step fixture (`docs/research/engine-cut-mpi-diagnosis.md`
perf table, `:65-66`): np=2 speedup 0.59 (efficiency 0.30), np=4 0.30
(efficiency 0.075); chemistry ~78% serial / ~85% at np=2 of step time
(`:76-77`). Until #46's decomposition is BENCH-VERIFIED on this box, the
honest posture is correctness-first (byte-identical restarts at any np,
which #46 just demonstrated) and settle-for-shorter-march second. A settle
detector cannot fix negative per-step scaling; it removes WASTED STEPS after
settlement. Any claim that settle detection speeds up the current multi-rank
lane beyond terminating sooner would be invented; do not make it. After the
#46 rerun, if speedup turns positive, settle detection becomes the natural
companion for long bell contours where marches run for tens of thousands of
steps rather than the fixture's dozen.

## Candidates

### Candidate S-A - replicated-state settle stop, default off (SURVIVES, primary)

Mechanism. Extend the EXISTING per-step machinery, add no comm:

1. Residual screen: keep `Convergence2d` streak semantics
   (`convergence.rs:85` `record`, `termination.rs:52` `keep_going`).
   Optional addition behind a new default-off key: normalize the residual by
   a carried reference scale (e.g. the inlet mass flux or a running
   max-density) so targets become dimensionless like production norms
   (G3). Normalization divides the SAME replicated values on every rank;
   identical bits everywhere.
2. Observable screen: compute settle observables from replicated state on
   EVERY rank at existing cadences (throat mdot via `column_area` integrals
   at the sonic station, `cutcell_axi_geom.rs:462`; chamber p; wall net duty
   already sampled root-side at `main.rs:1970`). Apply the bracket's
   drift/noise qualification (`stationarity.py:135`, ported to a small Rust
   helper, or v1: streak of bounded swing around a running level).
3. Stop rule: conjunction (double gate, validated by G3/G4 semantics and by
   the repo's own false-flag history, G6). Field residual streak AND
   observable window both pass, plus a warm-up exclusion (do not judge
   before step W; SU2 `CONV_STARTITER` analog, G3). Only then may the loop
   end early; the stop verdict is a pure function of replicated state, so
   all ranks agree bit-for-bit and the serial twin (same residual math on
   the same numbers) stops at the same step.

Parity strategy. Default off = zero behavior change. When on:
- Byte gate `engine_cut_merges_notice_free_and_reproduces_the_serial_bytes`
  (`crates/nufor-cli/tests/mpi_cli_engine_cut.rs:225`) is UNAFFECTED: its
  fixture sets `final_time = 1.0e30` with `max_steps = 12`
  (`mpi_cli_engine_cut.rs:116`), so the stop decision rides the cap alone
  and the detector never fires there. Settle-on variants provably preserve
  schedules via the replication induction quoted above
  (`cutcell_combustion_mpi.rs:100-106`).
- Restart format carries one global time/step (`crates/nufor-core/src/restart.rs`:
  NUF2 magic `:22`, `pub step` fields `:47,:66,:127`), consistent with a
  shared stop; no format change.
- NO gate contract versioning required. If a committed gate ever wants the
  settle verdict itself, it becomes a NEW entry in the case-gate family
  (chamber-throat pattern: `tools/case_gates.sh` drives python gates over
  committed records), never an edit to an existing contract.
- New cheap test worth adding: settle ON with a reachable target, serial vs
  np=2..4, assert identical stop step and byte-equal restarts. The gate
  doubles as detector as before.

Complexity class. SMALL-TO-MEDIUM, rust-only, no Fortran, no kernels, no
restart format. Files (class-level): `convergence.rs` (+normalization knob),
`termination.rs` (pass-through), `main.rs` axi loop (~observables already
computed for readout/duty; add conjunction + warm-up), `nufor-config` schema
(additive `[time]` keys, default off), one small Rust helper for the window
criterion. Tests: +1 settle-on cross-np test; existing gates untouched.

Failure modes.
1. False settle mid-transient: residual dips while acoustic ringing persists.
   Mitigation is the conjunction plus warm-up window; the repo's own
   gate history shows single-signal flags misfire (G6: two bracket legs
   flagged unsettled precisely because their trend stood out of noise).
2. Oscillatory settling misjudged as noise: brackets measured damped
   oscillation with near-zero lag correlation
   (`stationarity.py` docstring); a pure floor misses it, the drift-vs-noise
   window catches it. Port the criterion, do not reinvent a threshold.
3. Detector accidentally reads a non-replicated quantity under some FUTURE
   decomposed lane: audit rule, stated here so it binds later: settle inputs
   come from merged full state only, same necessity class as the SRD tail
   (`cutcell_combustion_mpi.rs` module doc; pooling reach placement-
   dependent per diagnosis Correction 1).
4. Bench-policy mixing: arms with different settle settings compared as if
   alike. Pin policy per arm, as with threads x ranks in #45 failure mode 2.
5. Thread oversubscription inherits #45's policy: threads-per-rank x ranks
   <= physical cores.

### Candidate S-C - offline settle verdict on shipped records (SURVIVES, companion, ship first)

Mechanism. Zero solver surface. Extend the existing record pipeline
(`cases/chamber-throat/watch.py` + `distill.py`, bracket
`settled_observables.settle()`/`best_window`) into a settle-report step that
consumes `throat-history.csv` + `wall-duty.csv` and emits a qualified window
or a loud UNSETTLED verdict with the stationarity triple per observable. The
bracket campaign proves the pattern end to end on committed records
(`gates.json` `settlement_criterion` blocks with windows, qualified flags,
and surrogate-calibrated tolerances, `calibrate_settlement.py`); chamber-
throat ships the settled record itself (`settled/settled.json`) and its gate
reads it so numbers cannot drift from the march that produced them
(`gates.py:1-26,43-44`).

Parity strategy. Trivially none: reads artifacts, writes a report. The
verdict becomes a claim-register row with receipts, gated committed-mode
exactly like the bracket's. Shipping S-C first ESTABLISHES THE YARDSTICK
LANGUAGE (what a qualified window looks like on this fixture) that S-A then
consumes in-loop, de-risking S-A's criterion choice with data instead of
taste.

Complexity class. XS-SMALL, python-only, beside existing case tooling. No
solver files touched.

### Candidate S-B - collective force-balance hysteresis across ranks (KILLED for this architecture)

Idea: on a truly spatially decomposed lane, force/mass balance would ride an
allreduce with hysteresis (production codes settle forces via parallel
reductions). Killed IN WRITING because the engine lane replicates everything:
a reduction of replicated values is redundant work plus a NEW wire-arithmetic
surface. Sum reductions are order-dependent in f64; even though identical
orders on identical states stay deterministic today, adding wire arithmetic
where replication already guarantees agreement violates the lane's own
bytes-only-wire doctrine (MERGE 1/2 precedent, `cutcell_combustion_mpi.rs`
module doc `:18-37`; the sanctioned exact-reduce pattern introduced by #46 is
plain f64 MAX, order-free, never a sum, per `PROVENANCE.md`). Revisit ONLY if
a genuinely decomposed lane lands; then ride `gather_fields_mpi`/
`mpi_bcast_field` (`crates/nufor-core/src/ffi_mpi.rs:457,2776`) byte-only and
reduce post-gather, never on the wire.

### Killed options, consolidated

| option | reason killed |
|---|---|
| rank-local settle clocks (ranks may stop at different steps) | breaks step-count induction (`cutcell_combustion_mpi.rs:100-106`) and the single-global-time restart header (`restart.rs:22,47`); same structural break #45 killed for decoupled chem dt (its Candidate C) |
| tolerance-relaxed gates for settle | moves the byte contract by negotiation instead of measurement; the lane's shipped value IS bitwise equality (#46 just proved it survives real surgery) |
| subiteration/pseudo-time counters | no inner iteration structure exists in an explicit time-march; the analog is the streak window, already owned by `convergence.rs` |
| normalized-residual import WITHOUT streak + observable conjunction | single-signal flags fired mid-transient historically; SU2 itself pairs residual screens with coefficient Cauchy criteria (G3/G4) |
| wire-sum settle statistics in the replicated lane | redundant vs replication; adds order dependence for zero information (see S-B) |

## Parity-risk summary vs existing gates

| gate / contract | impact from S-A | impact from S-C |
|---|---|---|
| engine byte gate (`mpi_cli_engine_cut.rs:225`) | none (fixture cap-only, detector off); settle-on variant provably schedule-preserving via replication induction | none |
| `cases/mpi-parity/*` family | none (untouched lane) | none |
| chamber-throat committed gates | none | extends naturally (settle report joins `gates.py`-style checks) |
| claim register | new rows get receipts like any claim | same |
| restart format | none (one global time/step unchanged) | none |
| gate-contract VERSIONING | not required | not required |

## Recommended shape of "settled" for the integrated engine case

Conjunctive, warm-up-excluded, artifact-backed:

1. field residual streak: normalized per-step max-change below target for K
   consecutive steps (S-A screen 1);
2. throat mdot + chamber pressure window stationary by drift/noise
   qualification (S-A screen 2 / S-C criterion, ported from
   `stationarity.py`);
3. wall duty qualified where the leg has a wall (bracket pattern);
4. verdict recorded as a committed artifact (settled-record json + series),
   readable by a committed-mode gate, never as a bare stdout flag.

That is production practice (G1)+(G4) fused with the repo's own hard-won
stationarity machinery, at zero collective cost, with the byte gate intact.