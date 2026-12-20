# Sequencing toward ONE INTEGRATED VERIFIED ENGINE CASE

This file turns the two studies into a dependency graph and a build order.
Dependencies onto landed work use short codes: **#45** = chem-design study
(`cases/engine-chem-design/`, merged d687038), **#46** = Candidate A chemistry
bands (`crates/nufor-core/src/combustion_march.rs:687,712` +
`cutcell_combustion_mpi.rs:649`, merged e2363ee). Projections stay labeled;
nothing here adds compute beyond what a future implementation phase would run.

## Dependency graph

```
                    (landed)                 (landed mid-study)
              #45 design study -----------> #46 chem bands merged
                    |                            |
                    | sets parity-by-construction | makes per-step cost drop
                    | precedent                   | (projected, unmeasured)
                    v                            v
        [P0] bench rerun of #33 protocol   settle economics change
             fixed steps, detector OFF      (wasted-steps term now matters)
                    |
        +-----------+-------------+
        |                         |
        v                         v
[P1] S-C offline settle       [P2] width-audit refactor
     verdict on shipped          (dxs/dys through cut volumes +
     records (python-only)        ClosedFace areas); bit-neutral
        |                        on uniform grids; gates absorb
        | establishes            unchanged
        | yardstick language        |
        v                           v
[P3] S-A in-loop settle    [P4] Option A pilot: clustered non-uniform
     stop, default off,         grid + analytic Rao/bell meridian
     + settle-on cross-np       polygon via existing file-mesh path
     test (serial vs np=2..4)      |
        |                          | re-run pool-reach campaign on
        +------------+-------------+ clustered placements (P2 prerequisite)
                     v
              [P5] integrated engine case candidate:
              larger-eps contour, clustered grid, settle-qualified
              march, committed record + gate entry
                     ^
                     | later, separate commission only
              [P6] Option B: O-grid past sphere-cone into
              combustion closures; NEW gate family required
              (curvilinear axiym currently uncovered - diagnosis :53)
```

## Why this order

- **P0 before P3.** The settle detector changes WHEN marches end, so it must
  not contaminate the fixed-step bench that validates #46's speedup claim.
  Run the #33-protocol rerun first with any new keys at their defaults
  (detector off); only then wire settle logic in. This mirrors #45's own
  sequencing discipline (bench with the contract held constant, `30-sequencing.md`).
- **P1 before P3.** The bracket already proved the offline verdict pattern on
  committed records (`gates.json` `settlement_criterion`, qualified windows,
  explicit `secondary_unsettled` reasons); chamber-throat proves the
  settled-record-as-artifact pattern (`settled/settled.json`). Porting that to
  throat-history/wall-duty costs one python step and fixes the criterion
  language (drift/noise/slope-significance from `stationarity.py:135`) before
  any solver code depends on it. Cheap, reversible, zero parity surface.
- **P2 before P4.** The width audit is a correctness prerequisite for ANY
  non-uniform background grid under the cut lane: today cut volumes and
  ClosedFace areas hardcode `g.dx` constants (`cutcell_combustion.rs:653,730,
  1436`; `cutcell_axi_geom.rs:396,417`) while dt scaling already reads
  per-cell widths (`:178,187,495,502`). Because `Grid2d.dxs[i] == g.dx`
  elementwise on uniform grids (`grid2d.rs:79-80` fills them from the scalar),
  the fix is bit-neutral where every existing gate runs - which is exactly why
  it can land BEFORE clustering arrives instead of dragging it down.
- **P4 after P2, with a reach re-measurement.** Clustering changes SRD pooling
  placement distribution; the reach is placement-dependent (1-9 cells measured,
  worst overshoot 8.93x, diagnosis Correction 1). Re-run
  `engine_pool_reach.rs`-class measurement on the clustered contour before any
  halo reasoning is trusted. This is a finding-driven gate, not a guess.
- **P3 parallel to P4** once P1/P2 land; they touch different files
  (`convergence.rs`/`termination.rs`/schema vs geometry/kernel), so both can
  proceed without merge contention. The shared invariant either way: settle
  inputs come from MERGED full state only; no wire arithmetic added
  (S-B kill rationale).
- **P5 is the integration point**, deliberately last among near-term items:
  it needs the contour generator (Option A), the clustered grid (P4), the
  settle yardstick (P1) and in-loop stop (P3) simultaneously. It ships as a
  NEW case directory with its own committed record and a NEW case-gate entry
  (`tools/case_gates.sh` family), never an edit to an existing contract.
- **P6 deferred by design.** Option B needs its own serial twin FIRST and a
  whole new MPI gate family (curvilinear axiym has NO gate today - diagnosis
  `:53` "Uncovered"). Nothing in P1-P5 depends on it; a commission wanting
  mapped-grid bells opens it independently.

## Exit criteria per phase (what "done" means, receipts-first)

| phase | exit criterion | receipt form |
|---|---|---|
| P0 | #33-protocol rerun at np=1..4 under #46, fixed steps, byte-identical restarts reproduced on THIS box | bench CSV + sha table beside the diag doc; positive-speedup verdict or loud negative |
| P1 | settle verdict over chamber-throat + bracket series reproduces committed `duty_settled`/`settlement_criterion` blocks; UNSETTLED on a truncated window | report json + gate-style pass line; committed-mode runnable |
| P2 | width-audit lands; ALL existing gates byte-unchanged (uniform-grid neutrality proven by regression, not argument) | existing-suite PASS record; zero diff to gate outputs |
| P3 | settle ON reachable-target test: serial vs np=2..4 identical stop step + byte-equal restarts; detector OFF leaves every schedule untouched | new test name + PASS; byte gate still green unedited |
| P4 | pooled-reach re-measurement on clustered contour published; march survives horizon with no floors; throat area step profile checked for sawtooth | reach table beside `engine_pool_reach.rs` output; field checks |
| P5 | integrated case: qualified settle window on throat mdot/chamber p (+ wall duty if legged), contracts hold, committed record + NEW gate entry pass | case dir + gate PASS in CI |
| P6 | separate commission: curvilinear combustion serial twin byte-gated before ANY mpi work | new gate family, out of scope here |

## What could reorder this plan

- P0 turning NEGATIVE even post-#46 would not stop P1-P3 (they reduce wasted
  steps regardless of per-step cost) but WOULD remove the urgency framing of
  P5's multi-rank motivation; single-rank long marches still benefit.
- A future moving-mesh commission revives option C / GCL machinery
  (citations 2, 5, 6) - noted in GAP 1's kill section, not planned here.
- Any request to gate the settle verdict itself stays inside the additive
  case-gate family; gate-contract VERSIONING remains unnecessary across all
  phases (see both studies' parity tables).