# Design candidates — decomposing the replicated Li2004 chemistry

Scoring frame, from #33's measurements (docs/research/engine-cut-mpi-diagnosis.md):
chemistry_substep9 = 78% (serial) / 85% (np=2) of step time; per-rank CPU
~= equal at every np (total core-s proportional to ranks: 93/274/597 at
np=1/2/4, 60-step fixture). The residual 15-22% is the replicated tail
(SRD pooling, positivity, viscous wall, scaffold) + entry closures + dt
probe + windowed halves. Every speedup figure below is PROJECTED, UNMEASURED,
derived arithmetically from those measured shares; none was benched.

## Candidate A — rank-local chemistry bands + byte-merge (SURVIVES, primary)

### Mechanism
Everything outside the chemistry substep stays EXACTLY as shipped today:
full replicated state, windowed HALF A/B, replicated tail, full-state dt
probe, identical step counts (the induction contract at
`cutcell_combustion_mpi.rs:98-101`). Only the last act of
`engine_cut_step_merged_rk2` changes (`:639`):

1. rank r integrates chemistry for a DISJOINT band of cells — owned
   columns of `MpiSession::case_init`'s x-slab decomposition (contiguous),
   or an interleaved round-robin of columns (balance hedge; see failure
   modes). Per cell it calls the SAME `chem_kernel::advance_cell` the
   full-field loop calls (`combustion_march.rs:655`) — no kernel edit, no
   Fortran, no reorder of any floating-point op.
2. the ranked local species planes ride the EXISTING byte-only collectives:
   `gather_fields_mpi` -> rank 0 -> `mpi_bcast_field` -> every rank's full
   species planes. Same pattern MERGE 1/MERGE 2 already use
   (`cutcell_combustion_mpi.rs:466,:529`), same dummy-pointer handling for
   zero-width slabs (`:464-465`).
3. the per-call return `(dt, oversub)`: dt is unchanged (full-state probe,
   pre-chemistry). oversub is the max over cells of a per-cell quantity —
   max is exact and order-free in f64, so riding the rank-local maxima as
   one extra gathered field and reducing in Rust yields the bit-identical
   global max with zero arithmetic on the wire. (The CLI cut lane
   discards it — `main.rs:1848 Ok((dt, _))` — but the core API contract
   should stay honest rather than silently narrow.)

New surface: one band-restricted sibling of `chemistry_substep9` in
`combustion_march.rs` sharing the `advance_cell` dispatch body (index-set
argument instead of "all n"); the call-site swap in
`cutcell_combustion_mpi.rs`. Nothing else.

### Why parity survives BY CONSTRUCTION (not by tolerance)
- The per-cell map y,(rho,e_int,dt) -> y_new is a PURE function of that
  cell's own data. Repo proof, not assumption: the module comment at
  `combustion_march.rs:613-616` ("the cells are independent ... the slab
  split changes no number") and the gated receipts — claim register
  "Threaded slab-parallel chemistry" (`docs/research/claim-register.md:152-163`):
  13,621/13,621 entries bitwise vs serial under 4-thread slab split, and
  "Valid because per-cell chemistry depends only on its own state."
- Partitioning changes only WHICH rank evaluates a cell, never the inputs
  to advance_cell nor the arithmetic inside it. Merging moves bytes; the
  lane's own MERGE 1/2 precedent is already byte-gated.
- Gate status: NO EDIT REQUIRED. The existing
  `engine_cut_merges_notice_free_and_reproduces_the_serial_bytes` compares
  restart bytes serial vs np=2..4; it re-validates the change automatically
  and turns loud-red on any wiring slip (partition gap, double-cover,
  layout bug). This is the strongest parity posture available: the gate
  doubles as the regression detector for the new code path.
- Residual risk list (all gate-caught, none silent): band partition must
  cover every cell exactly once (unit-testable as set arithmetic over
  indices, no floats); species plane layout must match the gather/bcast
  convention (proven generic, reused verbatim); oversub reduce must be max
  (exact), not sum (order-dependent).

### Expected speedup class (projected, unmeasured)
Amdahl on the measured shares, ideal balance, same total core budget:
- np=2: per-rank ~= tail/probe 15-22% + chem 78-85%/2 => ~0.55-0.65 x
  serial wall => SPEEDUP ~1.5-1.8x vs np=1 (vs today's 0.59).
- np=4: ~0.35-0.45 x serial => SPEEDUP ~2.2-2.8x ceiling (vs today's
  0.30); realistically below ceiling: comm (one extra 9-plane gather+bcast
  per rk2 step; ~317 KB payload at 110x40 — negligible), imbalance, and
  the 4-physical-core box forcing threads x ranks <= 4.
Honest bound statement: even at ideal scaling the whole-march ceiling is
set by the REPLICATED residue (15-22%), so ~4-5x is the asymptote at any
np; the decomposition converts the lane from net-negative to genuinely
sub-linear-scaling, and its strategic payoff is larger grids / multi-node
(where per-rank slabs outgrow halo overhead), not magic on the 4400-cell
fixture. Assumptions labeled: measured input = #33 shares only; balance
factor, comm latency, turbo-throttle variance unmeasured until the bench
phase re-runs #33's protocol.

### Complexity estimate
- Files: `crates/nufor-core/src/combustion_march.rs` (+~30 lines, band fn
  sharing the advance_cell loop), `crates/nufor-core/src/cutcell_combustion_mpi.rs`
  (~30 lines swapped at :639 + doc-comment update), tests: ZERO required
  edits (existing gate is the validator); optionally +1 unit test (band
  partition coverage) and the #33-style bench receipt re-run.
- No Fortran, no kernel internals, no config schema, no restart format.
- Estimate: small-to-medium single PR; the riskiest line is the call-site
  swap, fenced by a gate that needs no editing.

### Failure modes
1. Load imbalance: contiguous bands can park the flame (many substeps,
   high rate_scale) on one rank. Mitigation knob: interleaved column
   assignment (parity-neutral — per-cell purity makes ANY fixed partition
   legal). Decide from bench data, not taste: contiguous first (simplest
   diff), interleave only if the bench shows skew.
2. Thread oversubscription: #33 measured the tax (T=4 x np=2 = 8 workers
   on 4 cores; np=2 ratio degraded 1.01->1.48 across the thread sweep).
   Policy: threads_per_rank x np <= physical cores; bench arms must state
   the product.
3. Zero-width slabs at np > nx: reuse the shipped dummy-pointer pattern.
4. Consumer drift: if a future consumer starts reading oversub from the
   cut lane, the packed-max reduce keeps it exact — noted so nobody
   "optimizes" it into a sum later.
5. Scope creep toward the replicated tail: SRD pooling CANNOT join this
   party — placement-dependent reach 1-9 cells, worst overshoot 8.9x
   (`crates/nufor-core/tests/engine_pool_reach.rs`; diagnosis Correction
   1). The tail stays replicated by necessity; its share bounds the
   ceiling. Do not let the implementation phase reopen it.

## Candidate B — shared cached source terms with periodic resync (KILLED)
One evaluator rank computes all cells' chemistry; others receive species
planes by bcast. Kills replication of EVALUATION but not of WORK: total
chemistry flops are unchanged and serialize onto one rank, so the wall
floor equals the serial chemistry time — best-case speedup bounded by
1/(non-chem share) ~ 1.2x at the measured 78-85%, strictly below A's
1.5-2.8x, while ADDING staleness machinery: a cache only helps if steps
reuse evaluations, but the marched state changes every step, so a
fresh-every-step cache is just A's merge with extra hops, and a
stale-between-resyncs cache changes trajectories (parity break) for a
hit-rate that laminar chamber marching will not deliver — ISAT's 100-1000x
in PDF turbulence (Pope 1997; Cornell TCG page) rides recirculating
composition-space revisits, a property this quasi-1D laminar seed lacks.
Killed: dominated on speed, complex, parity-hostile in every variant.

## Candidate C — rank-decoupled local dt substepping (KILLED)
Decoupling chemistry dt per rank breaks the shared stop/dt contract the
entire lane's induction rests on ("every rank marches the same number of
steps", `cutcell_combustion_mpi.rs:99-101`; restart format carries one
global time/step). Trajectories fork from step one; the byte gate fails
by construction with no offsetting win — inner per-cell adaptivity
(li_arm's tau*0.2 substeps, 512 cap, `chem_kernel.rs:178-211`) already
handles stiffness INSIDE the shared outer dt, which is where the measured
cost actually concentrates. A tolerance-based gate relaxation would buy
nothing measurable. Killed: structural parity break, no compensating gain.

## Candidate D — deferred-reaction cadence / species-transport split (KILLED)
Running chemistry every m-th flow step (strang-staggered family: Yu/Bai
JCP 2012; EDC staggered-split OpenFOAM study) reduces passes but changes
the SCHEME: operator-split error grows with m, trajectories diverge from
serial, byte-parity dies deliberately. The cited lineage accepts that
trade with validation burdens appropriate to engineering LES codes — not
to a lane whose shipped contract is bit-identical restarts. Legitimate
ONLY as a separate, non-parity, tolerance-gated performance lane if the
manager ever commissions one; recorded here as a negative result with the
reason intact. Killed for this class.

## What was considered and rejected pre-writing (negative results)
- Halo-partitioning the SRD tail: ruled out by MEASUREMENT, not opinion —
  reach varies 1-9 cells across placements of the committed contour
  (engine_pool_reach.rs), so no fixed halo contains the walk; the lane
  already rides it on merged full state for that reason. Dead end, do not
  retry with wider halos (diagnosis Correction 1 said so first).
- Parallelizing the dt probe / entry closures by splitting their loops:
  they are reductions (smax, beta_min) — exact and cheap relative to
  chem; splitting them adds collectives for <few-% share. Not worth the
  surface now; revisit only if post-A profiles show the residue grown.
- Swapping the cell integrator for CVODES-class stiffness (Cantera/SUNDIALS
  practice): changes every trajectory -> parity break; belongs to a
  hypothetical high-fidelity non-parity lane. See survey rows 4-6.