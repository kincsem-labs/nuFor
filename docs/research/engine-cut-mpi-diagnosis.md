---
title: "Diagnosis: engine-cycle cut-cell cases under mpirun (rank-invariant fallback)"
---

# Diagnosis: the axisymmetric combustion class has no windowed MPI lane — and why forcing one would ship drift

Scope: bring the engine/combustion-class body-bearing cases (the chamber-throat
contour family, `wall_representation = "cut"`, `eos = "combustion"`) to MPI
multi-rank coverage as an extension of PR #24's windowed-slab cut-cell lane.

Date: 2026-12-17. Branch: `worker/trawler/engine-cut-mpi` (base main @ fe6fe77).
Stacks on #24 conceptually; carries no dependency on its code.

## What was found

1. **A serial cut+chemistry path exists and is deterministic.** The axisymmetric
   runner serves the class: `cutcell_combustion::advance2d_combustion_axi_cut_rk2`
   (wired at `crates/nufor-cli/src/main.rs` under `wall_representation = "cut"`).
   Two independent np=1 marches of the wall-regenerative case (50 steps) produce
   byte-identical VTK output (`sha256 332cfcd…`) and identical `wall-duty.csv`.
   The planar species kernel does NOT serve this class — `gamma_of` in
   `cutcell_planar_march.rs` answers `InvalidArgs` for Park5/Combustion — so the
   axi kernel is the only live path, which makes its behavior load-bearing.

2. **The defect: the axisymmetric runner had zero MPI dispatch.** Under `mpirun`,
   every rank executed the full serial march and raced on the same output files.
   Measured on the wall-regenerative case (110x40, h2o2 Li2004, mu=6e-5, 50 steps):
   np=2 wall 69.3 s vs 35.3 s serial (≈2x duplication); both ranks wrote the same
   `wall-regenerative.vtk`; no notice, no marker. The result happened to look
   rank-invariant (identical bytes) but by luck of duplicate computation, not by
   construction — and the race on shared outputs is a real corruption vector when
   output cadence differs across ranks' scheduling.

3. **Windowing this class with the #24 scheme is unsound today** — the honest
   finding that shaped the deliverable:
   - The #24 planar window relies on a **bounded stencil reach**: the MUSCL/HLLC
     divergence reads a five-cell budget, the Heun form evaluates twice, so a
     four-column halo contains all contamination. That bound is proven against
     the inviscid planar operator.
   - The axi combustion cut kernel's burned-gas source term pools face increments
     **ring-by-ring until the pooled volume reaches one cell**
     (`cutcell_combustion.rs` SRD pooling). The pooling geometry reads static
     `cut.vol`, but the *reach* is data-dependent: for some body placements the
     pool walks arbitrarily far before closing. No fixed halo contains it
     against every placement — the same failure class that made #24 refuse the
     planar viscous stencil (measured drift 3.1e-11 in x-momentum at np>=2 there,
     routed loudly to serial rank-0 instead).
   - The nine-species planes have **no gather/broadcast wrappers** outside the
     planar Fortran bridges; `mpi_bcast_state` moves the four conserved planes
     only. A windowed lane would need new collectives for `y` (NS=9 or 53
     planes), doubling the surface where a parity bug could hide.

   Shipping a windowed lane that passes the committed case while drifting quietly
   elsewhere is worse than no lane: it converts a known gap into hidden error.
   Per the project's own tie-break (#24's honest-uncovered list), the right move
   is the loud fallback.

## What ships

- `run_case_axi` gains the non-root guard the planar runner already carries
  (mirror of its catch-all): under mpirun, non-root ranks exit after
  `mpi_shutdown()`; rank 0 prints
  `no mpi lane serves the axisymmetric class yet; falling back to the serial
  rank-0 march` and marches serially. Both terminal exits finalize the session
  so mpirun never reports abnormal termination.
- New CLI gate `crates/nufor-cli/tests/mpi_cli_engine_cut.rs`: the
  wall-regenerative engine case at np=1..4 asserts (a) the fallback notice
  appears exactly once per rank count, (b) the run does NOT claim the
  `[mpi cut]` windowed-lane marker, (c) restart bytes are bit-identical to
  the plain serial march at every rank count — rank invariance by
  construction (one writer, one kernel), matching the planar lane's
  viscous-fallback gate shape.
- This document.

## Verification (this branch, release build, OpenMPI 5.0.2)

| check | result |
|---|---|
| np=1 serial determinism, wall-regenerative 50 steps | restart/vtk byte-identical across two runs |
| np=2 wall-regenerative 50 steps (post-fix) | RC=0, notice printed once, restart.nuf2 sha256 `32c1f167…` == serial |
| `cargo fmt --check` | clean |
| `cargo clippy -p nufor-cli --all-targets` | clean |
| `cargo test -p nufor-cli --test mpi_cli_engine_cut` | see gate table in the PR |

Pre-fix probe numbers kept for the record: np=2 duplicated march, wall 69.313 s
vs 35.308 s serial, identical VTK content written twice (race), zero notices.

## What remains uncovered, and why

- **Multi-rank engine cycles.** Still single-writer. The route to a real lane
  requires (a) a bounded-form source-term pooling or a mid-step exchange sized
  to the measured worst-case reach across the committed geometries, and (b)
  species-plane collectives with their own parity gates. Both are research-sized;
  neither belongs forced into this rung.
- **The curvilinear axi runner** (`run_case_axi_curv`, sphere-cone O-grid) has
  the same zero-MPI-dispatch posture as `run_case_axi` did pre-fix. Left
  untouched here deliberately: it is a separate mesh family, out of the
  engine-cycle class's scope, and duplicating the guard without a gate for it
  would add untested surface. Flagged for a follow-up commission.
- **Park5 cuts, park2t cuts, SA cuts** keep their #24-era refusals unchanged;
  this branch adds nothing to those lanes.

## Follow-up (2026-12-17, branch `worker/trawler/engine-cut-lane`): both prerequisites fell; the lane shipped

The three findings above stand as measured, but two claims about them were too
strong, and correcting them is what unlocked the lane. This section supersedes
"What remains uncovered" and the fallback contract in "What ships".

### Correction 1: the pool reach is placement-dependent, not flow-data-dependent

The SRD ring walk reads ONLY the static `cut.vol` plane -- pool membership is a
property of where the contour falls against the grid, never of the flow state.
Measured on the committed chamber-throat geometry (110x40 h2o2 Li2004 mu=6e-5,
the #25 fixture) across nine placements, reproducing the campaign in
`crates/nufor-core/tests/engine_pool_reach.rs`:

| placement      | cut cells | max reach | rings | overshoot |
|----------------|-----------|-----------|-------|-----------|
| committed      | 159       | 9         | 9     | 6.39x     |
| shift +1 col   | 131       | 1         | 1     | 6.39x     |
| shift -1 col   | 159       | 1         | 1     | 6.76x     |
| shift +2 col   | 130       | 1         | 1     | 6.39x     |
| shift -2 col   | 158       | 1         | 1     | 6.76x     |
| shift +1 row   | 148       | 9         | 9     | 6.40x     |
| shift -1 row   | 159       | 5         | 5     | 8.93x     |
| shift half col | 135       | 1         | 1     | 6.50x     |
| shift diagonal | 238       | 1         | 1     | 7.49x     |

The reach VARIES across placements (1 to 9 cells) and stays finite and bounded
by the discretisation (box growth saturates at the domain edges; overshoot stops
one ring past the target volume, worst 8.93x here). So the diagnosis was right
that NO fixed halo contains the reach against every placement -- a widened halo
(route A) was correctly rejected -- but the reason it cannot be made sound is
the VARIANCE, not unboundedness. That distinction mattered: a walk whose
membership is static and fully replicated needs no containment at all.

### Correction 2: the species planes already had collectives

`gather_fields_mpi` (`nfor_mpi_gather_nf`) gathers ANY nf plane-major fields
through the same slab decomposition as the conserved four, and
`mpi_bcast_field` broadcasts any f64 buffer from rank 0. No new Fortran was
written: prerequisite 2 dissolved into calling the existing generic pair.

### What shipped instead: replication + split-merge (#24's trick, extended)

Every rank holds the full state and species planes; one kernel call splits:

1. HALF A (windowed): flux sweep + per-cell increments run on the owned slab
   widened by a five-column halo (the #24 floor of four plus one column for the
   closed-face slot margin) through the SAME shared stage functions the serial
   kernel calls, on COPIES of the parent grid's widths/centers -- bit-identity
   at owned columns by construction.
2. MERGE 1 (bytes only): owned increment strips -> `gather_fields_mpi` ->
   `mpi_bcast_field`; arithmetic never rides the wire.
3. FULL TAIL (replicated, zero communication): SRD pooling, positivity guard,
   viscous wall, scaffold restore run verbatim on the merged full state via the
   serial stage functions. Identical arithmetic on identical numbers on every
   rank => states stay bit-identical by induction, and the pooled neighborhoods
   need no halo because nothing communicates inside the walk. This is what
   neutralizes the variance finding above.
4. HALF B (windowed): aperture-weighted species transport on post-tail slices,
   riding the immutable mass-flux sweeps HALF A retained; owned species strips
   merge through the same generic collectives.
5. The rk2 wrapper mirrors the serial one exactly (clone/kernel-twice/average,
   post-step dt probe, chemistry substep), all full-state and identical across
   ranks by induction; stop decisions therefore agree everywhere.

Serial and MPI lanes share ONE implementation of every bounded stage
(`cutcell_combustion.rs` stage functions, commit c6e01df); drift between them
is structurally impossible short of a wiring error, which the gate polices.

### Gate results (committed geometry, OpenMPI 5.0.2, this branch)

| check | result |
|---|---|
| np=1 determinism (refactor invariant) | sha256 stable across two runs (`e1f6e821...`) |
| np=2 notice-free execution | 0 fallback notices, marker `axisymmetric-mpi-cut`, exit 0 |
| np=2..4 restart parity vs serial | BYTE-IDENTICAL at every rank count (gate `engine_cut_merges_notice_free_and_reproduces_the_serial_bytes`) |
| `cargo test --workspace` | clean (see PR verification table) |
| clippy + fmt `-D warnings` | clean |

Wall-time note for the record: the debug-build engine march is dominated by the
flux closures (~37 s serial / ~68 s np=2 over 12 steps on this box); speedup
characteristics are a release-build question, out of this rung's scope.

(Update: the release build is measured below under "Perf follow-up". The answer
is net-negative at every rank count, and the attribution differs from the debug
guess there: the chemistry substep, not the flux closures, carries most of the
per-step cost.)

### Still uncovered (unchanged from above)

The curvilinear axi runner keeps its non-root guard posture; Park5/park2t/SA
cuts keep their #24-era refusals; non-Li2004 combustion lanes fall back loudly
(the merged kernel mirrors the serial one's hardcoded Li2004 flux-closure lane,
and says so rather than serving a second mechanism quietly).
