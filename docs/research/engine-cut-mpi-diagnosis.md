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