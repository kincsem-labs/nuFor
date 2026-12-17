# CHECKPOINT — trawler engine-cut-lane (2026-12-17, rev 2)

Job: REAL multi-rank axisymmetric engine lane. Branch worker/trawler/engine-cut-lane (rebased onto origin/main @ 3e83be3, docs-only delta).
Isolation: ONLY ~/Bots/nuFor-trawler. Never touch ~/Bots/nuFor.
Lock: trawler HELD by this worker (assignment matches).

## FINAL DESIGN (supersedes rev-1 halo sketch)

Kernel audit result: SRD membership (nbrs) is built ONLY from static cut.vol; its consumed
value is the updated state. Species transport is face-adjacent and consumes the retained
mass-flux sweeps. Viscous recomputes its own face fluxes from state. Chemistry is per-cell
independent. Therefore NO halo needs to contain SRD's ring walk:

Per kernel call K (split-merge, mirrors serial stage order exactly):
1. HALF A (windowed, halo 4 = #24 floor, clipped): closures/dt/smax/beta_min on FULL
   replicated state; compute_axi_fluxes_with_refs on window grid (domain l_ref, real BC at
   domain edges, Transmissive interior seams); closed-face wall flux installation filtered to
   window cells (remapped); divergence -> owned-column increments (4 planes).
2. MERGE 1: nfor_mpi_gather owned increment strips -> rank 0 assembles full increments ->
   mpi_bcast_field packed interleaved. Bytes only.
3. FULL-TAIL on every rank, ZERO communication, verbatim serial code: land increments ->
   SRD ring pooling (prereq 1 DISSOLVED: unbounded reach rides replicated identical state) ->
   positivity guard -> transport_props + add_cut_combustion_viscous (full g/cut) -> scaffold
   restore (body_cache full). State remains bit-identical across ranks by induction.
4. HALF B (windowed): transport_species_apertatures on window slices with RETAINED half-A
   mass fluxes + post-viscous y/rho from replicated full state; renorm window cells.
5. MERGE 2: gather_fields_mpi nf=ns owned species planes -> rank 0 assembles -> mpi_bcast_field
   flat plane-major. (prereq 2 DISSOLVED: existing generic collectives, zero new Fortran.)

RK2 wrapper mirrors serial: two K calls + averaging + renorm + dt probe + chemistry_substep9,
all full-state on every rank (identical by induction). Collectives per K: 2 gathers + 2 bcasts.
resid: serial resid feeds nowhere (rk2 discards it; CLI ignores) - documented.

CLI wiring: replace #25 unconditional fallback in run_case_axi: served class = mpi_launched +
wall_representation=cut + combustion_state.is_some() -> windowed lane, marker "[mpi engine cut]"
in summary; every OTHER axi class keeps the loud #25 fallback notice verbatim. Output/progress/
vtk/runlog/restart/wall-duty/feed-csv gated to rank 0; all ranks march; mpi_shutdown on all ranks.

Gates: INVERT mpi_cli_engine_cut.rs: served class np=2..4 -> NO fallback notice + marker present
+ restart bytes == serial bitwise (+ final VTK bytes). Unserved variant (staircase wall) keeps
fallback-notice + rank-invariance assertions (regression cover for #25 behavior).
New: engine_pool_reach measurement test (committed contour + shifted placements, verbatim ring
replica) -> numbers into diagnosis doc follow-up section (lane correctness does NOT depend on
any reach bound; measurements back the verdict per job order A).

Visibility tweaks: cutcell_combustion.rs closures()/Closure/transport_species_apertatures ->
pub(crate). Mirror the divergence+wall-face block into new module with loud provenance comments;
parity gate is ground truth (kernel frozen by contract tests).

## Status
- [x] rebase onto origin/main (3e83be3)
- [ ] pool-reach measurement test + numbers
- [ ] cutcell_combustion_mpi.rs (window helpers, halves, merged step)
- [ ] visibility tweaks
- [ ] CLI wiring + marker + output gating
- [ ] gate inversion + unserved-class regression
- [ ] diagnosis doc follow-up section
- [ ] acceptance: workspace tests (LD_LIBRARY_PATH=/usr/lib64/openmpi/lib), case_gates.sh, clippy+fmt -D warnings
- [ ] push (cleared-helper askpass, mint token), verify committer email trawler-ksl[bot], PR (house skeleton), release lock