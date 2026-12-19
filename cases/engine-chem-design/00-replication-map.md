# Where replication happens — engine-cut axiym lane

All refs at base d22b693b50d9. Paths relative to repo root.

## Call chain (MPI path)

```
nufor-cli/src/main.rs:1735   engine_cut_step_merged_rk2(...)        [serial twin:
                             cutcell_combustion.rs advance2d_combustion_axi_cut_rk2,
                             chem call at cutcell_combustion.rs:994]
└─ cutcell_combustion_mpi.rs:557  engine_cut_step_merged_rk2        rk2 wrapper
   ├─ :575,:590  engine_kernel_merged x2 on clones                  EACH CALL:
   │   ├─ :355   closures(state, species, n_full)                   REPLICATED full field
   │   ├─ :357-363  smax scan over full field                       REPLICATED
   │   ├─ :375-442  HALF A: fluxes+increments on owned+5-col window SPLIT (halo 5, :123)
   │   ├─ :466-467  MERGE 1: gather_fields_mpi + mpi_bcast_field    bytes only
   │   ├─ :479   srd_redistribute on merged FULL state              REPLICATED (necessity)
   │   ├─ :480   positivity_guard full                              REPLICATED
   │   ├─ :485-499 viscous wall (when mu>0) full                    REPLICATED
   │   ├─ :501-513 HALF B: species transport on window              SPLIT
   │   ├─ :529-530 MERGE 2: gather + bcast, 9 species planes        bytes only
   │   └─ :538   restore_solid_scaffold full                        REPLICATED
   ├─ :606-619  rk2 average + renorm, full field                    REPLICATED
   ├─ :622-636  dt probe (smax full scan, closure9::sound_speed_at) REPLICATED
   └─ :639      chemistry_substep9(state, species, g, dt, nthreads) REPLICATED  <-- target
```

Serial twin calls the SAME `chemistry_substep9`
(`combustion_march.rs:601`) — serial and MPI share the chemistry code
verbatim; the only difference today is coverage: every rank marches every
cell.

## What each rank holds

Module doc, `cutcell_combustion_mpi.rs:6-7`: "every rank holds the full
conserved state and the full species planes." Decomposition comes from
`MpiSession::case_init` (`ffi_mpi.rs:430`, Fortran x-slab); a rank's WINDOW
is owned slab + `HALO_ENGINE=5` columns (`:123`), but its STATE is the whole
domain. `:98-101`: "the chemistry substep, the dt probe and the stop
decision all read the replicated full state, so they agree across ranks bit
for bit and every rank marches the same number of steps."

## The chemistry driver, per-cell structure

`combustion_march.rs:601 chemistry_substep9`: converts to primitives,
carves cells into thread slabs (`par_slabs::slab_bounds`, `:629`), and per
cell calls `chem_kernel::advance_cell(lane, e_int[k], rho[k], &mut parcel,
dt)` (`:655`). The load-bearing comment, `:613-616`:

> the cells are independent: each one reads its own composition,
> density and energy and writes back only its own column. the work
> therefore splits into disjoint slabs of cells, and the slab
> split changes no number.

`chem_kernel.rs:93-95` repeats it for the field pass: "a slab-split run
lands on the same bits as a serial one." The Li2004 arm
(`chem_kernel.rs:169 li_arm`) is explicit adaptive substepping: per cell,
while-loop of `comb::omega` (`combustion.rs:345`, NU_TABLE reaction sum) +
`closure9::temperature_at` Newton inversion (`combustion_closure.rs:55`),
rate-scaled positivity, 512-step cap. Zero stencil: a cell's result depends
only on (rho, e_int, y, dt) of that cell. The only cross-cell aggregate in
the whole substep is `worst` = max over cells of the oversub violation — an
exact, order-independent f64 max.

## Repo receipts that split-invariance is true HERE, not assumed

- Claim register, "Threaded slab-parallel chemistry" section
  (`docs/research/claim-register.md:152-163`): selected source 257x53,
  13,621 of 13,621 entries bitwise vs serial (`par_slabs_gate.rs`,
  `crates/nufor-core/examples/`); closing line: "Valid because per-cell
  chemistry depends only on its own state."
- The engine lane's own byte-parity gate
  (`crates/nufor-cli/tests/mpi_cli_engine_cut.rs`,
  `engine_cut_merges_notice_free_and_reproduces_the_serial_bytes`) compares
  restart bytes serial vs np=2..4 — it is an automatic canary for ANY
  future cross-cell coupling sneaking into chemistry.

## What is Necessity vs Convenience (the structural asymmetry)

| replicated stage | why replicated | decomposable? |
|---|---|---|
| HALF A/B (fluxes, increments, species transport) | — | already SPLIT via 5-col halo (bounded stencil, #24/#31) |
| MERGE 1/2 | — | bytes-only collectives, already shipped |
| srd_redistribute tail (`:479`) | pooling walk reach is placement-dependent, 1-9 cells, worst overshoot 8.9x (`crates/nufor-core/tests/engine_pool_reach.rs`; diagnosis doc Correction 1) | NO fixed halo contains it; rides merged full state by necessity |
| positivity_guard, viscous wall, scaffold (`:480,:485,:538`) | cell-local GIVEN merged state; cheap vs chem | technically yes but tiny share; not worth comm |
| entry closures + smax + dt probe (`:355,:357,:622`) | global reductions (smax, beta_min) must agree for identical dt/stop | reductions are exact; splittable later, small share |
| **chemistry_substep9 (`:639`)** | **pure convenience of the replication scheme — no coupling exists** | **YES: the 78-85% term is cell-independent by construction and by gate** |

That asymmetry is the study's spine: the expensive stage is the ONLY large
one that decomposes cleanly; the stages that resist decomposition (tail)
are cheap. #33's A/B put chemistry at ~78% (serial) / ~85% (np=2) of step
time; the residual 15-22% is everything else above combined.

## In-repo precedent: the planar Fortran lane already splits chemistry

`fortran/api/nuforcombmpi.f90` (the nine-species PLANAR MPI lane, distinct
from this axiym cut lane): x-slab decomposition, global dt reduce
(`:226 call global_max(smax, smax_g, dec)`), then per-rank chemistry on
OWNED cells only (`:234 call chem_substep_grid_li(nn, rh, eh, dt2, ycw,
worst_ov)` where nn = nl*nj, the local slab). Rank-local chemistry over an
x-slab lane is an established pattern in this codebase. Caveat: that lane
carries a known-divergent tolerance-based characterization gate
(`docs/numerics/parallel/mpi.md:170-174`, reconstruction-across-
discontinuity issue, unrelated to chemistry placement) — it proves the
mechanism, not the byte-parity bar. The axiym cut lane must meet the
HIGHER bar; candidate A below is built to do exactly that.