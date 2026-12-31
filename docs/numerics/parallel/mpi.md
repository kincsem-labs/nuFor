---
title: MPI
---

`mpirun -np N nufor run case.toml` → column slabs, one/rank. Fortran core owns decomposition + halo + march; Rust = front door (no rank calls MPI from Rust). Rank 0: load/drive/write.

## How the parallel step works

```mermaid
flowchart LR
    R0["rank 0<br/>slab 0 + ghosts"] <-->|"halo exchange"| R1["rank 1<br/>slab 1 + ghosts"]
    R1 <-->|"halo exchange"| R2["rank 2<br/>slab 2 + ghosts"]
    R2 <--> R0
    R0 & R1 & R2 -->|"allreduce: global CFL"| DT["one dt for all"]
```

Column slabs along x, 2 ghost cols/side. Full RK2 per rank (MUSCL, HLLC, closure, edge BCs). Boundaries = halo faces via non-blocking send/recv. Global CFL reduce → same dt all ranks (`nfor_mpi_step`, `nuforbridge.f90:198`). Bodies: single-step chunks (step→gather→project→broadcast→re-carve); wall fluxes zeroed on body cells inside Fortran.

## Lane map

| lane | closure / physics | fortran bridge | rust driver |
|---|---|---|---|
| eqair euler | tgas1/cea fit | `nfor_mpi_step` | chunked body projection |
| eqair viscous | `physics.mu`, no turbulence | `nfor_mpi_step_visc` (nuforbridge.f90:387) | full two-stage Heun per call |
| eqair SA RANS | `mu` + `[physics.turbulence]` | `nfor_mpi_step_sa` (nuforbridge.f90:516) | euler, eddy, visc, transport |
| perfect-gas planar | perfect gas | `nfor_mpi_step_pg` (nuforpg2dmpi.f90:22) | `march_perfect2d_mpi` (ffi_mpi.rs:1720) |
| perfect-gas viscous | perfect gas + `mu` | `nfor_mpi_step_pg_visc` (nuforpg2dmpi.f90:84) | `march_perfect_viscous2d_mpi` (ffi_mpi.rs:1871) |
| perfect-gas SA | perfect gas + turbulence | `nfor_mpi_step_pg_sa` (nuforpg2dmpi.f90:257) | `march_perfect_rans2d_mpi` (ffi_mpi.rs:2031) |
| perfect-gas 2T | vibrational-energy plane, inviscid only (`mu > 0` refused under mpirun; the generic lane has no Landau-Teller substep) | nuforpg2tmpi.f90 kernels | `march_pg2t2d_mpi` (ffi_mpi.rs:1487) |
| eqair 2T | eqair + vibrational plane | nufor2t.f90 | `march_2t2d_mpi` (ffi_mpi.rs:1283) |
| Park-5 species | five mass fractions | nuforpark5mpi.f90 | `march_park5_2d_mpi_geom` (ffi_mpi.rs:2338) |
| nine-species combustion | Li2004 chemistry | nuforcombmpi.f90 | `march_comb_2d_mpi` (ffi_mpi.rs:2565) |
| curvilinear o-grid | eqair / perfect-gas (pure-rust closure) | gather/bcast collectors only (nuforcollect.f90) | `curv_step_merged` (curvilinear_mpi.rs) |

Separate kernels forced by closure: eqair reconstructs e→p(fitted T); PG reconstructs p directly (floor 1e-12, a unfloored: $a=\sqrt{\gamma p/\rho}$). Bridging through one kernel hides numerical diffs.

## Defect ledger

All rows = parity bugs caught by gates (not physics choices). Fixes in cited files.

| defect | symptom | fix | proof |
|---|---|---|---|
| solid fill carried the inert reference | eqair read a cold dense slug; stage 2 amplified it | fill solid cells with the freestream | solid residual 0, gates.json |
| edge ghosts stale between Heun stages | stage-2 reconstruction read entry-state primitives | reseed edge ghosts after each euler stage | viscous lane at roundoff |
| seam gradient override ran owned columns only | seam face averaged overridden and centred gradients | widen to padded columns, reach-based guards | byte-identical restarts, mpi_cli_body_seam.rs |
| wall stencils tested slab position, not reach | west seam sampled the wrong side | guards test `i±2` reach into neighbour ghosts | same gate |
| solid mask absent from the halo | seam face leaked flux where the body seals | mask travels with the exchanged state | same gate |
| eqair SA step restored solids nowhere | body cell drifted while the oracle held it frozen | add the four restores the pg lane had | frozen residual exactly 0 |
| viscous reservoir ghosts stale after stage 1 | corner cell carried y-momentum error | reseed stage-2 ghosts | 4.77e-15 in matrix |
| pg-SA restore ran before the viscous add | solid momentum picked up wall shear, stayed nonzero | restore solids after each viscous add | axi.rs |
| pg-SA restore ran after the halo exchange | seam ranks saw two different solid states | restore before the exchange | nuforpg2dmpi.f90 |
| pg viscous lane missing the post-add solids restore | solid wall-shear momentum leaked through the stage-2 euler entry into body-adjacent fluid; composite metric under-reported it | restore solids after each viscous add in advance2d_model_visc_rk2, matching restore_pg_solids and the SA lane | corner momentum 1.45e-7 → 1.29e-15; gate 1e-7 → 1e-12 |
| SA diffusivity cap computed per slab | local cap could be looser than global | Fortran owns the global reduce; floor at `nu_tilde_inf` | pg-SA gates pass |
| serial CLI SA lane ignored the body | flow crossed the body; band projected once | solid fill, signed distance, per-step re-projection | main.rs; CLI e2e closes |
| eqair reservoir ghost read internal energy as pressure | 5e4 J/kg read as Pa; inflow collapsed | ghost keeps edge rho/e, isentropic expansion to edge p | reservoir_eqair_at (axi.rs:200), eqair_res_ghost (nuforfluxes.f90:54) |
| y-sweep reservoir swapped normal and tangential slots | south/north boundaries pushed sideways | match the column-sweep order | eqair_reservoir.rs |
| pressure inversion bracket straddled fit blocks | bisection landed on the piecewise step | bracket inside a single fit block | shipped states round-trip at 0 ulp |
| 2T lanes mapped ReservoirInflow to code 0 | inflow silently vanished; march still looked fine | map code 5; kernels already carried the ghosts | 2T/pg2t reservoir rows in matrix |
| launcher probe required world size > 1 | np=1 fell to serial Rust; comparisons mixed implementations | probe launcher env vars | ffi_mpi.rs:2742 |
| sa body gate ran the oracle body-unaware | flow crossed the unsealed body; off-body drift 3.54e+01, far-field 7.76e-02 | pass the wall distance fn to advance2d_sa_model_rk2; the oracle's euler wall pass + per-substage solid restore match the fortran lane's mirror-wall hllc + restore_eqair_solids | band collapse 3.54e+01 → 4.13e-15, gate bounded at 1e-12 |
| Fortran fused multiply-add, Rust did not | last-bit mismatches across 4096-cell plane | `-ffp-contract=off` pinned in both configs | fortran/CMakeLists.txt:34 |
| 2T reservoir y-momentum judged relative on a near-empty plane | metric measured emptiness, not agreement | absolute bound on my, relative elsewhere | my_abs_diff in gates.json |
| o-grid mpirun fanned the full serial march to every rank | every rank raced rank 0 onto the same vtk and report paths | x-slab decomposition: replicated state, owned-column window through the shared kernel, byte-moving gather/bcast merge (curvilinear_mpi.rs) | np=1..4 field byte-identical to serial; committed curv-axi-twin record reproduced at np=2 |

## The parity matrix

![parity grid](../../img/mpi-parity-grid.png)

<!-- receipt: cases/mpi-parity/gates.json -->

Artefact `cases/mpi-parity/gates.json`: 245 checks, np=1..5, all pass. Re-judge:

```bash
python3 cases/mpi-parity/verify_committed_gate.py        # re-judge committed
python3 cases/mpi-parity/verify_committed_gate.py --rerun  # regenerate from binaries
```

Worst per-field rel diff/lane (same every np unless noted):

| lane | worst diff | np | gate test |
|---|---|---|---|
| eqair euler, sod 2D | 0 (exact) | 1-5 | `mpi_np1_matches_rust_sod2d` |
| eqair euler, uniform | 0 (exact) | 1-5 | `mpi_np1_matches_rust_uniform_eqair` |
| eqair laminar viscous | 5.24e-15 | 1-5 | `mpi_np1_visc_matches_rust` |
| eqair SA RANS, perturbed | 8.52e-14 | 1-5 | `mpi_np1_sa_matches_rust` |
| eqair SA body transport | 4.13e-15 | 1-5 | `mpi_np1_sa_body_matches_rust` |
| capsule body, SA-regime field | 8.55e-15 | 1-5 | `mpi_np1_matches_rust_capsule` |
| eqair reservoir inflow | 3.21e-16 | 1-5 | `mpi_eqair_reservoir_matches_rust` |
| eqair SA reservoir | 1.91e-14 | 1-5 | `mpi_eqair_sa_reservoir_matches_rust` |
| eqair SA body | 3.95e-14 | 1-5 | `mpi_eqair_sa_body_matches_rust` |
| eqair viscous reservoir | 4.77e-15 | 1-5 | `mpi_eqair_viscous_reservoir_matches_rust` |
| eqair viscous body (one-step, abs) | 3.43e-11 | 1-5 | `mpi_mpieqair_visc_body_matches_serial` |
| perfect-gas planar, sod 2D | 3.33e-16 | 1-5 | `mpi_perfect_matches_rust_sod2d` |
| perfect-gas reservoir | 3.58e-16 | 1-5 | `mpi_perfect_reservoir_matches_rust` |
| perfect-gas body mask | 5.55e-16 | 1-5 | `mpi_perfect_body_matches_rust` |
| perfect-gas viscous reservoir | 6.90e-16 | 1-5 | `mpi_perfect_viscous_reservoir_matches_rust` |
| perfect-gas viscous body | 1.23e-8 | 1-5 | `mpi_perfect_viscous_body_matches_rust` |
| perfect-gas coupled SA | 1.38e-14 | 1-5 | `mpi_perfect_sa_matches_rust` |
| perfect-gas SA reservoir | 1.56e-14 | 1-5 | `mpi_perfect_sa_reservoir_matches_rust` |
| perfect-gas SA body | 6.57e-15 | 1-5 | `mpi_perfect_sa_body_matches_rust` |
| perfect-gas 2T reservoir | 3.58e-16 | 1-5 | `mpi_pg2t_reservoir_matches_rust` |
| eqair two-temperature plane | bitwise equal | 1-5 | `mpi_np1_2t_matches_rust` |
| eqair 2T reservoir | 4.44e-16 | 1-5 | `mpi_2t_reservoir_matches_rust` |
| Park-5 species march, planar | 0 (exact) | 1-5 | `mpi_mpipark5_march_matches_serial` |
| Park-5 carrier seam + gather | seam zero | 1-5 | `mpi_mpipark5_carrier_seam_and_gather` |
| field gather reassembly | 0 of 1221 differ | 1-5 | `mpi_gather_nf_fields_reassembles_exactly` |
| split restart, conserved + SA | max abs diff 0 | 1-5 | `mpi_split_restart_reproduces_continuous` |
| split restart, 2T plane | max abs diff 0 | 1-5 | `mpi_split_restart_2t_reproduces_continuous` |

Outside artefact: park5 axi/visc/body gates (bit-exact np=1..4, ci.yml), CLI ladder (`tests/mpi_cli_parity.rs`), seam-body gate (`tests/mpi_cli_body_seam.rs`: 48×32, body @ col 24 straddles np=2 seam), o-grid lane gate (`tests/mpi_cli_ogrid_guard.rs`: 32×16 np=1..4 byte-identical to serial + committed curv-axi-twin record at np=2).

Contracts by side:
- Fortran internal: byte-identical (same kernel both sides)
- vs serial Rust: tolerance-based, per-field-relative (each scaled by own fluid-max; rho~0.01 vs e~2.5e5 don't drown)
- Liveness: 14 lane families assert marched qty moved (thresholds in mpi_parity.rs); CLI reservoir gate: 202650 Pa stag vs 101325 Pa seed (boundary ≠ no-op)
- np=1 = anchor (same MPI path, 1 rank, exact serial match)
- `NF_GATE_NOPERT=1`: SA gate vs unperturbed seed (CLI e2e regime)
- 2T bitwise bar: same scalar exprs both sides; less would hide stencil rearrange; seeds straddle seams np=1..5
- `tools/regression.sh` mirrors lanes at np=1/2/4; capsule fixture single-rank (shape test)

## Measured scaling

Station eqair 320×176, 473 steps, 8T i7-7700T (4 phys cores). `tools/bench_mpi.py` → json (tables+charts share source):

```bash
python3 tools/bench_mpi.py --lanes euler,viscous,sa --repeats 3 --ranks 1 2 4 8 --json mpi-scale.json
/usr/bin/python3 tools/plot_mpi_scaling.py mpi-scale.json --lane euler --out docs/numerics/parallel
```

| lane | np | wall s | speedup |
|---|---:|---:|---:|
| euler | 1 | 28.5 | 1.00 |
| euler | 2 | 16.9 | 1.69 |
| euler | 4 | 15.1 | 1.89 |
| euler | 8 | 23.7 | 1.20 |
| viscous | 1 | 40.4 | 1.00 |
| viscous | 2 | 24.0 | 1.68 |
| viscous | 4 | 20.0 | 2.02 |
| viscous | 8 | 29.8 | 1.35 |
| SA | 1 | 140.0 | 1.00 |
| SA | 2 | 80.3 | 1.74 |
| SA | 4 | 69.4 | 2.02 |
| SA | 8 | 89.8 | 1.56 |

![MPI strong scaling on the station case](mpi-scaling.png)

![viscous lane timing on the station-shaped eqair case](mpi-viscous-timing.png)

4 ranks ≈ ½ ideal; 8 lose (40-col slab: halo > march cost). Same BW bound as [[numerics/parallel/threading|threading]]; cure = wider slabs/bigger grid. Serial Rust 32.4 s (np=1 mpirun already faster). Timing = march wall only (viewer/vtk excluded).

## Using it

```bash
mpirun -np 4 nufor run case.toml
```

- MPI routes (`NFOR_MPI=1`): eqair Euler (free+masked), laminar visc, SA free, both 2T. np=1 same path.
- Masked Euler: single-step chunks (rank 0 re-projects wall band).
- Visc masked Park-5: shared kernel (mask+T_wall trailing args; solid faces=walls; frozen cells; 1-deep seam ghosts via global offset; 2-pass relay for cross-slab wall fluxes).
- Refused `err=3` (serial kept): annuli+viscous, annuli+body. SA visc masked = serial.

## Distributed restart

Run stops at chunk boundary → restart → resume same rank count. Conserved planes + `nu_tilde` broadcast after each chunk (else non-root re-carves from seed; output looks plausible but seam record = phantom march). Gates: exact equality all planes. Park-5 (5 mass fractions) → species restart layout (own magic number: 4 planes + 1/species); plain/single-extra files stay readable. Gate: `park5_restart_gate.rs` (dissoc N carried, chem resumes).

## Species and combustion lanes

Park-5: x-slab decomp (`nuforpark5mpi.f90`), 2-deep halos (centred slope at seam reads 2nd ghost col), species advected from local state.

Annular: `march_park5_2d_mpi_geom(geom=1)` (`ffi_mpi.rs:2338`); radial div weighted by face radii, S_r = p/r_cell. No serial annular oracle existed → `nuforcartpark5.f90` grew matching branch; gate compares 2 independent impls + asserts p/r alive (can't pass as planar). Degenerate geom → err=2.

Viscous (`visc=1`): shares `park5_viscous_update` (`nuforprops.f90:415`) w/ serial (Wilke μ/k/D, p≥1 Pa, diffusion-gated dt). Stencil reaches 1 col past slab → halo refreshed post-transport + neighbour edge width sent (seam sees same global col as serial).

Axiym engine-cut lane (Rust, #31/#33): chemistry replication makes np>=2 net-negative; decomposition design study: `cases/engine-chem-design/`.

9-sp combustion (`nuforcombmpi.f90`): 4 conserved + 9 Li2004 species; Heun RK2, MUSCL-HLLC, annular radial, donor-cell transport, split chem. Annular-only: a planar case falls back to the serial rank-0 march with a notice (gate: `mpi_cli_comb_planar_guard.rs`); the cost audit that settled this shape (annular kernel 6.4-96 s/step vs serial planar 0.03-0.48 s/step, receipts in `cases/mpi-hardening/receipts/planar-combustion-bench.json`) lives in [[research/mpi-hardening|mpi hardening]]. Known-divergent characterization gate (non-blocking ci.yml). Pinned residual:
- Worst `mx` rel diff ~4 at shock-crossing col (oracle mx=0 → degenerate denominator)
- Probes (`COMB_FLAT/CALM/NOREACT`) localize: i=15,j=0, ref 0.0, mpi 4.046902; calm shrinks to i=2, doesn't remove
- Unchanged by grid/visc/scheme/stage/np; bit-identical p/a/T on frozen inputs rules out closures
- Reading: reconstruction across discontinuity. Reported, not fitted away; strict assertion stays.

## Open items

- PG body-viscous stencil: RESOLVED. Solid-restore convention gap. The Rust PG lane (`advance2d_model_visc_rk2`) never restored solids after the viscous add, so body-wall shear momentum sat in the solid cells and the stage-2 euler entry captured it, feeding body-adjacent fluid cells. Fortran `restore_pg_solids` and the SA lane already zeroed solids after each viscous add; the PG lane now does the same. Residual 1.45e-7 → 1.29e-15, gate tightened 1e-7 → 1e-12.
- SA body transport: RESOLVED. Contract mismatch, now closed. The body-awareness does not live in the sa transport at all: `sa_transport_slab` (Fortran) and `advance_turb` (Rust) both take no mask; it rides in the stages around them. The Fortran lane seals body faces with the mirror-wall hllc and restores solids per substage (`euler2d_step_rk2` + `restore_eqair_solids`); the serial Rust oracle does the same through its `wall` parameter (`advance2d_model_capped` wall pass + `restore_solids`). The report-only gate had been running the oracle with `wall=None` and hand-freezing solids to the seed, so the flow crossed an unsealed body and the solid momentum convention diverged. Handing the oracle the same distance function collapses the bands to roundoff: off-body 3.54e+01 → 4.13e-15, far-field 7.76e-02 → 2.61e-15, identical at np=1..5. Gate now bounded at 1e-12 (≥100x margin over the worst measured value), with a liveness check so the transport cannot pass vacuously.
- O-grid (`sphere-cone-o-grid`): RESOLVED. x-slab MPI lane landed (`curvilinear_mpi.rs`): every rank holds the full replicated state, `prepare_step` folds floor + primitives + closure + dt on it, `flux_update_range` advances the owned column range through the serial kernel, and the gather/bcast merge moves bytes. The kernel is first-order with a one-column stencil reach and the closure is pure Rust, so the replicated state is the halo and no Fortran tables ship. Validated against the serial march and the curv-axi-twin record: np=1..4 field byte-identical, committed `cases/curv-axi-twin/receipts/reference.vtk` reproduced at np=2. Gate `mpi_cli_ogrid_guard.rs` checks the parallel contract (all ranks march, marker once, single writer, bitwise parity, liveness) and fails on divergence: a measured 1e-9 perturbation of one owned cell fails both tests.