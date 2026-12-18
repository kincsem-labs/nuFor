---
title: MPI
---

The 2D march runs MPI-parallel. `mpirun -np N nufor run case.toml` splits the grid into column slabs, one per rank. The Fortran core owns the decomposition, the halo exchange, and the march. Rust stays the front door; no rank calls MPI from Rust. Rank 0 loads the case, drives the run, and writes the output.

## How the parallel step works

```mermaid
flowchart LR
    R0["rank 0<br/>slab 0 + ghosts"] <-->|"halo exchange"| R1["rank 1<br/>slab 1 + ghosts"]
    R1 <-->|"halo exchange"| R2["rank 2<br/>slab 2 + ghosts"]
    R2 <--> R0
    R0 & R1 & R2 -->|"allreduce: global CFL"| DT["one dt for all"]
```

The grid is carved into column slabs along x, two ghost columns each side. Each rank runs the full RK2 step on its slab (MUSCL strip reconstruction, HLLC face fluxes, closure, domain-edge boundary conditions). Rank boundaries become halo faces fed by non-blocking send/receive. The time step is a global CFL reduce, so every rank advances the same dt (`nfor_mpi_step`, `fortran/api/nuforbridge.f90:198`).

Bodies ride along in single-step chunks: one step, rank-0 gather, solid-cell projection, broadcast back, re-carved identical slabs. Wall-face fluxes are zeroed inside the Fortran step on the same cells the serial closure kills.

## Lane map

| lane | closure / physics | fortran bridge | rust driver |
|---|---|---|---|
| eqair euler | tgas1/cea fit | `nfor_mpi_step` | chunked body projection |
| eqair viscous | `physics.mu`, no turbulence | `nfor_mpi_step_visc` (nuforbridge.f90:387) | full two-stage Heun per call |
| eqair SA RANS | `mu` + `[physics.turbulence]` | `nfor_mpi_step_sa` (nuforbridge.f90:516) | euler, eddy, visc, transport |
| perfect-gas planar | perfect gas | `nfor_mpi_step_pg` (nuforpg2dmpi.f90:22) | `march_perfect2d_mpi` (ffi_mpi.rs:1720) |
| perfect-gas viscous | perfect gas + `mu` | `nfor_mpi_step_pg_visc` (nuforpg2dmpi.f90:84) | `march_perfect_viscous2d_mpi` (ffi_mpi.rs:1871) |
| perfect-gas SA | perfect gas + turbulence | `nfor_mpi_step_pg_sa` (nuforpg2dmpi.f90:257) | `march_perfect_rans2d_mpi` (ffi_mpi.rs:2031) |
| perfect-gas 2T | vibrational-energy plane | nuforpg2tmpi.f90 kernels | `march_pg2t2d_mpi` (ffi_mpi.rs:1487) |
| eqair 2T | eqair + vibrational plane | nufor2t.f90 | `march_2t2d_mpi` (ffi_mpi.rs:1283) |
| Park-5 species | five mass fractions | nuforpark5mpi.f90 | `march_park5_2d_mpi_geom` (ffi_mpi.rs:2338) |
| nine-species combustion | Li2004 chemistry | nuforcombmpi.f90 | `march_comb_2d_mpi` (ffi_mpi.rs:2565) |

The closures force separate kernels. Equilibrium-air reconstructs internal energy and takes pressure from the fitted closure temperature. Perfect gas reconstructs pressure directly, floors it at 1e-12, and leaves the sound speed unfloored:

$$a = \sqrt{\gamma p / \rho}$$

Bridging the two through one kernel would hide a numerical difference behind a shared interface.

## Defect ledger

Every row was a parity bug a gate caught, not a physics choice. Narratives live in git history; the fixes live in the cited files. Pre-fix magnitudes are dropped here; the current measured values are in the parity matrix below.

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
| SA diffusivity cap computed per slab | local cap could be looser than global | Fortran owns the global reduce; floor at `nu_tilde_inf` | pg-SA gates pass |
| serial CLI SA lane ignored the body | flow crossed the body; band projected once | solid fill, signed distance, per-step re-projection | main.rs; CLI e2e closes |
| eqair reservoir ghost read internal energy as pressure | 5e4 J/kg read as Pa; inflow collapsed | ghost keeps edge rho/e, isentropic expansion to edge p | reservoir_eqair_at (axi.rs:200), eqair_res_ghost (nuforfluxes.f90:54) |
| y-sweep reservoir swapped normal and tangential slots | south/north boundaries pushed sideways | match the column-sweep order | eqair_reservoir.rs |
| pressure inversion bracket straddled fit blocks | bisection landed on the piecewise step | bracket inside a single fit block | shipped states round-trip at 0 ulp |
| 2T lanes mapped ReservoirInflow to code 0 | inflow silently vanished; march still looked fine | map code 5; kernels already carried the ghosts | 2T/pg2t reservoir rows in matrix |
| launcher probe required world size > 1 | np=1 fell to serial Rust; comparisons mixed implementations | probe launcher env vars | ffi_mpi.rs:2742 |
| Fortran fused multiply-add, Rust did not | last-bit mismatches across 4096-cell plane | `-ffp-contract=off` pinned in both configs | fortran/CMakeLists.txt:34 |
| 2T reservoir y-momentum judged relative on a near-empty plane | metric measured emptiness, not agreement | absolute bound on my, relative elsewhere | my_abs_diff in gates.json |

## The parity matrix

The committed artefact is `cases/mpi-parity/gates.json`: 245 checks over the lane set at np=1..5, all passing. Re-judge it without spending MPI time:

```bash
python3 cases/mpi-parity/verify_committed_gate.py        # re-judge committed
python3 cases/mpi-parity/verify_committed_gate.py --rerun  # regenerate from binaries
```

Worst per-field relative difference per lane (identical at every listed rank count unless noted):

| lane | worst diff | np | gate test |
|---|---|---|---|
| eqair euler, sod 2D | 0 (exact) | 1-5 | `mpi_np1_matches_rust_sod2d` |
| eqair euler, uniform | 0 (exact) | 1-5 | `mpi_np1_matches_rust_uniform_eqair` |
| eqair laminar viscous | 5.24e-15 | 1-5 | `mpi_np1_visc_matches_rust` |
| eqair SA RANS, perturbed | 8.52e-14 | 1-5 | `mpi_np1_sa_matches_rust` |
| eqair SA body transport | report-only, see open items | 1-5 | `mpi_np1_sa_body_matches_rust` |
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

Gates outside the artefact: `mpi_mpipark5_axi_matches_serial`, `mpi_mpipark5_visc_matches_serial`, `mpi_mpipark5_body_matches_serial` (bit-exact np=1..4, ci.yml), the CLI ladder in `crates/nufor-cli/tests/mpi_cli_parity.rs`, and the seam-body gate in `crates/nufor-cli/tests/mpi_cli_body_seam.rs` (48x32 case, body straddling the np=2 seam at global column 24, byte-identical restarts at np=1..4; reverting the gradient override fails it).

The contracts differ by comparison side:

- Inside the Fortran core: byte-identical, because the same kernel ran on both sides.
- Against serial Rust: tolerance-based, per-field-relative. Each field is scaled by its own fluid-cell maximum, so a field spanning orders of magnitude (rho ~0.01 vs energy ~2.5e5) does not drown the others.
- Liveness: fourteen lane families assert the marched quantity actually moved (edge density, `nu_tilde`, composition, plane liveness; thresholds in mpi_parity.rs), so a dead boundary or inert field cannot pass. The CLI reservoir gate sets stagnation 202650 Pa against a 101325 Pa seed so the boundary is not a no-op (mpi_cli_parity.rs).
- np=1 is the anchor: same MPI code path, one rank, must reproduce the serial result exactly.
- `NF_GATE_NOPERT=1` runs the SA gate against the unperturbed uniform seed, the regime the CLI e2e rides on.
- The bitwise bar on the 2T plane exists because both sides run the same scalar expressions; anything less would hide a donor-stencil rearrangement. Its seed bumps straddle every rank seam at np=1..5.
- `tools/regression.sh` mirrors the lane set under mpirun at np=1/2/4. A bare invocation once put the whole suite on one rank, where no seam, halo, or gather is exercised. The capsule fixture stays single-rank: shape test, not decomposition.

## Measured scaling

Station-shaped eqair case, 320x176, 473 steps at every rank count, on an eight-thread Intel i7-7700T (four physical cores). `tools/bench_mpi.py` writes the json both tables and charts are built from, so neither drifts from a measurement:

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

Four ranks buy about half the ideal speedup; eight lose ground again. At 320 columns an eighth rank gets a forty-column slab whose halo exchange costs more than the marching it accelerates. The same memory-bandwidth bound shows up in the [[numerics/parallel/threading|shared-memory threading]] measurements, and the cure is the same: wider slabs or a bigger grid before more ranks pay off. The serial Rust march took 32.4 s on the same case, so np=1 under mpirun is already slightly faster. Timing is the march's own reported wall time, so viewer boot and vtk/html writing do not dilute it.

## Using it

```bash
mpirun -np 4 nufor run case.toml
```

- Routes through the MPI core under `mpirun` or `NFOR_MPI=1`: eqair 2D Euler (body-free and masked-body), laminar viscous, SA RANS body-free, both two-temperature marches. np=1 runs the same path.
- Masked-body Euler chunks single steps so rank 0 re-projects the wall band between steps.
- Viscous masked-body Park-5 marches too: the shared kernel takes the solid mask and wall temperature as trailing arguments, treats solid-touching faces as walls, freezes solid cells through every stage, and reads one-deep seam ghost columns seeded by the slab's global coordinate offset. A two-pass relay ships wall-face fluxes whose fluid pair lives on the neighbour slab.
- Refused with `err = 3`, serial lane kept: annular-plus-viscous, annular-plus-body. SA-RANS viscous masked-body stays serial.

## Distributed restart

An MPI run stops at a chunk boundary, writes a restart, and resumes under the same rank count. Both halves of the state must reach every rank: conserved planes and `nu_tilde` are broadcast after each chunk. Without the broadcast, non-root ranks re-carve slabs from the seed value, the output still looks plausible, and the seam record describes a march that never ran. The restart gates hold every plane to exact equality (matrix rows above).

A Park-5 composition is five mass fractions, which does not fit the single-extra-plane path. The restart format grew a species layout, recognised by its own magic: four conserved planes, then one plane per species. Plain and single-extra-plane files stay readable. `crates/nufor-cli/tests/park5_restart_gate.rs` checks the saved composition carries dissociated nitrogen rather than the pure-N2 seed, resumes, and checks the chemistry carries forward.

## Species and combustion lanes

Park-5 marches the species planes on the same x-slab decomposition (`fortran/api/nuforpark5mpi.f90`): contiguous column strips, two-deep halos, species advection reconstructed from the local state. Two ghost layers are required because the centred slope at a seam cell reads the neighbour's second ghost column.

The annular option opts in through geometry, `march_park5_2d_mpi_geom(..., geom = 1)` in `crates/nufor-core/src/ffi_mpi.rs:2338`. The radial divergence is weighted by face radii and the radial momentum carries the pressure source:

$$\frac{r_{+} f_{j+1} - r_{-} f_j}{r_{cell}\,\Delta r}, \qquad S_r = \frac{p}{r_{cell}}$$

There was no pre-existing serial annular oracle, so `fortran/api/nuforcartpark5.f90` grew matching opt-in branches and the gate compares two independently written annular implementations. It asserts the `p/r` source is measurably alive, so the annular path cannot pass silently as planar. Degenerate geometries refuse with `err = 2` in the MPI path.

The laminar viscous option (`visc = 1`) shares `park5_viscous_update` (`fortran/api/nuforprops.f90:415`) with the serial oracle: per-cell Wilke viscosity, conductivity, and diffusivity, pressure floored at 1 Pa, face-local diffusion-gated timestep. Because the stencil reaches one column past each slab, the lane refreshes its halo from the post-transport state and sends the neighbour's edge cell width alongside, so a seam face sees the same global column the serial lane reads.

The nine-species combustion lane (`fortran/api/nuforcombmpi.f90`) marches four conserved planes plus nine Li2004 species: Heun RK2, MUSCL-HLLC on both axes, annular radial terms, donor-cell species transport, operator-split chemistry. It is a known-divergent characterization gate, reported non-blocking in ci.yml, which points here for the pinned residual:

- Worst `mx` relative difference sits near 4 at the shock-crossing column, where the oracle's `mx` is exactly zero and the relative metric divides by a degenerate denominator.
- Pin-down probes (`NF_MPI_STEPS`, `COMB_FLAT`/`COMB_CALM`/`COMB_NOREACT` in `crates/nufor-core/tests/mpi_parity.rs`) localize it to one column: `mx` worst at i=15, j=0, ref 0.0, mpi 4.046902. Calm/no-react shrinks it to i=2, ref 4.5e-1, mpi 1.776573, without removing it.
- Unchanged by grid scaling, viscosity switches, scheme variants, both Heun stages, and np=1/2/4. Bit-identical pressures, sound speeds, and temperatures on frozen inputs rule out the thermo/chemical closures.
- Reading: reconstruction across the discontinuity itself. Reported, not fitted away. The strict assertion stays in the test.

## Open items

- Perfect-gas body-viscous stencil: the residual sits on one fluid-fluid face beside the body, rank-invariant, so it is a cross-language difference in the body-adjacent stencil, not a seam effect. Suspected causes are the solid-fill and momentum-restore conventions, which differ between the two implementations; no perturbation experiment has isolated it. The 1e-7 body tolerance stands until that face is matched term for term.
- SA body transport (`mpi_np1_sa_body_matches_rust`) stays report-only. The Fortran euler stage reads a body/solid mask that the Rust `advance_turb` takes none of, so band cells legitimately diverge. Measured bands are in gates.json (worst off-body rel 35.4, far-field 0.0776); no bound is asserted until the transport gap is understood. Same discipline for any future body+turbulence lane: report before you bound.