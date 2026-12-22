---
title: "Curvilinear axiym: serial-twin byte gate and the parity route to MPI"
---

The body-fitted axisymmetric lane (sphere-cone O-grid, `[mesh] source = "sphere-cone-o-grid"`) had no parity baseline of its own. This page records the serial twin's committed byte gate and the parity strategy a future MPI commission builds on. Citations at the foot.

## What the lane is today

| surface | state | ref |
|---|---|---|
| runner | `run_case_axi_curv`, serial only | `crates/nufor-cli/src/main.rs:2276` |
| dispatch | o-grid source routes around `run_case_axi` | `main.rs:933` |
| kernel | `advance2d_axi_curv`, first-order HLLC | `crates/nufor-core/src/curvilinear.rs:249` |
| stencil | 5-point nearest-neighbour, no reconstruction | `curvilinear.rs:249-645` |
| geometric source | closed-polygon identity, exact for any quad | `curvilinear.rs:602` |
| MPI rank guard | none in this runner | np=2 probe below |
| parity gate before this commission | none | `docs/research/engine-cut-mpi-diagnosis.md:53` |
| serial-twin byte gate | `curv_axi_twin_reproduces_the_committed_record_bytes` | `crates/nufor-cli/tests/curv_axi_twin_gate.rs` |

## The geometric source

$$src_y = p \cdot 2\pi \cdot A / V, \quad A = a_R - a_L + a_T - a_B$$

Face annular areas $a_f = r_f\, l_f\, n_{r,f}$ close the divergence on any quad.

| element | value | validation |
|---|---|---|
| source identity | closed polygon, `curvilinear.rs:602` | `ogrid_face_normals_and_identity_close` |
| y-faces-only approximation | poisons the pole cells, scaled like 1/vol | `curvilinear.rs:585-601` comments |
| freestream injection | outer bow faces, not a planar inlet | `curvilinear.rs:516-527` |

## The serial-twin byte gate

| contract item | check |
|---|---|
| schedule | march reaches the 400-step cap |
| liveness | field non-uniform; a uniform seed would pass trivially |
| record | final VTK bitwise equal to `receipts/reference.vtk` |
| record format | the runner's only field output; the diagnosis family's receipt format ("byte-identical VTK") |
| placement | `cargo test --workspace`, beside `mpi_cli_engine_cut.rs` |
| additivity | zero edits to existing gates, tests, case files |

Fixture: the capsule of `crates/nufor-core/tests/curvilinear.rs:11`, eqair at M22, 96x48 grid. Digests live in `cases/curv-axi-twin/SOURCES.md5`; generation receipts, determinism repeats and negative controls in `cases/curv-axi-twin/PROVENANCE.md`.

## Negative controls

| control | tamper | gate result |
|---|---|---|
| truncated record | last 64 bytes dropped | FAIL, first differing byte 323274 |
| perturbed seed | rho 0.004 to 0.004001 | FAIL, first differing byte 112772 |

Both tampered files restored byte-exact afterwards, verified against the manifest.

## Why window-copy does not transfer

The rectilinear MPI lanes slice column windows verbatim from a uniform grid and re-run the serial kernel on the window, so bit-identity is by construction. A mapped O-grid breaks the premise in three ways.

| rectilinear premise | mapped-grid reality |
|---|---|
| columns are verbatim slices | cells carry own areas and face normals; no verbatim column exists |
| freestream crosses planar faces | freestream enters through the outer bow |
| halo sized by stencil reach | reach is one cell (5-point stencil), smaller than the engine-cut lane's placement-dependent reach; the window must instead carry face geometry |

## Parity strategy for a future MPI lane

The shape that transfers is the engine-cut lane's: replicated state, bytes-only wire, a merge that moves bytes and never arithmetic.

| engine-cut element | curvilinear counterpart |
|---|---|
| replicated full state on every rank | same; the kernel is pure per-cell f64 |
| windowed stage through the serial kernel | window over mapped cells plus their face arrays |
| gather/bcast of increment strips | same collectives, `gather_fields_mpi` + `mpi_bcast_field` |
| replicated tail (pooling, walls) | wall and seam face treatments are per-cell, ride the replicated state |
| global scalars computed on full state | `dt`, `smax`, `hmin` are already full-state reductions |
| parity bar | bitwise equal to this record at every rank count |

MPI reductions do not guarantee a fixed operation order, so a lane that reduces on the wire inherits rank-count-dependent roundoff (citation 3). Fixing the order instead, via replication plus gather/broadcast of bytes, is the reproducible pattern the literature converges on (citations 3, 4).

## MPI status today

`mpirun -np 2` on the committed case runs the march on both ranks and races the same output file, with no fallback notice. The o-grid dispatch bypasses the `run_case_axi` rank guards at `main.rs:1635,1651`. Recorded for the future commission; not fixed here.

| np=2 probe | count |
|---|---|
| march summaries | 2 |
| `wrote:` lines | 2 |
| fallback notices | 0 |

## Citations

Every URL fetched and content-checked during this commission's research pass (2026-12-21).

1. Vinokur, M., "Conservation equations of gasdynamics in curvilinear coordinate systems", J. Computational Physics 14 (1974). Strong conservation form exists for general mappings; frames the closed-polygon source as a sound special case. https://ntrs.nasa.gov/citations/19740043137 (doi:10.1016/0021-9991(74)90008-4)
2. Thomas, P.D., Lombard, C.K., "Geometric conservation law and its application to flow computations on moving grids", AIAA Journal 17(10) (1979) 1030-1037. Metric-consistency obligation a moving-mesh or per-cell-Jacobian variant of this lane would import. https://arc.aiaa.org/doi/10.2514/3.61273
3. Balaji, P., Kimpe, D., "On the Reproducibility of MPI Reduction Operations", IEEE HPCC/EUC 2013, Argonne preprint P4093. MPI reductions are not bitwise reproducible; order must be fixed by the application. https://www.mcs.anl.gov/papers/P4093-0713_1.pdf (doi:10.1109/HPCC.and.EUC.2013.65)
4. Siklósi, B., Mudalige, G.R., Reguly, I.Z., "Enabling Bitwise Reproducibility for the Unstructured Computational Motif", Applied Sciences 14(2):639 (2024). Reproducible indirect increments and reductions for mesh motifs, including a production CFD application. https://www.mdpi.com/2076-3417/14/2/639 (doi:10.3390/app14020639)