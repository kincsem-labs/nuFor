---
title: Optimization ledger
---

A running record of solver performance work. The goal is one
reproducible measurement per change.

## Entry 1 - baseline

**date** 2025-10-21

**change** none; first measurement. Establishes the reference point every later
entry is compared against.

**platform** Intel Core i7-7700T @ 2.90 GHz (single core; the 1D solver does not
thread yet), release build, GNU Fortran 14.3.1.

**method** `tools/bench.py` runs the release `nufor benchmark N 3000` (3000
time-integration steps of the HLL solver with the ideal-gas EOS, residual and
log computed each step) and takes the best of 3 runs per mesh. Throughput is
reported per cell-step so meshes are comparable.

**measured**

| cells | us/step/cell | cell-steps/s |
|------:|-------------:|-------------:|
|   200 |        0.140 |    7,142,857 |
|   500 |        0.059 |   16,853,933 |
|  1000 |        0.045 |   22,388,060 |
|  2000 |        0.093 |   10,791,367 |
|  4000 |        0.082 |   12,244,898 |
| 10000 |        0.090 |   11,106,997 |

**verdict** PASS. The HLL kernel is memory-throughput-bound at the largest
meshes (the drop from ~22 M cell-steps/s at 1000 cells to ~11–12 M at 4k–10k is
the working set leaving cache) and call-overhead-bound at the smallest (200
cells pays the per-step FFI/residual/log cost). Peak is around 1000–2000 cells.
No action yet.

## Entry 2 - 2D SoA layout + shared-memory threading

**date** 2026-05-07

**change** the 2D solver's conserved state was already stored structure-of-arrays
(each of rho / mx / my / e is its own contiguous f64 vector, so a step streams
four linear arrays rather than an array of structs), and it is threaded with
scoped Rust threads over the independent x-face rows, y-face columns, and cell
updates.

**platform** Intel Core i7-7700T @ 2.90 GHz (4 cores / 8 hyper-threads),
release build.

**method** `advance2d_par` on a 384 by 384 mesh, 40 steps, timed at thread
counts 1..8. One thread is the serial floor; the others show how far a
memory-bound 2D step scales.

**measured**

| threads | time (s) | speedup |
|--------:|---------:|--------:|
|      1 |    1.80  |   1.00  |
|      2 |    1.26  |   1.43  |
|      4 |    0.97  |   1.86  |
|      6 |    0.88  |   2.04  |
|      8 |    1.03  |   1.75  |

**verdict** PASS with caveat. The parallel result is bit-identical to serial at
every thread count, so the threading is sound. The 2.04x ceiling at 6 threads
is the physical-core limit for a kernel that spends most cycles moving memory,
and the 8-thread backslide is hyper-threading oversubscription. Threading buys
~2x, not 4x, on my hardware; squeezing more means shrinking the memory footprint
(so the working set stays in cache) before adding cores.

## Entry 3 - threaded SA march

**date** 2026-09-29

**change** the spalart-allmaras march (`advance2d_sa_rk2`) gained a threaded
counterpart (`advance2d_sa_rk2_par`, `threads = N` under `[numerics]`): the
inviscid sweep, the viscous add, and the sa transport each shard their
independent work across scoped threads and apply deltas serially, so the
result is bit-identical to the serial march at every thread count (verified
at 2/4/6/8 threads on 48x24 and 96x48 plates, all five fields).

**platform** the same 4-core box, power-limited (fans off), under ambient
load 3-5 from unrelated services.

**method** kernel-level timing at the fine convergence grid (320x120) via
a standalone probe, then the end-to-end medium case (160x80, 60000 steps)
serial vs 4 threads.

**measured** at 320x120, per heun stage, 4 threads vs serial: inviscid
sweep 1.37x, sa transport 1.90x, viscous add 0.82x (thread-spawn overhead
swamps it at this size, so the add stays serial below 20k cells). Expected
fine-grid march speedup 1.39x - the 26.6 h convergence run would have been
about 19 h. End-to-end on the medium case the gain is within noise (914 s
serial vs 890 s threaded): the case is too small and the machine too loaded
for the kernel gains to surface.

**verdict** PASS with a stronger caveat than entry 2. The threading is
sound (bit-identical everywhere) and the transport kernel nearly halves,
but this is a memory-bound kernel family on a power-limited 4-core desktop:
expect ~1.4x on fine grids, ~1.0x on medium ones, and nothing under
background load. Set `threads = 4` only for long fine-grid marches.

## Entry 4 - MPI lanes: x-slab decomposition

**date** 2026-12-30

**change** MPI decomposition landed under the Fortran euler core (195b566):
column slabs along x, 2 ghost columns per side, halo exchange and the
global-CFL reduce in Fortran, Rust the front door. Lanes since entry 3:
viscous and two-temperature (6678968, d051c2c, 88b5e04), annular 9-species
combustion (7d4cec9; planar routed off the annular-only kernel by #68),
spray gated single-rank (#82), curvilinear o-grid x-slab (#88).

**platform** the same 4-core box as entries 2-3 (i7-7700T, 8 hardware
threads), release build, OpenMPI 5.0.9 (`mpirun --version`).

**method** `tools/bench_mpi.py` idiom: march `wall:` line only, every rank
count incl. np=1 under mpirun with `NFOR_MPI=1` so all rows take the Fortran
path, 3 repeats, ranks 1/2/4/8, 320x176 station probe, final_time 0.004.
Receipt `cases/mpi-hardening/receipts/scaling-body.json` (body lane, 547
steps), committed with #68, 2026-12-25. The euler/viscous/sa probes are
degenerate at this final_time (uniform inflow is already steady), so the
body lane is the committed row.

**measured**

| ranks | wall s (best of 3) | speedup |
|------:|-------------------:|--------:|
|     1 |              36.50 |    1.00 |
|     2 |              20.06 |    1.82 |
|     4 |              16.81 |    2.17 |
|     8 |              22.23 |    1.64 |

**verdict** PASS with caveat. Strong scaling plateaus near 2x at station
size: np=4 hits 2.17x, np=8 loses to it because 40-column slabs put halo
exchange above march cost. Same bandwidth ceiling as entry 2's threading;
the cure (wider slabs, bigger grids, comm-compute overlap) is a kernel
change. The correctness property is parity with the serial march at every
rank count (`cases/mpi-parity/gates.json`: 245 checks, np=1..5; byte-
identical at the CLI lane guards); scaling is the perf property and it caps
here. Cross-ref: [[research/mpi-hardening|mpi hardening]] finding 5
records the plateau as not actionable at hardening budget.

**grid-size check** (2026-12-30, receipt
`cases/mpi-hardening/receipts/scaling-body-large.json`). The station probe
regrown to 640x352 under the same body-lane physics and final_time 0.004.
1100 steps, double the baseline count, because dx halves under the same
CFL. np=8 slabs widen to 80 columns with the halo unchanged at 2 columns
per side, so the halo-to-march ratio halves if halos are what bind.

| ranks | 320x176 speedup | 640x352 speedup |
|------:|----------------:|----------------:|
|     2 |            1.82 |            1.69 |
|     4 |            2.17 |            2.00 |
|     8 |            1.64 |            1.67 |

Verdict: speedup did not improve with grid size. np=8 still loses to np=4
at both sizes and the plateau stays near 2x. The wider-slab cure is not
supported by this measurement; the wall reads as bandwidth, not slab
width. A same-binary 320x176 control the same day reads 1.86/2.36/1.82x,
within spread of the committed baseline, so the flat result is not host
drift.

## Template

- **date**
- **change**
- **platform**
- **method**
- **measured**
- **verdict**

## See also

- [[numerics/parallel/threading|Threading]]
- [[numerics/parallel/mpi|MPI]]
- [[numerics/foundations/memory-layout|Memory layout]]
- [[numerics/3d/solver|3D solver]]
