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

## Entry 5 - fused tgas1 pressure+sound closure

**date** 2026-12-31

**change** the face-closure evaluation gained a fused single-lookup
function: `tgas1_p_a_at(rho, e) -> (p, a)` in `fortran/api/nufoeqair.f90`,
which evaluates the guard, the two log10 normalizations and
`gamm_and_partials_tgas1` ONCE per face and then evaluates BOTH tails
(pressure and sound speed) off the same gamma partials. The split
`tgas1_pressure_at` and `tgas1_sound_at` are kept (other callers may use
them); the two face-eval call sites (`fortran/api/nuforfluxes.f90`
y-sweep, `fortran/api/nuforsolver2d.f90` x-sweep) now call the fused
function once per face instead of calling the two split functions
back-to-back on the same (rho, e). This mirrors the Rust core's fused
`eqair_cea::p_a_at` single-lookup (crates/nufor-core/src/eqair_cea.rs),
which has shipped the same fusion for the serial lanes.

**platform** the same 4-core box as entries 2-4 (i7-7700T, 8 hardware
threads), release build (`cargo +1.100.0 build --release`), OpenMPI 5.0.9.

**method** same-box A/B against the split baseline, both revisions built
fresh in one session and the runs interleaved to cancel host drift. The
`tools/bench_mpi.py` idiom: march `wall:` line only, body lane (sphere,
eqair euler, 320x176), final_time 0.004, 547 steps, ranks 1/2/4/8, 3
repeats, `nice -19`. Receipts:
`cases/perf-profile/wall-matrix-body-{split,split2,fused,fused2}.json`
(two independent measurement sessions). Profile:
`perf record -e task-clock -F 199 --call-graph dwarf,8192` over the full
np=8 mpirun tree on both builds; bucket split via
`cases/perf-profile/classify_perf.py`, receipts
`cases/perf-profile/closure-fusion-np8-{split,fused}.json`. The split
profile reproduces the 2026-12-31 perf-profile FINDINGS.md np=8 numbers
(`__log10_finite` 21.34% children).

**measured**

Wall, body lane, best of 3, two independent interleaved sessions. Each
cell is the same-session split vs fused best-of-3, so the delta cancels
host drift. Fused wins in all 8 rank-cells; the np=8 row is the noisiest
(8 ranks oversubscribe 4 physical cores), so its two sessions bracket a
wider range and the np=8 result reads "7-20% faster, direction certain,
magnitude session-dependent":

| ranks | split s (ses1 / ses2) | fused s (ses1 / ses2) | fused vs split (ses1 / ses2) |
|------:|:---------------------:|:---------------------:|:----------------------------:|
|     1 |     36.11 / 37.13     |     29.12 / 29.16     |      -19.3% / -21.5%       |
|     2 |     19.49 / 20.23     |     15.90 / 16.10     |      -18.4% / -20.4%       |
|     4 |     14.57 / 16.96     |     13.35 / 13.63     |       -8.4% / -19.6%       |
|     8 |     20.65 / 21.58     |     19.18 / 17.26     |       -7.1% / -20.0%       |

The separation holds at every rank count: the WORST fused run beats the
BEST split run (np=1: 29.16 < 36.11; np=2: 16.10 < 19.49; np=4: 13.63 <
14.57; np=8: 19.18 < 20.65), so the win is not a within-session artifact
even where the cross-session spread is wide. The residual spread is host
noise at np>=4, where 8 ranks oversubscribe 4 physical cores; np=1 and
np=2 are tight across sessions because the closure is the dominant share
there and communication is smallest.

np=8 profile, both builds (`task-clock:u` over the mpirun tree):

| metric | split | fused |
|--------|------:|------:|
| `__log10_finite` children share | 21.34% | 13.68% |
| eqair closure family share (any-frame) | 33.5% | 23.7% |
| total march user CPU | 103.5 s | 80.8 s |
| local stencil share | 62.4% | 56.9% |

The split build shows the duplicate as predicted: `tgas1_pressure_at`
and `tgas1_sound_at` each call `__log10_finite` on the same face state
(perf-report-np8.txt callers 3.40% + 3.24% + 13.87% self). The fused
build collapses both into `tgas1_p_a_at` (15.10% children) and the
compiler had NOT common-subexpression-eliminated the duplicate log10, so
the fusion is a real kernel change, not a no-op.

Bit-identity: the fused march is byte-identical to the split march. The
body case (547 steps) and the eqair-heavy aeroshell-capsule-trim case
(1804 steps) were marched under both builds with `restart_out`; the
NUF2 restart files are byte-identical (`cmp`), all four conserved planes
(rho, mx, my, e) show max absolute and relative delta 0.0 under the
restart-plane reader idiom of
`crates/nufor-cli/tests/mpi_cli_parity.rs`, the VTK field output is
byte-identical, and the run-log lines match exactly except the wall
figure. Aeroshell wall: 235.0 s split vs 195.6 s fused (-16.8%).

**verdict** PASS. The fusion converts the dominant kernel family into a
single lookup: the eqair closure was 33.5% of np=8 march user CPU before
and 23.7% after, and the wall drops 7-20% at every rank count (the gain
is largest at np=1-2 where the closure is the biggest share and
communication is smallest). The result is bit-identical to the split
calls on both the body and the aeroshell cases, so this is a pure
kernel-cost change with no numeric surface. The np=8 wall gain is smaller
than np=1 because the np=8 march is partly bound by the chunked-body
transport protocol (22-28% of march CPU), which the fusion does not
touch; the closure share still drops there (33.5% -> 23.7%). Entry 4's
halo-explanation of the np=8 plateau is not confirmed by this; the
remaining np=8 cost sits in transport, not the closure.

## Entry 6 - np=8 chunked-body transport protocol: profiled, and the bcast staging was reducible

**date** 2026-12-31

**change** `mpi_bcast_state` (crates/nufor-core/src/ffi_mpi.rs), the per-step
full-state refresh after the rank-0 band projection in the chunked-body
march: the packed wire buffer changed from per-cell interleaved
([r, mx, my, e] per cell) to planar concatenated ([rho | mx | my | e]).
The Fortran broadcast (nfor_mpi_bcast4 in fortran/api/nuforcollect.f90) is
byte-agnostic and needed no change. The pack and unpack loops collapsed
from a strided 4-way `Vec::push` merge plus a strided de-interleave into
four contiguous `extend_from_slice` / `copy_from_slice` copies. Every
rank computes the same 4n doubles in the same order; only the byte order
inside the message changed. Not a physics change.

**platform** the same 4-core box as entries 2-5 (i7-7700T, 8 hardware
threads), release build (`cargo +1.100.0 build --release`), system
OpenMPI 5.0.9 (`mpif90`/`mpirun` under /usr/lib64/openmpi).

**method** fresh np=8 profile of the body lane (sphere, eqair euler,
320x176, final_time 0.004, 547 steps), taken before and after the change
in the same session, `perf record -e task-clock -F 199 --call-graph
dwarf,8192` over the mpirun tree, classified with
`cases/perf-profile/classify_perf.py` (buckets: any-frame match, chains
truncate under -O2/dwarf; see the committed FINDINGS.md limits). The
wire-vs-staging split was classified by chain content: a sample lands in
wire-wait when an MPI runtime wait/progress frame is visible anywhere in
the chain (sched_yield, opal_progress, mca/ompi/pmpi/btl frames);
staging when the chain shows the copies under bcast/gather/carve/
convergence frames; the residual remainder is reported separately. A
stand-alone scratch micro-benchmark (receipt:
`cases/perf-profile/transport-lane/bcast_wire_bench.c`, not part of the
workspace) measured the pure MPI_Bcast of the exact 4n payload (225280
doubles, np=8, 547 steps) with the same pack/unpack copies to bound the
wire cost independently of perf. Bit-identity: body case under np=8 with
`restart_out` on the base binary (e14f3f2, the commit the fix branch was
cut from) vs the changed binary,
NUF2 restart byte-compare (`cmp`) plus the restart-plane reader idiom of
`crates/nufor-cli/tests/mpi_cli_parity.rs` (4 planes, rho/mx/my/e). Wall
the usual 3-repeat matrix was attempted (`wall-ab-*.txt`); see the
verdict for why it is not used as the headline.

**measured** np=8 march user CPU, both builds, same session (all
numbers from `perf record` + `classify_perf.py`,
`cases/perf-profile/transport-lane/transport-split-{before,after,after-rep}.json`):

| bucket | before (main) | after | after (repeat) |
|--------|--------------:|------:|---------------:|
| march user CPU (rank-aggregated) | 81.61 s | 83.28 s | 101.94 s* |
| chunked-body transport total | 22.87 s (28.03%) | 19.42 s (23.32%) | 19.42 s (19.05%) |
| - transport, staging (copies/pack/unpack) | 19.99 s (87.5%) | 16.41 s (84.5%) | n/a |
| - transport, wire-wait (MPI runtime frames) | 2.85 s (12.5%) | 2.94 s (15.1%) | n/a |
| - mpi_bcast_state family (staging incl. the 4n message copies) | 11.91 s | 8.37 s | n/a |
| halo exchange | 3.46 s (4.24%) | 3.91 s (4.69%) | 5.54 s (5.44%) |
| local stencil | 46.89 s (57.46%) | 49.94 s (59.96%) | 55.21 s (54.16%) |
| mpi reduce (CFL allreduce spin) | 7.62 s (9.34%) | 9.53 s (11.44%) | 21.04 s (20.64%) |

*the repeat profile ran under heavier external host load; transport's
ABSOLUTE CPU is identical to the after-run (19.42 s), which is consistent
with the reduction coming from the code change rather than host drift.

The wire was never the problem at this payload size: the micro-benchmark
pinned a pure MPI_Bcast of 225280 doubles at 1.2 s per 547 steps
(~2.2 ms per step per np=8 tree), versus the 11.9 s the bcast path
attributed before the change. The cost was the strided staging copies
around the wire, and those fell 11.91 -> 8.37 s with the layout change
(-30% in the bcast family; -3.4 to -3.6 s in the transport staging
class). The residual-measure clone in Convergence2d::snapshot
(`state.clone()` once per chunk on residual-target cases, ~4.3 s at np=8)
is now the largest remaining staging item in the transport bucket; it
is left alone because it implements the residual termination feature,
not the wire protocol, and changing it is a separate design, not a
layout fix.

Bit-identity: the restart files are byte-identical (`cmp`) and all four
conserved planes (rho, mx, my, e, 56320 cells each) read worst relative
delta 0.0 under the restart-plane parser. VTK field output and run-log
lines unchanged except the wall figure.

Wall: not claimed. The interleaved A/B wall matrix on this host
(every round base and planar, same command, 5 rounds) spanned 19-38 s on
both sides with no separable signal (base mean 26.16 s, planar mean 24.39 s,
but the external-load co-drift exceeds the expected ~0.4 s per rank the
staging change should return); an earlier quieter 6-round window read
the same ordering with no resolvable delta (base mean 33.6 s, planar
mean 30.0 s). The measured claim is the
CPU-share one: 3.4-3.6 s less transport staging per march, wire
unchanged.

**verdict** PASS, with the wall explicitly not claimed. The np=8
transport cost is reducible staging overhead, not a wire/bandwidth or
halo wall: the pure MPI wire was ~12% of the bucket; the staging copies
around it were ~88%, and the biggest single staging family (the bcast
interleave) yielded to a byte-order-only layout change with bit-identical
output. This confirms Entry 5's placement of the remaining np=8 cost in
transport rather than the closure, and refines it: not wire time but
staging CPU. The remaining bucket is still dominated by staging
(Convergence2d::snapshot's clone) and the allreduce spin, both
identifiable, neither touched here (one-change rule for this lane).

Preservation gates at the changed tree: `cargo build --release` clean;
`cargo test --release` (workspace) rc=0; the CI "MPI parity smoke"
ladder replayed per invocation (one test per mpirun process, the CI
retry idiom) passes 102/102; `mpi_restart` passes 3/3 per invocation;
`mpi_cli_parity` 8/8; `mpi_cli_body_seam` 2/2; `cargo fmt --all
-- --check` clean; `cargo +1.100.0 clippy --workspace --all-targets --
-D warnings` clean; `python3 tools/repo_hygiene.py` clean. A bulk
`--ignored --test-threads=1` sweep under one np=8 mpirun dies at the
same point on the UNCHANGED base tree (exit 14, `MPI_Comm_f2c` called
after `MPI_FINALIZE`, identical abort location and 7 passing tests as
the edited tree), so that bulk shape is a pre-existing harness
teardown-ordering abort, not this change; the parity finding stands on
the per-invocation results above and the per-field rel diff numbers,
not on the process exit code of the bulk sweep.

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
