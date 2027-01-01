# Chunked-body transport protocol - np=8 profile and one reduction

Date: 2026-12-31. Worker: requiem (TIER S, single real stream: one
measurement of the chunked-body transport bucket plus the one kernel
change the measurement selected; the measurement is validation of the
same stream, so the author count is 1). Clone at origin/main e14f3f2.

## Question

The ledger (Entry 5) placed the remaining np=8 cost in the
chunked-body transport protocol (22-28% of march CPU), not the closure.
Is that cost wire (bandwidth/halo wall) or reducible staging/comm
overhead?

## Verdict

Reducible staging, not wire. The pure MPI_Bcast of the exact payload
(4*n = 225280 doubles, np=8, 547 steps) measured ~1.2 s per march
(~2.2 ms per step), versus 11.9 s the bcast path carried in the
np=8 profile. The staging copies around the wire were ~88% of the
transport bucket; wire-wait was ~12%. The single largest staging item,
the per-cell interleaved AoS pack/unpack around nfor_mpi_bcast4, was
replaced by a planar-concatenated wire layout (same 4n doubles, same
order on every rank, byte order inside the message only). March CPU
share went 28.0% -> 23.3%, staging in the bcast family went
11.9 s -> 8.4 s, and the change is bit-identical (NUF2 restarts cmp-equal;
4 planes worst rel diff 0.0).

See docs/performance/optimization-ledger.md Entry 6 for the numbers,
the gate evidence, and why the wall is not claimed (host-load noise;
fine-grained wall on this shared box is unresolvable for a sub-10%
staging change).

## Transport sub-family split (np=8 march user CPU, fresh profiles)

| sub-family | before (main) | after |
|------------|--------------:|------:|
| mpi_bcast_state family (staging incl. the 4n message copies) | 11.91 s | 8.37 s |
| residual measure (Convergence2d::snapshot memmove) | ~4.3 s | ~4.4 s |
| slab carve/marshalling glue | ~2.0 s | ~2.0 s |
| nfor_mpi_gather | 0.96 s | 0.88 s |
| apply_solid_ref band projection | ~0.14 s | ~0.14 s |
| wire-wait (all MPI runtime wait/progress frames) | 2.85 s | 2.94 s |

The remaining bucket after the change is still staging-dominated; the
largest item is Convergence2d::snapshot's clone (residual-target cases).
Not touched: it implements the residual termination feature, not the
transport wire; changing it is a separate design, not a layout fix.

## Receipts index

- transport-split-before.json - classify_perf.py output, main e14f3f2 build
  (AoS-interleaved bcast), np=8 body lane
- transport-split-after.json / transport-split-after-rep.json - same tool,
  changed build; the repeat ran under heavier external host load and is
  the staging reduction, not independent corroboration (both after runs
  report identical absolute transport CPU 19.42 s)
- bcast_wire_bench.c - stand-alone micro-benchmark: pack
  (AoS interleave, the pre-change staging layout) + MPI_Bcast + unpack,
  np=8, 547 steps, the wire-bounding measurement (scratch, not part of
  the workspace)
- wall-ab-matrix.txt - 5 rounds interleaved base/planar np=8 wall
  (not separable from host noise; kept as the honest negative receipt)
- wall-ab-quiet.txt - 6 rounds in a quieter window, same result
- crates/nufor-core/src/ffi_mpi.rs - the change (mpi_bcast_state pack/unpack
  only; no Fortran change)

Honest limits: task-clock:u samples user CPU only; kernel/block time
(the np=8 oversubscription waits) is not in the buckets; dwarf chains
truncate under -O2/-O3 so bucket and wire-vs-staging membership is
any-frame with the truncation-fallback documented in the FINDINGS.md
limits; one profiled run per build plus one repeat for the after
build; host load fluctuates (loadavg 2-8 across the session).
