# MPI march perf profile — where the wall-time goes

Date: 2026-12-31. Worker: requiem (measurement-only lane, TIER S). No tracked
files modified; no commits. Clone at origin/main 878b40c, release build
`cargo +1.100.0 build --release`, binary md5 in SOURCES.md5 via wall-matrix log.

## Question

The optimization ledger (docs/performance/optimization-ledger.md, Entry 4)
established a ~2x strong-scaling plateau and GUESSED the np=8 regression is
"40-column slabs put halo exchange above march cost". That halo-vs-stencil
split was never measured. This lane measures it.

## Method

- Published idiom from tools/bench_mpi.py: body lane (sphere, eqair euler,
  320x176 station probe, x0=-2..36, y0=-13..13), final_time 0.004, 547 steps,
  NFOR_MPI=1 so np=1 also takes the Fortran path, mpirun --oversubscribe,
  ranks 1/2/4/8, 3 repeats, march `wall:` line only. Receipt:
  wall-matrix-body.{json,log}.
- Profiler: `perf record -e task-clock -F 199 --call-graph dwarf,8192` over the
  full mpirun tree (perf works here despite perf_event_paranoid=2: recording
  own processes under mpirun is allowed; smoke receipt perf-smoke.data). No
  fallback (callgrind / phase instrumentation) was needed.
- One profiled run per rank count (perf-full-np{1,2,4,8}.data, raw
  perf-report-np*.txt text). The profiled runs' wall lines (36.3/19.6/14.9/
  18.7 s) match the 3-repeat matrix within spread, so the profiles represent
  the published numbers.
- Classification: classify_perf.py walks each sample's call chain frame by
  frame (chains truncate at depth 1-2 under -O2 dwarf unwinding, so membership
  is any-frame, not entry-anchor). Buckets: halo_comm (halo_exchange_*),
  ghost_ops (reseed/restore), mpi_reduce (CFL/scheme allreduce incl. the
  OpenMPI sched_yield/opal_progress spin), visc_chem, transport (chunked-body
  protocol: gather/bcast/band-projection/residual/slab-carve), stencil
  (euler2d_step_rk2 + flux/riemann/eqair-closure + nfor_mpi_step frame),
  mpi_lib_wait (chains with only MPI-runtime frames), non_march (startup/io,
  reported separately, outside the `wall:` line).
- Split percentages are over RANK-AGGREGATED march user CPU (task-clock:u).
  Kernel-blocked time is not user-CPU-sampled; at np=8 on 4 physical cores
  (i7-7700T, 8 hardware threads) ranks oversubscribe, which is part of why the
  np=8 wall row regresses (ledger Entry 2 already attributes the 8-thread
  backslide to HT oversubscription).

## Wall matrix (3 repeats, best of 3)

| ranks | wall s | speedup |
|------:|-------:|--------:|
| 1 | 36.03 | 1.00 |
| 2 | 19.49 | 1.85 |
| 4 | 15.63 | 2.31 |
| 8 | 20.00 | 1.80 |

Matches committed Entry 4 (36.50/20.06/16.81/22.23) within spread.

## Time split (% of march user CPU, all ranks aggregated)

| bucket | np=1 | np=2 | np=4 | np=8 |
|--------|-----:|-----:|-----:|-----:|
| halo exchange (halo + allreduce spin + mpi wait) | 0.3 | 5.7 | 19.0 | 15.5 |
| local stencil (euler heun pack + fluxes + closure) | 97.3 | 88.2 | 68.3 | 62.4 |
| viscous / chemistry | 0.0 | 0.0 | 0.0 | 0.0 |
| other = chunked-body transport (gather/bcast/project/residual) | 2.5 | 6.1 | 12.8 | 22.2 |

viscous_chemistry is structurally zero: the committed scaling probe is the
eqair euler body lane; the ledger itself notes the euler/viscous/sa probes are
degenerate at this final_time. Nothing in this lane's code path runs a
viscous, SA, or species kernel.

Stencil sub-families (% of march CPU):

| sub-family | np=1 | np=4 | np=8 |
|------------|-----:|-----:|-----:|
| eqair closure (tgas1/cea table eval: log10+exp+bilinear) | 55.0 | 39.6 | 37.5 |
| riemann flux (hllc/star_state/row_fluxes) | 24.2 | 15.8 | 13.3 |
| sweep/update driver + step pack | 18.0 | 12.8 | 11.5 |

Transport sub-families (% of march CPU):

| sub-family | np=4 | np=8 |
|------------|-----:|-----:|
| mpi_bcast_state (full-domain broadcast back to every rank) | 7.5 | 13.4 |
| residual measure (Convergence2d::snapshot on full state) | 1.7 | 4.3 |
| slab carve/marshalling glue | 1.7 | 2.5 |
| nfor_mpi_gather | 1.8 | 1.8 |
| band projection (apply_solid_ref) | 0.1 | 0.2 |

Per-rank spread at np=8 is tight (13.4-14.5 s user CPU per rank; halo_comm
3.1-4.4%, transport 21.1-26.7% per rank), so the aggregate is not one straggler.

## Dominant cost

- np=4: local stencil, 68.3% of march CPU. Within it the eqair closure is the
  single biggest kernel family (39.6% of total march CPU). Communication
  (halo+allreduce) is 19.0%; chunked transport 12.8%.
- np=8: local stencil, 62.4% (closure 37.5% of march CPU). The number that
  GREW is chunked-body transport: 12.8% -> 22.2%, of which the full-domain
  broadcast alone is 13.4% of all march CPU. Communication is 15.5%.

## Verdict

The single best optimization target is FUSING THE EQAIR CLOSURE — replace the
per-face `tgas1_pressure_at` + `tgas1_sound_at` pair with one fused
(p, a) table lookup. Measured evidence: the closure family is 55-60% of the
stencil and 37.5-55% of total march CPU at EVERY rank count (the only family
that is), and `__log10_finite` alone is 21.3% of all nufor user CPU at np=8
(perf report, called from tgas1_pressure_at/tgas1_sound_at/
gamm_and_partials_tgas1). The kernel calls pressure_at and sound_at separately
on the same (rho, e) face state (nuforsolver2d.f90:204-209 x-sweep,
nuforfluxes.f90:224-232 y-sweep), and each internally recomputes the identical
log10(rho/rho0), log10(e/e0) and the gamm_and_partials_tgas1 bilinear region
search — two full table evals where one suffices. The fused counterpart
already exists and is proven in the Rust core (eqair_cea.rs p_a_at, "fused
single-lookup state ... results are identical to the split calls"), so this is
a port of a shipped fix, not new numerics. Second target (the one that makes
np=8 worse than np=4): the chunked-body per-step protocol — every rank holds
the FULL domain state, so gather + band projection + full-domain broadcast +
full-state residual run per step at O(domain) per rank (22.2% of march CPU at
np=8, broadcast 13.4%). Third: the per-Heun-stage CFL allreduce spin
(11-15% at np>=4).

What the measurement REFUTES: ledger Entry 4's stated np=8 mechanism ("halo
exchange above march cost"). Halo exchange itself is 3.1-4.4% per rank at np=8;
halo+allreduce combined never exceeds 19% at any rank count. The np=8
regression is dominated by the O(domain)-per-rank chunked transport protocol
plus 8-rank oversubscription on 4 physical cores — not by halo volume. Reducing
halo volume is therefore NOT the supported next move; fusing the closure is,
and it pays at every rank count including np=1.

## Honest limits

- task-clock:u samples user-mode CPU only; kernel/block time (the HT-
  oversubscribed waits at np=8) is not in the buckets. The split is of march
  user CPU, not of wall.
- Dwarf call chains truncate at depth 1-2 under -O2; bucket membership is
  any-frame with priority ordering, and pure-MPI-runtime chains with no
  visible solver caller land in mpi_lib_wait (0.2-0.6%) rather than being
  force-attributed.
- One profiled run per rank count (the wall matrix's 3 repeats bound the run
  noise; profiled-run walls agree with matrix bests within 7%).
- 547-step march = ~0.2 s/step/rank-scale workload; per-step phase jitter
  averages out over 547 steps x 8 ranks = ~4.4k rank-steps at np=8.

## Receipts index

- wall-matrix-body.{json,log} — 3-repeat wall matrix + host metrics
- perf-full-np{1,2,4,8}.data — raw perf records (task-clock, dwarf)
- perf-report-np{1,2,4,8}.txt — raw perf report text (symbol sort)
- perffull-np*.log — profiled-run stdout (steps/wall lines)
- phase-split-full-np{1,2,4,8}.json — classifier output (7 buckets + per-rank)
- summary-np{1,2,4,8}.json — one JSON per rank count: wall, 4-way split,
  stencil/transport sub-families, raw buckets
- classify_perf.py — the classifier (deterministic, re-runnable)
- perf-smoke.data, perf-np{1,2,4,8}.data + phase-split-np*.json — short
  (6-step) pilot captures kept as method receipts (startup-dominated; kept to
  document the classifier iteration)
- case-body.toml — the probe case (bench_mpi.default_case("body","0.004"))
- SOURCES.md5 — md5 over every file in this directory
