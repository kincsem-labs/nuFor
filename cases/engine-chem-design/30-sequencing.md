# Sequencing for the implementation phase

Ordering rationale: land the parity-preserving decomposition FIRST (it is
the only option whose acceptance test already exists and needs no edit),
prove the speedup claim under #33's own protocol, and only then touch any
approximation knob. Each step is independently revertable.

## Step 1 — band-restricted chemistry + byte merge (candidate A)

1. Add `chemistry_substep9_bands(state, species, g, dt, nthr, cells: &[usize])`
   beside `chemistry_substep9` in `combustion_march.rs`, sharing the
   advance_cell dispatch body verbatim (same parcel refill, same slab carve
   within each rank, same max-collect). Do NOT refactor the existing fn's
   loop order — duplication here is cheaper than shared-state drift.
2. Swap the call site at `cutcell_combustion_mpi.rs:639`: rank r builds its
   band index list (owned columns of case_init's x-slab), integrates, and
   merges species planes via `gather_fields_mpi` + `mpi_bcast_field`; packs
   per-rank oversub maxima into one gathered plane and reduces with f64 max.
3. Unit test: band partition covers all nx*ny cells exactly once for every
   split shape (reuse the split table from
   `the_window_bounds_clamp_at_the_domain_and_keep_the_owned_columns_in`).
4. Gate: run UNMODIFIED
   `engine_cut_merges_notice_free_and_reproduces_the_serial_bytes` at np=2..4.
   Byte-equal restarts = candidate A proven. Red = wiring bug, fix forward.
5. Bench receipt re-run (#33 protocol verbatim: release build, OpenMPI,
   gate-before-run contention checks, >=3 samples, spread filter): np=1 vs
   np=2 vs np=4 on the committed fixture, threads policy stated per arm
   (threads x ranks <= 4 physical cores). Record measured speedups into
   the diagnosis doc's perf section or a new cases receipt. THIS is where
   the projected 1.5-2.8x gets accepted or killed with data.

Exit criteria: byte-identical restarts AND bench shows positive speedup at
np=2. If bench shows flat-to-negative, STOP and report — the honest verdict
may be that this 4-core box cannot show a chem-split win on a 4400-cell
fixture (comm floor + replicated tail); do not force it.

## Step 2 — balance instrumentation (only if step 1 bench shows skew)

Per-rank chemistry-time counters (wall, local) + substep-count histogram
from li_arm. Cheap, read-only diagnostics; no scheme change. Interleaved
band assignment becomes a flag ONLY on measured imbalance evidence.

## Step 3 — deferred (manager-gated, out of this artifact's scope)

Anything touching the replicated tail (SRD pooling), integrator swaps,
cadence decoupling, or tolerance-based gates is a NEW commission with its
own parity analysis. Killed options stay killed unless measurement says
otherwise and brent grants a scheme-change directive.

## Test/gate surface summary (what changes, what must not)

| surface | change | note |
|---|---|---|
| engine gate `mpi_cli_engine_cut.rs` | NONE | validator stays as-is |
| `cases/mpi-parity/*` | NONE | untouched lane family |
| `combustion_march.rs` | +1 fn | shared kernel body |
| `cutcell_combustion_mpi.rs` | ~1 call-site swap + docs | module comment :98-101 reworded to match |
| Fortran kernels | NONE | stop-line held: no kernel internals touched |
| SA/uplus surfaces | NONE | other lanes' territory, never touched |

Verification checklist for the implementing worker: cargo test core+cli
green; clippy/fmt clean (-D warnings CI toolchain); bench numbers recorded
with the exact env caveats from #33 (LD_LIBRARY_PATH openmpi, turbo-throttle
spread filter); base sha noted in the commit chain.