---
title: Diagnosis: engine-cycle cut-cell cases under mpirun (rank-invariant fallback)
---

Scope: bring the engine/combustion-class body-bearing cases (chamber-throat contour family, `wall_representation = "cut"`, `eos = "combustion"`) to MPI multi-rank coverage as an extension of PR #24's windowed-slab cut-cell lane. Date 2026-12-17; branch `worker/trawler/engine-cut-mpi` (base main @ fe6fe77); stacks on #24 conceptually, carries no dependency on its code. Superseding follow-up sections are kept because their corrections are part of the record.

## What was found

1. **A serial cut+chemistry path exists and is deterministic.** `cutcell_combustion::advance2d_combustion_axi_cut_rk2` (wired at `crates/nufor-cli/src/main.rs` under `wall_representation = "cut"`). Two independent np=1 marches of wall-regenerative (50 steps) produce byte-identical VTK (`sha256 332cfcd…`) and identical `wall-duty.csv`. The planar species kernel does NOT serve this class (`gamma_of` in `cutcell_planar_march.rs` answers `InvalidArgs` for Park5/Combustion), so the axi kernel is the only live path and its behavior is load-bearing.
2. **Defect: the axisymmetric runner had zero MPI dispatch.** Under mpirun every rank executed the full serial march and raced on shared output files (measured: np=2 wall 69.3 s vs 35.3 s serial ≈ 2x duplication; both ranks wrote the same `wall-regenerative.vtk`; no notice). Results looked rank-invariant by luck of duplicate computation, not construction; the output race is a real corruption vector when cadence differs across ranks.
3. **Windowing this class with #24's scheme was unsound today** (claim later corrected below): #24's planar window relies on bounded stencil reach (four-column halo contains all contamination, proven against the inviscid planar operator). The axi combustion cut kernel's burned-gas source pools face increments ring-by-ring until pooled volume reaches one cell (SRD pooling in `cutcell_combustion.rs`); the pool reads static `cut.vol` but its reach is data-dependent per placement, so no fixed halo contains it against every placement — same failure class that made #24 refuse the planar viscous stencil (measured drift 3.1e-11 x-momentum at np>=2, routed loudly to serial rank-0). Shipping a lane that passes the committed case while drifting quietly elsewhere converts a known gap into hidden error; per #24's honest-uncovered tie-break, the loud fallback was right at the time.

## What ships (v1)

`run_case_axi` gains the planar runner's non-root guard: under mpirun non-root ranks exit after `mpi_shutdown()`; rank 0 prints `no mpi lane serves the axisymmetric class yet; falling back to the serial rank-0 march` and marches serially; both terminal exits finalize so mpirun never reports abnormal termination. New CLI gate `crates/nufor-cli/tests/mpi_cli_engine_cut.rs` asserts at np=1..4: fallback notice exactly once per rank count, no `[mpi cut]` windowed marker, restart bytes bit-identical to plain serial at every rank count (rank invariance by construction: one writer, one kernel). Verification: np=1 determinism byte-identical; np=2 post-fix RC=0, notice once, restart sha256 `32c1f167…` == serial; fmt/clippy clean.

## Follow-up (same day, `worker/trawler/engine-cut-lane`): both prerequisites fell; the lane shipped

Two claims above were too strong; correcting them unlocked the lane. This section supersedes "What remains uncovered" and v1's fallback contract.

### Correction 1: pool reach is placement-dependent, not flow-data-dependent

SRD ring walk reads ONLY static `cut.vol` — membership is a property of where the contour falls against the grid, never of flow state. Campaign in `crates/nufor-core/tests/engine_pool_reach.rs` over nine placements on the committed geometry (110x40 h2o2 Li2004 mu=6e-5, the #25 fixture):

| placement | cut cells | max reach | rings | overshoot |
|-----------|-----------|-----------|-------|-----------|
| committed | 159 | 9 | 9 | 6.39x |
| shift +1 col | 131 | 1 | 1 | 6.39x |
| shift -1 col | 159 | 1 | 1 | 6.76x |
| shift +2 col | 130 | 1 | 1 | 6.39x |
| shift -2 col | 158 | 1 | 1 | 6.76x |
| shift +1 row | 148 | 9 | 9 | 6.40x |
| shift -1 row | 159 | 5 | 5 | 8.93x |
| shift half col | 135 | 1 | 1 | 6.50x |
| shift diagonal | 238 | 1 | 1 | 7.49x |

Reach varies 1-9 cells and stays finite (box growth saturates at domain edges; overshoot stops one ring past target volume, worst 8.93x). So route A (widened halo) was correctly rejected — but the unfixable part is the VARIANCE, not unboundedness. A walk whose membership is static and fully replicated needs no containment at all.

### Correction 2: species planes already had collectives

`gather_fields_mpi` (`nfor_mpi_gather_nf`) gathers ANY nf plane-major fields through the same slab decomposition as the conserved four; `mpi_bcast_field` broadcasts any f64 buffer from rank 0. No new Fortran was written; prerequisite 2 dissolved into calling the existing generic pair.

### What shipped: replication + split-merge (#24's trick, extended)

Every rank holds the full state and species planes; one kernel call splits:

1. HALF A (windowed): flux sweep + per-cell increments on the owned slab widened by five-column halo (#24 floor of four plus one column closed-face slot margin), through the SAME shared stage functions the serial kernel calls, on COPIES of the parent grid's widths/centers — bit-identity at owned columns by construction.
2. MERGE 1 (bytes only): owned increment strips -> `gather_fields_mpi` -> `mpi_bcast_field`; arithmetic never rides the wire.
3. FULL TAIL (replicated, zero communication): SRD pooling, positivity guard, viscous wall, scaffold restore run verbatim on the merged full state via serial stage functions. Identical arithmetic on identical numbers on every rank => states stay bit-identical by induction; pooled neighborhoods need no halo because nothing communicates inside the walk. This neutralizes the variance finding.
4. HALF B (windowed): aperture-weighted species transport on post-tail slices, riding HALF A's immutable mass-flux sweeps; owned species strips merge through the same generic collectives.
5. rk2 wrapper mirrors the serial one exactly (clone/kernel-twice/average, post-step dt probe, chemistry substep), full-state and identical across ranks by induction; stop decisions agree everywhere.

Serial and MPI lanes share ONE implementation of every bounded stage (`cutcell_combustion.rs` stage functions, commit c6e01df); drift between them is structurally impossible short of a wiring error, which the gate polices. Gate results (committed geometry, OpenMPI 5.0.2): np=1 sha256 stable across two runs (`e1f6e821...`); np=2 execution notice-free, marker `axisymmetric-mpi-cut`, exit 0; np=2..4 restart parity BYTE-IDENTICAL at every rank count (gate `engine_cut_merges_notice_free_and_reproduces_the_serial_bytes`); workspace tests, clippy, fmt `-D warnings` clean. Still uncovered: curvilinear axi runner keeps non-root-guard posture (separate mesh family, no gate here — flagged for follow-up commission); Park5/park2t/SA cuts keep #24-era refusals; non-Li2004 combustion lanes fall back loudly (merged kernel mirrors the serial hardcoded Li2004 flux-closure lane and says so).

## Perf follow-up (release build): net-negative at every rank count; chemistry pays

Same committed fixture as the gate (chamber-throat contour, 110x40, h2o2 Li2004, mu=6e-5, threads=4, cfl=0.3, quasi-1d seed), release-profile build, OpenMPI 5.0.9, 8-core i7-7700T. March capped at exactly 60 steps per run (gate's 12 too short for stable wall-clock); repeats until >=3 clean samples survived filtering. All timings measure ONE computation at different rank counts: restart sha256 `5cebd470...` identical across plain, np=1, np=2, np=4.

Contamination control mattered more than usual: the box also runs a wine game-test loop bursting to 5-6 busy cores on a ~3 min cycle. An early round landed mid-contention and read 33% slow against itself — thrown out. Every recorded run started behind a gate on instantaneous external cpu burn, MemAvailable >= 6 GiB, idle swap; each finished run carries its integrated external-burn score; burst-contaminated runs discarded and rerun, never averaged. Spreads after filtering <9% everywhere; bench tree ran elevated priority so tenant bursts could not leak in.

| config | steps | march wall, median | spread | speedup vs np=1 | efficiency |
|---|---|---|---|---|---|
| plain binary (serial) | 60 | 29.4 s | 8.6% | -- | -- |
| mpirun -np 1 | 60 | 28.2 s | 5.0% | 1.00 | -- |
| mpirun -np 2 | 60 | 47.6 s | 4.6% | 0.59 | 0.30 |
| mpirun -np 4 | 60 | 94.0 s | 3.4% | 0.30 | 0.075 |

Efficiency = np=1 time / np-time / ranks (the definition asked for). Normalizing against the plain serial march instead moves numbers by less than spread (np=1 sits inside the serial band), so baseline choice changes no verdict. March wall is the solver's own reported time (parse/output excluded); process-level wall adds 1-3 s launch overhead. Per-rank cpu seconds sampled from /proc during each march (runner emits no per-rank timers) come out equal across ranks (np=2 ranks ~137 s, np=4 ~148 s each) because every rank executes identical replicated work. Total cpu burn scales almost linearly with ranks: 93 core-s at np=1, 274 at np=2, 597 at np=4. Wire stays cheap; duplication is the cost. np=1 under mpirun sits inside the serial band, so fixed overhead is invisible at one rank; from two ranks up each extra rank re-runs every full-state stage over the whole grid and nothing divides.

Verdict: still net-negative, and release did not rescue it. np=2 costs ~1.6x serial wall, np=4 ~3.2x (efficiency 0.31, 0.078). Dominant cost is the nine-species chemistry substep (~78-85% of step, A/B below) running replicated on every rank — exactly the replication the bit-parity argument requires. The lane earns its keep as a correctness structure (byte-identical restarts at every rank count, reconfirmed by this bench), not a speedup. A wall-time win needs a different decomposition of the chemistry stage, not more halo tuning.

Where the time goes — A/B of `chemistry_substep9` (other stages unchanged, both arms back-to-back in one quiet window, 20 steps):

| arm | np | chemistry on | chemistry off | chemistry share |
|---|---|---|---|---|
| 20-step march | serial | 8.55 s | 1.90 s | ~78% |
| 20-step march | np=2 | 13.32 s | 2.06 s | ~85% |

And a `[numerics]threads` sweep at 30 steps (serial and np=2 only):

| threads | serial | np=2 | ratio |
|---|---|---|---|
| 1 | 36.0 s | 36.3 s | 1.01 |
| 2 | 20.9 s | 22.0 s | 1.05 |
| 4 | 13.0 s | 19.3 s | 1.48 |

Together these say what the architecture predicts: chemistry runs over the REPLICATED full state on every rank, multiplying with rank count instead of dividing; chemistry off, np=2 costs what one rank costs; on, np=2 pays ~2x per-rank work minus small windowed-stage savings. Threads interact badly at the committed setting: fixture sets threads=4 and each rank spawns its own four-worker pool, so np=2 is eight workers and np=4 sixteen fighting over four physical cores plus hyperthreading. Oversubscription tax real but secondary — even one thread per rank cannot win, because the dominant stage is replicated either way. Caveat: threads also change how much closure/flux work spreads across slabs, so absolute times across thread counts are not a pure scaling statement; ratios are the signal.

Reproduce:

```sh
cargo build --release -p nufor-cli
export PATH=/usr/lib64/openmpi/bin:$PATH
export LD_LIBRARY_PATH=/usr/lib64/openmpi/lib:${LD_LIBRARY_PATH:-}
# case.toml is engine_case() from crates/nufor-cli/tests/mpi_cli_engine_cut.rs, verbatim except max_steps = 60.
./target/release/nufor run case.toml
mpirun --allow-run-as-root --oversubscribe -np 1 target/release/nufor run case.toml
mpirun --allow-run-as-root --oversubscribe -np 2 target/release/nufor run case.toml
mpirun --allow-run-as-root --oversubscribe -np 4 target/release/nufor run case.toml
```

Environment caveats before trusting your own numbers: the loader needs `LD_LIBRARY_PATH=/usr/lib64/openmpi/lib` explicitly (release binary links `libmpi_mpifh.so.40`, `libmpi.so.40`, `libopen-pal.so.80` from the distro runtime dir, not on default search path; without the export every rank dies at load time). The gate test finds the same dirs by probe (`mpi_lib_dir`) and injects them itself, hiding the requirement from bare `cargo test`; hand-rolled mpirun gets no such help. Turbo/thermal state matters less than contention: the 35 W i7-7700T throttles under sustained all-core load, so cold single-rank and hot np=4 runs are not at identical clock budgets — one more reason for per-config repeats and tight spread filters rather than trusting any single launch. Elevated scheduling priority is the one deliberate intervention; everything else is measured under whatever runs, then filtered.