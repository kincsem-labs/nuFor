---
title: "Diagnosis: engine-cycle cut-cell cases under mpirun (rank-invariant fallback)"
---

Scope: MPI multi-rank for combustion-class body cases (chamber-throat cut, eos=combustion), extending PR #24's windowed-slab lane. 2026-12-17, branch `engine-cut-mpi` (base fe6fe77). Stacks conceptually on #24, no code dep. Follow-up corrections kept as part of record.

## What was found

1. **Serial cut+chem exists, deterministic.** `cutcell_combustion::advance2d_combustion_axi_cut_rk2` (main.rs, `wall_representation="cut"`). 2× np=1 wall-regen (50 steps) → byte-identical VTK (sha256 332cfcd…) + same `wall-duty.csv`. Planar species kernel rejects Park5/Combustion (`gamma_of` → InvalidArgs) → axi kernel sole live path.
2. **Defect: zero MPI dispatch in axiym runner.** All ranks ran full serial march, raced on shared outputs (np=2: 69.3 s vs 35.3 s ≈ 2× dup; both wrote same `.vtk`, no notice). Rank-invariance was luck (duplicate compute), not construction; output race = real corruption vector.
3. **#24's window unsound here** (corrected below): #24 needs bounded stencil reach (4-col halo = all contamination). Axiym cut kernel's SRD pooling reach is placement-dependent (not flow-data-dependent) → no fixed halo contains every placement. Same class that caused #24 to reject planar viscous (drift 3.1e-11 at np≥2 → serial fallback). The serial fallback was correct at the time (the error is not hidden).

## What ships (v1)

v1 ships non-root guard (planar pattern): non-root exits after `mpi_shutdown()`; rank 0 prints fallback notice + marches serial. Gate `mpi_cli_engine_cut.rs` @ np=1..4: notice ×1/rank-count, no `[mpi cut]` marker, restart bytes = serial (one writer, one kernel). Verified: np=1 byte-identical; np=2 RC=0, sha256 32c1f167… = serial; clippy/fmt clean.

## Follow-up (same day, `worker/trawler/engine-cut-lane`): both prerequisites fell; the lane shipped

Two claims too strong; corrections unlocked the lane. Supersedes v1 fallback contract.

### Correction 1: pool reach is placement-dependent, not flow-data-dependent

SRD ring walk reads static `cut.vol` only; membership = geometry placement, never flow state. Campaign: `tests/engine_pool_reach.rs`, 9 placements, committed geom (110×40, H2O2/Li2004, μ=6e-5):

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

Reach 1-9 cells, finite (edge saturation; overshoot ≤1 ring past target, worst 8.93×). Route A (halo widening) rejected: problem is VARIANCE not unboundedness. Static-membership + replicated walk needs no containment.

### Correction 2: species planes already had collectives

`gather_fields_mpi` gathers any nf plane-major field (same decomp as conserved); `mpi_bcast_field` broadcasts any f64. Zero new Fortran; prerequisite dissolved into existing generics.

### What shipped: replication + split-merge (#24's method, extended)

Every rank holds full state + species; one kernel splits:

1. **HALF A** (windowed): flux + increments on owned slab + 5-col halo (#24's 4 + 1 margin), via SAME stage functions serial calls, on width copies → bit-identity by construction.
2. **MERGE 1**: increment strips → `gather_fields_mpi` → `mpi_bcast_field`; no arithmetic on wire.
3. **FULL TAIL** (replicated, zero comm): SRD pool/positivity/wall/scaffold on merged full state, serial stages. Identical inputs → identical outputs by induction; no halo needed (walk never communicates). Neutralizes variance.
4. **HALF B** (windowed): aperture-weighted species on post-tail slices, riding HALF A's immutable mass fluxes; species strips merge via same collectives.
5. rk2 wrapper mirrors serial (clone/kernel×2/avg/dt probe/chem substep); full-state identical by induction; stop decisions agree.

Shared impl of every bounded stage (`c6e01df`): drift structurally impossible. Gate @ committed geom, OpenMPI 5.0.2: np=1 sha256 stable (`e1f6e821…`); np=2 notice-free, marker `axisymmetric-mpi-cut`; np=2..4 restart BYTE-IDENTICAL (gate `engine_cut_merges_…serial_bytes`); tests/clippy/fmt clean. Uncovered: curvilinear axiym (non-root guard, no gate); Park5/2T/SA cuts keep #24 rejections; non-Li2004 falls back to serial.

## Perf follow-up (release build): net-negative at every rank count; chemistry pays

Fixture: gate's (chamber-throat, 110×40, H2O2/Li2004, μ=6e-5, T=4, CFL=0.3, Q1D seed), release, OpenMPI 5.0.9, 8-core i7-7700T. 60 steps/run (gate's 12 too short); ≥3 clean samples each. Restart sha256 `5cebd470…` identical across all configs (single computation, diff ranks).

Contention: box runs wine game-test (5-6 cores, ~3 min cycle). Early round hit contention (+33%) → thrown. Gate before each run: ext CPU burn, MemAvail ≥6 GiB, idle swap. Post-run: integrated burn score; contaminated runs discarded (never averaged). Spread <9% filtered; elevated prio on bench.

| config | steps | march wall, median | spread | speedup vs np=1 | efficiency |
|---|---|---|---|---|---|
| plain binary (serial) | 60 | 29.4 s | 8.6% | -- | -- |
| mpirun -np 1 | 60 | 28.2 s | 5.0% | 1.00 | -- |
| mpirun -np 2 | 60 | 47.6 s | 4.6% | 0.59 | 0.30 |
| mpirun -np 4 | 60 | 94.0 s | 3.4% | 0.30 | 0.075 |

Efficiency = t(np=1)/t(np)/ranks. Baseline (plain serial) changes nothing (np=1 inside serial band). Wall = solver-reported (parse/output excl; +1-3 s process launch). Per-rank CPU ≈ equal (np=2 ~137 s, np=4 ~148 s) = replicated work. Total CPU ∝ ranks: 93/274/597 core-s @ 1/2/4. Wire cheap; duplication = cost. Extra ranks re-run every full-state stage; nothing divides.

Verdict: net-negative even in release. np=2 ~1.6×, np=4 ~3.2× (eff 0.31/0.078). Cause: 9-sp chem (~78-85% of step, A/B below) replicated every rank, required for bit-parity. Lane earns keep as correctness (byte-identical restarts), not speed. Win needs different chem decomposition, not halo tuning.

Chem A/B (`chemistry_substep9`, others fixed, 20 steps, no-contention window):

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

Architecture prediction confirmed: chem over replicated full state multiplies w/ ranks (off → np=2 = np=1 cost; on → ~2× minus windowed savings). Threads oversubscribe (fixture T=4 × np=2 = 8 workers on 4 cores); tax secondary (even T=1/rank loses; chem replicated regardless). Ratios > absolute times across thread settings.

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

Caveats: loader needs explicit `LD_LIBRARY_PATH=/usr/lib64/openmpi/lib` (gate probes + injects via `mpi_lib_dir`, hiding this from `cargo test`; hand-rolled mpirun doesn't). Turbo throttle (35 W TDP) shifts clocks across configs → repeats + spread filter essential. Elevated prio = only deliberate intervention; else measure-as-is + filter.