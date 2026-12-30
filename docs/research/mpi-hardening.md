---
title: "MPI hardening: audit, baseline scaling, planar combustion routing fix"
---

Scope: audit-first MPI parallel-core hardening. Measure the lanes that march under `mpirun` and rank the actionable items. Fix only what the measurements justify within a bounded budget. Base d8ef0f3, 2026-12-25, branch `worker/meridian/mpi-hardening`. Receipts in `cases/mpi-hardening/receipts/` (SOURCES.md5 there).

## The correctness bug the audit found

**Planar combustion under mpirun ran the annular-only Fortran core.** The nine-species combustion kernel (`fortran/api/nuforcombmpi.f90`) is annular by construction: its conservative update r-weights the radial flux by the face radii and carries the p/rc geometric source. The dispatcher in `run_case_2d` gated the combustion lane on mechanism (li2004-h2), viscosity and body, but never on the geometry. Every `euler_2d` combustion case, planar included, was claimed by the MPI lane.

Measured on cases/ramjet-duct (120x16, li2004-h2, 20 steps, uniform inflow rho=0.05807 / p=22417 Pa / T=1200 K, a case whose exact answer is "nothing moves"):

| run | march wall | peak p | density | verdict |
|---|---:|---:|---|---|
| serial (reference) | 0.42 s | 2.242e4 Pa | uniform 0.05807 | exact: the inflow is the solution |
| mpirun np=1, pre-fix | 188–265 s | **5.87e8 Pa** | clamp floor 9.9e-6 | GRIP positivity guard firing at the inflow, every rank count |
| mpirun np=1, post-fix | 0.63 s | 2.242e4 Pa | uniform | byte-identical to serial |
| mpirun np=2/4, post-fix | 0.6–1.2 s | 2.242e4 Pa | uniform | byte-identical to serial (md5 in the receipt json) |

Mechanism: the planar grid's `faces_y` are y-coordinates, so the innermost face radius collapses to zero; the p/rc source runs away, density goes negative, the GRIP guard clamps it, after which the stiff chemistry consumes ~98% of the wall time (chem-off np=1: 2.7 s vs chem-on 188 s). The pre-fix numbers were re-measured independently at base d8ef0f3 in a detached worktree (`prefix-np1.log`: 265.2 s, GRIP lines, `thin: 2d` marker = the mpi-comb lane) so the receipt does not rest on the pre-fix session alone.

The bug receipt outranks the hardening, per the dispatch rule; the fix ships with it.

## The fix

`crates/nufor-cli/src/main.rs`, `run_case_2d` combustion dispatch: a discriminator on the innermost face radius (`comb_annular = g.faces_y.first().is_some_and(|r| *r > 0.0)`, the same idiom the park5 dispatch already uses at line 3268) rejects the planar shape for the MPI lane.

- non-annular: rank 0 announces ("no mpi lane serves planar combustion (the li2004 core is annular-only); falling back to the serial rank-0 march") and marches on the untouched serial rust lane; the non-root ranks stand down with `ENGINE_WORKER_EXIT` set, the #56 one-writer idiom, which also keeps them off the report html (they previously raced rank 0 there; measured `report: 2` at np=2 pre-fix on the same fall-through path)
- annular: the MPI lane is unchanged, including the existing rejections (gri30 → 2, mu>0 → 2, body → 2)

Gate: `crates/nufor-cli/tests/mpi_cli_comb_planar_guard.rs` (runs in `cargo test --workspace`, like the #56 ogrid guard). At np=2 on a tiny planar blast-seeded li2004 case:

- exit 0
- notice exactly once naming the cause; no GRIP line anywhere
- one march summary, one report
- field byte-identical to the serial field
- the serial run carries no notice (the guard is a no-op outside mpirun)

Liveness: the blast seed makes the march move the field, so the byte comparison is not trivial.

No new Fortran surface, no solver rewrite. A planar MPI combustion kernel is a research item, not a hardening item; the current state is "planar combustion is a serial march", stated as such.

## Baseline scaling receipts

Method: `tools/bench_mpi.py` (the published-scaling idiom: march `wall:` line only, every rank count incl. np=1 under mpirun so all rows take the MPI path, `NFOR_MPI=1`, 3 repeats, ranks 1/2/4/8, 320x176 station-shaped probe, final_time 0.004). Host: 8 cores, OpenMPI 5.0.2. Receipt: `receipts/scaling-body.json`.

| lane | np=1 best | np=2 | np=4 | np=8 |
|---|---:|---:|---:|---:|
| body (sphere, 547 steps) | 36.50 s | 20.06 s (1.82x) | 16.81 s (2.17x) | 22.23 s (1.64x) |

The euler/viscous/sa probes are degenerate at final_time 0.004 (uniform inflow + uniform IC is already a steady solution: the residual target is met in 1 step, so their "scaling" measures launch overhead); the body lane is the only probe with a real transient and is the one committed here. Shape matches the published station table in `numerics/parallel/mpi.md` (4 ranks ≈ half-ideal, 8 lose on 40-col slabs where the halo costs more than the march); no regression, nothing new to fix at this grid size.

Pre-fix combustion scaling for the record (chem-on, ramjet-duct 20 steps): np=1 188.5 s, np=2 72.1 s, np=4 60.5 s, np=8 51.9 s: the "speedup" was the blow-up's stiffness decaying with slab width, not parallel work; chem-off ran 2.0–2.7 s at every np, which localised the cost in the corrupted-chemistry path. Post-fix the planar case is a serial march at every np (0.4–1.2 s), rank-invariant by construction.

## Ranked findings

1. **[FIXED] planar combustion routed to the annular MPI kernel : wrong answer at every rank count, 190–470x the serial wall. Fix + gate above. Receipts: `receipts/before-np{1,2}.log`, `receipts/after-np{1,2,4,8}.log`, `receipts/combustion-bug-fields.json`.
2. **[FIXED, incidental] non-root ranks raced rank 0 onto the report html** on the planar-combustion fall-through (the generic stand-down returned without `ENGINE_WORKER_EXIT`; measured `report: 2`, duplicated `viewer:` lines at np=2). The guard's stand-down sets the flag; the gate asserts one report.
3. **[RESOLVED] every rank boots its own live viewer : observed that `watch::spawn_for_run` ran in `run_case` before the lane dispatch, so `mpirun -np N` printed N `viewer:` lines (ports 8062..8062+N-1) and N servers read the same case files. Measured lane-wide and pre-existing (park5 at np=2 showed viewer=2, independent of the PR that filed this row); output noise plus a port-sweep side effect, not a correctness defect (the march field is rank-0's). Fixed by #84 (d993fc2, "fix(cli): MPI live-viewer spawn rank-0 only"): the spawn in `run_case` is now gated on `mpi_rank().unwrap_or(0) == 0`, so only rank 0 boots the viewer under mpirun and serial runs keep it.
4. **[RESOLVED] `thin: 2d` vs `think: 2d` : observed that four MPI lanes' summary lines printed "thin" while the serial lanes printed "think" (the row originally counted five sites; four remained at resolution). The row's "nothing parses it" claim was wrong: the marker is parsed, and all three guard parsers count the `think:` form (`mpi_cli_comb_planar_guard.rs`, `mpi_cli_ogrid_guard.rs`, `mpi_cli_spray_guard.rs`), so the `thin:` lanes had drifted off the parsed majority (9 `think:` sites vs 4 `thin:`). Unified to `think:`: the four format strings (mpi comb li2004, mpi park5, mpi cut, mpi park2t) now print `think:`; guards and the nine existing `think:` sites are untouched. Historical receipts that reference `thin: 2d` (e.g. the `prefix-np1.log` description above) stay historically accurate as recorded; those lanes now print `think:`.
5. **[NOT ACTIONABLE at this budget] strong scaling plateaus at ~2x** on the station-sized grid (finding 3's table): 40-column slabs at np=8 put halo exchange above march cost, same bandwidth bound the threading page records. The cure (wider slabs / bigger grids / comm-compute overlap) is a kernel change, not hardening. The published table carries the measured numbers.

## Planar combustion cost audit (the follow-up question)

The fix above makes planar combustion correct but serial. The follow-up audit
asked what that costs and whether a planar kernel is justified: measure the
planar serial lane against the annular MPI kernel's throughput class on
equivalent work, then pick the smallest fix that pays, or none.

Method: the `tools/bench_mpi.py` idiom (march `wall:` line only, np=1 also
under mpirun with `NFOR_MPI=1` so every row takes the MPI path, 3 repeats,
`nice -19`). Two planar sizes: 120x16 (the ramjet-duct shape, blast-seeded so
the chemistry does real work, 100 steps) and 480x64 (same physics, 100
steps). The MPI throughput class was measured on the same grid shapes lifted
to `y0 = 0.02` so `faces_y[0] > 0` and the annular kernel claims them; 3
steps each because the kernel runs at seconds per step on these states.
Receipts: `receipts/planar-combustion-bench.json`, campaign log
`receipts/planar-combustion-campaign.log`, GRIP signature
`receipts/planar-combustion-ann-grip.log`.

| lane | grid | steps | wall (best) | s/step |
|---|---|---:|---:|---:|
| planar serial (rust) | 120x16 | 100 | 3.06 s | 0.031 |
| planar serial (rust) | 480x64 | 100 | 47.85 s | 0.479 |
| annular MPI kernel, np=1 | 120x16 (lifted) | 3 | 19.33 s | 6.44 |
| annular MPI kernel, np=1 | 480x64 (lifted) | 3 | 288.76 s | 96.3 |
| annular MPI kernel, np=2 | 120x16 (lifted) | 3 | 16.39 s | 5.46 |
| annular MPI kernel, np=4 | 120x16 (lifted) | 3 | 9.98 s | 3.33 |
| planar via the guard, np=2 | 120x16 | 100 | 4.45 s | 0.045 |

Repeat counts per row are in the campaign log: serial and ann-small are best
of 3; ann-large np=1 is best of 2 (the two samples spread 289/392 s, the
box picked up a neighbor's test load mid-campaign, and the verdict does not
hinge on which sample). The serial rows are the clean side: the three
480x64 repeats spread under 1% (47.85-48.25 s), so the serial numbers carry
no contamination doubt.

Three findings, all receipts above:

1. **The MPI lane is not a speedup for planar combustion; it is a 30-2000x
   slowdown.** The annular kernel marches at 6.4 s/step on the small grid and
   96 s/step on the large one, against the serial planar lane's 0.031 and
   0.479 s/step. The cost sits in the split chemistry on the Fortran side,
   not in the slab decomposition: np=2 and np=4 recover only ~1.2x and ~1.9x
   of a per-step cost that is already two orders of magnitude above serial.
   The published body-lane scaling table (1.82x/2.17x at np=2/4 on 320x176
   eqair) does not transfer to combustion states.
2. **The annular kernel is not healthy on these states either.** Every
   annular run, at every rank count, prints the GRIP positivity-guard lines
   (3 at np=1, scaling with rank count) on a lifted-y0 blast-seeded case.
   The lane's known-divergent characterization gate (mpi.md, "Species and
   combustion lanes") already records reconstruction residuals across
   discontinuities on committed cases; this is the same class showing up on
   a fresh probe. So the "throughput class" measured here is also a
   correctness question for the annular lane, independent of planar.
3. **The guard's fallback costs almost nothing.** Planar 120x16 under mpirun
   np=2 marches in 4.45 s vs 3.06 s serial for the same 100 steps: the
   stand-down ranks and the launcher overhead add ~1.4 s of constant, and
   the march itself is rank-invariant. There is no per-step tax to remove.

**Verdict: no-fix-with-gate.** No planar Fortran kernel, metric switch,
or parallelized rust lane is justified at current case sizes. Options
(a) and (b) would build new Fortran surface to serve a lane whose Fortran
counterpart is both slower and, on fresh probes, guard-tripping; option (c)
(parallelize the serial rust planar march) has no headroom to recover: the
serial lane already marches 100 steps of 480x64 in 48 s, and the in-repo
planar combustion cases (ramjet-duct 120x16) finish in seconds. The product
shape for the MPI combustion lane is annular-only, stated by the
guard and gated by `mpi_cli_comb_planar_guard.rs`. A planar MPI combustion
kernel re-enters scope only if a committed planar case grows to a size where
the serial march is measured to hurt, with the annular lane's chemistry cost
and GRIP behaviour resolved first.

## What was not done, and why

- No planar MPI combustion kernel: measured and rejected above (the annular kernel's per-step cost on combustion states is 30-2000x the serial planar lane, and no committed planar case is close to a size where serial hurts); also new Fortran surface outside a hardening budget, with no annular-combustion case in-repo to regress against.
- No annular-combustion regression case: the lane's CI oracle is the axi serial march (`advance2d_combustion_axi_rk2`); adding a committed annular case is a commissioned rung of its own.
- Viewer spawn gating (finding 3) and the thin/think marker (finding 4): recorded, not shipped at the time; both are now closed. Viewer spawn is gated rank-0 via #84 (d993fc2), and the marker was unified to `think:` by 711cfdc6, this branch's lead commit.
- The pre-fix blow-up's 588x peak-pressure figure quoted in earlier audit notes was superseded by the direct field readout in `combustion-bug-fields.json` (5.87e8 Pa vs 2.24e4 Pa at 20 steps); the earlier figure came from a different step count and is not cited here.

## Verification

`cargo fmt --check`, `cargo clippy --workspace --all-targets -- -D warnings`, `cargo test --workspace` (725 passed, 0 failed, 49 ignored; the new gate included) all green at head. Existing MPI gates re-run at head: `park5_restart_gate`, `mpi_cli_ogrid_guard`, `mpi_cli_comb_planar_guard` pass.

## Spray lane under mpirun: single-rank is the product shape

The Lagrangian spray leg (`[physics.spray]`, `crates/nufor-cli/src/spray_wiring.rs`)
refuses the replicated all-rank march under `mpirun` and falls to the
rank-0 serial writer. This section records why that is the correct product
shape and not a gap to close, with the measurement that justifies it.

**Why spray cannot ride the MPI lane today.** The spray case is `euler_axi` +
combustion eos, a closed slip-wall chamber with no cut wall. The li2004
fortran combustion core (`nuforcombmpi.f90`) is annular-only and serves the
PLANAR lane (`run_case_2d`), not the axisymmetric runner (`run_case_axi`).
The axisymmetric lane's only all-rank MPI path is the windowed cut-cell lane,
which requires `wall_representation = "cut"`; the spray chamber never
qualifies. So even with the spray guard lifted, a non-cut spray case falls to
the SAME rank-0 fallback through the `engine_mpi` non-cut branch. The
spray guard (`run_case_axi`, the `!spray_serial` term) is an announcer, not
the mechanism: it names the single-writer cause instead of the generic
"no mpi lane serves this axisymmetric class" line.

The parcels themselves are also single-writer serial state: the lattice,
their per-step evaporation against the gas cell they sit in, and the deposit
are one rank's work. A parallel spray would need parcel-to-rank affinity
(a cell-ownership scheme the gas march does not carry) and a parallel gas
march for the axisymmetric staircase-combustion shape. The #63 method note
(`docs/research/liquid-injection-method.md`) scopes both as "needs new code".

**Measurement: the rank count is pure launcher tax.** `tools/bench_spray_mpi.py`
(bench_mpi.py idiom: march `wall:` line only, every rank count including np=1
under mpirun with `NFOR_MPI=1` so all rows take the mpi dispatch path; the
serial reference sets neither, so it is the true serial path; 3 repeats,
`nice -19`; per-run external busy-core score). Two case sizes: the committed
12x12 closed chamber (29929 parcels, 600 steps) and a larger 24x24 probe
(119716 parcels, same physics, 600 steps). Receipts in
`cases/liquid-injection/engine-injection-cli/receipts/spray-np-*.json`.

| case | np=1 best | np=2 | np=4 | np=8 | field == serial |
|---|---:|---:|---:|---:|---|
| 12x12 serial (reference) | 10.04 s | - | - | - | - |
| 12x12 mpirun | 10.08 s (0.996x) | 10.31 s (0.974x) | 10.76 s (0.933x) | 11.52 s (0.871x) | byte-identical, all ranks |
| 24x24 serial (reference) | 40.30 s | - | - | - | - |
| 24x24 mpirun | 40.58 s (0.993x) | 41.53 s (0.970x) | 43.91 s (0.918x) | 47.09 s (0.856x) | byte-identical, all ranks |

The marched vtk field is byte-identical across every rank count at both case
sizes (md5 `d1af6755...` at 12x12, `94a94882...` at 24x24, carried in the
receipts). The speedup is ~1.0 and DEGRADES with rank count: np=8 is slower
than np=1 at both sizes. This is the launcher's stand-down and finalize tax,
not parallel work: the single writer marches the untouched serial kernel at
every rank count, so the only thing a higher rank count adds is the cost of
spinning up and tearing down the extra ranks. There is no per-step tax to
remove and no parallel speedup to recover.

**The guard is an announcer, not the mechanism.** A negative control removed
the `!spray_serial` term from the `engine_mpi` discriminator and re-marched at
np=2: the spray case STILL fell to the rank-0 fallback (the generic "no mpi
lane serves this axisymmetric class" notice), the field was STILL byte-identical
to serial. Removing the spray-specific guard does not parallelize spray; it
only loses the single-writer cause from the notice. The guard is documentation
that fires at runtime, not the barrier that keeps spray single-rank.

**Gate.** `crates/nufor-cli/tests/mpi_cli_spray_guard.rs` pins the contract at
np=2 on a tiny closed-chamber spray case: exit 0, the spray fallback notice
appears exactly once and names the single-writer cause, no GRIP line (the
annular kernel never ran), one march summary, one report, and the np field is
bitwise equal to the serial field. The serial run carries no notice (the guard
is a no-op outside mpirun). Two negative controls verified to fire: removing
the `!spray_serial` term makes the notice generic (the cause-token assertion
fails); removing the `ENGINE_WORKER_EXIT` stand-down makes non-root ranks race
rank 0 onto the report html (the one-report assertion fails). Both restores
re-green the gate.

**Verdict: single-rank spray is the product shape for now, stated by
the guard and gated by `mpi_cli_spray_guard.rs`.** A parallel spray lane
re-enters scope only when (a) a committed spray case grows to a size where
the serial march is measured to hurt, AND (b) a parcel-to-rank affinity scheme
and a parallel gas march for the axisymmetric staircase-combustion shape are
built. Neither is a hardening item; both are research rungs of their own.
