---
title: "MPI hardening: audit, baseline scaling, planar combustion routing fix"
---

Scope: audit-first MPI parallel-core hardening. Measure the lanes that march under `mpirun`, rank the actionable items, fix only what the measurements justify within a bounded budget. Base d8ef0f3, 2026-12-25, branch `worker/meridian/mpi-hardening`. Receipts in `cases/mpi-hardening/receipts/` (SOURCES.md5 there).

## The correctness bug the audit found

**Planar combustion under mpirun ran the annular-only Fortran core.** The nine-species combustion kernel (`fortran/api/nuforcombmpi.f90`) is annular by construction: its conservative update r-weights the radial flux by the face radii and carries the p/rc geometric source. The dispatcher in `run_case_2d` gated the combustion lane on mechanism (li2004-h2), viscosity and body — but never on the geometry. Every `euler_2d` combustion case, planar included, was claimed by the MPI lane.

Measured on cases/ramjet-duct (120x16, li2004-h2, 20 steps, uniform inflow rho=0.05807 / p=22417 Pa / T=1200 K — a case whose exact answer is "nothing moves"):

| run | march wall | peak p | density | verdict |
|---|---:|---:|---|---|
| serial (reference) | 0.42 s | 2.242e4 Pa | uniform 0.05807 | exact: the inflow is the solution |
| mpirun np=1, pre-fix | 188–265 s | **5.87e8 Pa** | clamp floor 9.9e-6 | GRIP positivity guard firing at the inflow, every rank count |
| mpirun np=1, post-fix | 0.63 s | 2.242e4 Pa | uniform | byte-identical to serial |
| mpirun np=2/4, post-fix | 0.6–1.2 s | 2.242e4 Pa | uniform | byte-identical to serial (md5 in the receipt json) |

Mechanism: the planar grid's `faces_y` are y-coordinates, so the innermost face radius collapses to zero; the p/rc source runs away, density goes negative, the GRIP guard clamps it, and the stiff chemistry then eats ~98% of the wall (chem-off np=1: 2.7 s vs chem-on 188 s). The pre-fix numbers were re-measured independently at base d8ef0f3 in a detached worktree (`prefix-np1.log`: 265.2 s, GRIP lines, `thin: 2d` marker = the mpi-comb lane) so the receipt does not rest on the pre-fix session alone.

The bug receipt outranks the hardening, per the dispatch rule; the fix ships with it.

## The fix

`crates/nufor-cli/src/main.rs`, `run_case_2d` combustion dispatch: a discriminator on the innermost face radius (`comb_annular = g.faces_y.first().is_some_and(|r| *r > 0.0)`, the same idiom the park5 dispatch already uses at line 3268) refuses the planar shape for the MPI lane. Non-annular: rank 0 announces ("no mpi lane serves planar combustion (the li2004 core is annular-only); falling back to the serial rank-0 march") and marches on the untouched serial rust lane; the non-root ranks stand down with `ENGINE_WORKER_EXIT` set — the #56 one-writer idiom, which also keeps them off the report html (they previously raced rank 0 there; measured `report: 2` at np=2 pre-fix on the same fall-through path). Annular shapes keep the MPI lane unchanged, including the existing refusals (gri30 → 2, mu>0 → 2, body → 2).

Gate: `crates/nufor-cli/tests/mpi_cli_comb_planar_guard.rs` (runs in `cargo test --workspace`, like the #56 ogrid guard). At np=2 on a tiny planar blast-seeded li2004 case: exit 0, notice exactly once naming the cause, no GRIP line anywhere, one march summary, one report, field byte-identical to the serial field, and the serial run carries no notice (the guard is a no-op outside mpirun). Liveness: the blast seed makes the march move the field, so the byte comparison is not trivial.

No new Fortran surface, no solver rewrite. A planar MPI combustion kernel is a research item, not a hardening item; the honest state today is "planar combustion is a serial march", now stated loudly instead of answered wrong.

## Baseline scaling receipts

Method: `tools/bench_mpi.py` (the published-scaling idiom — march `wall:` line only, every rank count incl. np=1 under mpirun so all rows take the MPI path, `NFOR_MPI=1`, 3 repeats, ranks 1/2/4/8, 320x176 station-shaped probe, final_time 0.004). Host: 8 cores, OpenMPI 5.0.2. Receipt: `receipts/scaling-body.json`.

| lane | np=1 best | np=2 | np=4 | np=8 |
|---|---:|---:|---:|---:|
| body (sphere, 547 steps) | 36.50 s | 20.06 s (1.82x) | 16.81 s (2.17x) | 22.23 s (1.64x) |

The euler/viscous/sa probes are degenerate at final_time 0.004 (uniform inflow + uniform IC is already a steady solution: the residual target is met in 1 step, so their "scaling" measures launch overhead); the body lane is the only probe with a real transient and is the one committed here. Shape matches the published station table in `numerics/parallel/mpi.md` (4 ranks ≈ half-ideal, 8 lose on 40-col slabs where the halo costs more than the march) — no regression, nothing new to fix at this grid size.

Pre-fix combustion scaling for the record (chem-on, ramjet-duct 20 steps): np=1 188.5 s, np=2 72.1 s, np=4 60.5 s, np=8 51.9 s — the "speedup" was the blow-up's stiffness decaying with slab width, not parallel work; chem-off ran 2.0–2.7 s at every np, which localised the cost in the corrupted-chemistry path. Post-fix the planar case is a serial march at every np (0.4–1.2 s), rank-invariant by construction.

## Ranked findings

1. **[FIXED] planar combustion routed to the annular MPI kernel** — wrong answer at every rank count, 190–470x the serial wall. Fix + gate above. Receipts: `receipts/before-np{1,2}.log`, `receipts/after-np{1,2,4,8}.log`, `receipts/combustion-bug-fields.json`.
2. **[FIXED, incidental] non-root ranks raced rank 0 onto the report html** on the planar-combustion fall-through (the generic stand-down returned without `ENGINE_WORKER_EXIT`; measured `report: 2`, duplicated `viewer:` lines at np=2). The guard's stand-down sets the flag; the gate asserts one report.
3. **[OPEN, out of scope] every rank boots its own live viewer** — `watch::spawn_for_run` runs in `run_case` before the lane dispatch, so `mpirun -np N` prints N `viewer:` lines (ports 8062..8062+N-1) and N servers read the same case files. Measured lane-wide and pre-existing (park5 at np=2 shows viewer=2, independent of this PR); it is output noise plus a port-sweep side effect, not a correctness defect (the march field is rank-0's). Ranked above the rest of the open items because it touches every MPI run; fix = spawn under the same writer gate, one line's worth of plumbing, but it changes behaviour on lanes this PR does not own, so it waits for a lane-wide pass.
4. **[OPEN, cosmetic] `thin: 2d` vs `think: 2d`** — the MPI lanes' summary lines print "thin" (five sites in main.rs), the serial lanes print "think". Pre-existing, nothing parses it, no action; noted so a future grep for the marker is not confused.
5. **[NOT ACTIONABLE at this budget] strong scaling plateaus at ~2x** on the station-sized grid (finding 3's table): 40-column slabs at np=8 put halo exchange above march cost, same bandwidth bound the threading page records. The cure (wider slabs / bigger grids / comm-compute overlap) is a kernel change, not hardening. The published table already carries the honest numbers.

## What was not done, and why

- No planar MPI combustion kernel: new Fortran surface, outside a hardening budget, and no annular-combustion case exists in-repo to regress against.
- No annular-combustion regression case: the lane's CI oracle is the axi serial march (`advance2d_combustion_axi_rk2`); adding a committed annular case is a commissioned rung of its own.
- Viewer spawn gating (finding 3) and the thin/think marker (finding 4): recorded, not shipped.
- The pre-fix blow-up's 588x peak-pressure figure quoted in earlier audit notes was superseded by the direct field readout in `combustion-bug-fields.json` (5.87e8 Pa vs 2.24e4 Pa at 20 steps); the earlier figure came from a different step count and is not cited here.

## Verification

`cargo fmt --check`, `cargo clippy --workspace --all-targets -- -D warnings`, `cargo test --workspace` (725 passed, 0 failed, 49 ignored; the new gate included) all green at head. Existing MPI gates re-run at head: `park5_restart_gate`, `mpi_cli_ogrid_guard`, `mpi_cli_comb_planar_guard` pass.
