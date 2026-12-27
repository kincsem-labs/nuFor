# engine-injection-cli case provenance

## Method anchors

- Design and binding authority: `docs/research/liquid-injection-method.md`
  (PR #63, merged), section "Gate design / composed engine-injection case".
  The note scopes the composed case as droplets injecting into a combustion
  chamber, with gates on droplet burn-out and the chamber response re-derived
  from the marched receipts, plus negative controls that bite. The note's
  verdict table binds the MPI scope: parcel tracking and cell ownership under
  MPI is "needs new code"; drag momentum is an open gap.
- Predecessor: `cases/liquid-injection/engine-injection/` (PR #67, merged)
  shipped the same composed case on the core example binary
  (`crates/nufor-core/examples/engine_injection_gate.rs`), with the deviation
  that the binary carried the case settings as compile-time constants and the
  CLI had no droplet leg at all.
- This case closes that deviation: the legs are marched by the `nufor run`
  CLI through the Lagrangian spray wiring
  (`crates/nufor-cli/src/spray_wiring.rs`, branch
  `worker/requiem/spray-cli-wiring`), reading real `case.toml` files. The
  #63 note's "CLI-side coupling loop = possible today" verdict is what this
  lane implemented.

## What the case is

| key | value | role |
|---|---|---|
| geometry | 12x12 axisymmetric, 3x3 cm, uniform | a bounded chamber (#67 precedent) |
| walls | slip walls on every face | CLOSED chamber: the deposit is the only source/sink |
| gas | rho 10 kg/m3, T 1300 K (stated), O2 0.23 + N2 0.77 fill | hot oxidizer, no initial fuel |
| droplets | 29929 parcels (173x173 lattice), d0 = 2.0e-5 m, seeded at 20 m/s along +x | a uniform fuel load with a real velocity deficit |
| gas viscosity | 3.5e-5 Pa s (stated constant) | the drag closure's mu_g |
| fuel | rho_l 800, L 4.0e5 J/kg, cp_l 2400 | representative light fuel (#67 values) |
| vapor species | H2 (the mechanism's fuel) | burns through the Li2004 9-species chemistry |
| march | 600 steps (max_steps), cfl 0.4 | all droplets burn out in the window |

The legs, each a full case file in this directory:

| leg | file | knob varied |
|---|---|---|
| inject | case-inject.toml | mode = "inject", chemistry = "on" (full coupling) |
| no-inject | case-no-inject.toml | no `[physics.spray]` block at all (baseline) |
| inert | case-inert.toml | mode = "inert" (droplets, no evaporation, momentum-only coupling) |
| chem-off | case-chem-off.toml | mode = "inject", chemistry = "off" (deposit, no burn) |
| off | case-off.toml | mode = "off" (block present, no parcels) |

Each marching leg's receipt is committed under `receipts/` (the no-inject leg
carries no spray block, so the CLI writes it no receipt; its baseline role is
carried by the `off` leg, which IS bit-identical to no-spray by construction —
zero parcels).

## The identities the gate re-derives

All identities are re-derived from the committed receipts and vtk fields by
`gates.py`, on the standard library alone:

| identity | re-derivation | measured |
|---|---|---|
| burn-out | vapor = injected liquid - remaining liquid | rel 1.0e-12, remaining exactly 0 |
| momentum closure | per marching leg: gas momentum gain + parcel momentum change = 0; gas measured == gas deposited | worst rel 6.8e-10 (band 1e-6) |
| channel live | inject/inert/chem-off gas momentum x all nonzero | see receipts |
| momentum-only inert | inert total_vapor == 0 but gas momentum nonzero | exact zero vapor, nonzero momentum |
| off baseline | off rides zero parcels, every momentum audit field exactly zero, marched vtk == the pre-coupling commit's field | exact zero; md5 6ea7297a... |
| chemistry burns | inject y_h2o 8.995e-4 > 0; chem-off y_h2o == 0 | exact zero |
| chemistry isolated | chem-off deposits (vapor == inject's, y_h2 2.61e-4 > 0) but burns none | exact zero water |
| vapor species | inject mean_y_vapor == mean_y_h2 | rel 0 |
| case agreement | every leg's case file == its receipt's params block | exact |

## The momentum channel: composed, with a closure audit

The #63 verdict table originally bound momentum (drag) as an open gap: the
deposit loop touched rho/e/y only. The two-way coupling lane (branch
`worker/requiem/spray-coupling`) closed it:

- each parcel reads the gas velocity of its cell and feels Schiller-Naumann
  drag (Stokes creeping-flow branch below Re = 1e-6), the impulse capped so
  the explicit Euler step never overshoots the gas velocity;
- the gas receives the equal-and-opposite impulse through the per-cell
  momentum source rates (`SpraySources::momentum_x_rate` /
  `momentum_y_rate`, applied to mx/my by `apply_spray_sources`);
- the evaporating vapor leaves at the parcel's post-drag velocity and
  carries its momentum with it, so per parcel per step the parcel-side and
  gas-side momentum changes are equal and opposite by construction;
- parcels advect at their own velocity, position clamped to the domain.

The audit rides in every marching leg's receipt: `parcel_momentum_*` (the
parcel side), `gas_spray_momentum_*` (the gas side, MEASURED as the per-step
change of the state's momentum slots across the deposit), and
`gas_spray_momentum_deposited_*` (the per-cell rates' claim). The gate
re-derives both identities: measured == deposited, and measured + parcel ==
0. The gas side is measured as the per-cell snapshot difference of the
momentum slots across the deposit (a global-sum difference would bury the
tiny y-component deposit under the sums' own cancellation noise). The worst
measured residual over the three marching legs is 6.8e-10 relative on the x
(drag) component; the band is 1e-6, three orders above the measured worst,
set from the round-off scale and not tuned to the number (the measured
values are in the receipts and the table above). The gate scales the band
with the leg's drag magnitude: the y component of these cases carries only
the closure's own round-off (the chamber is symmetric in y, the seeded
velocity is along x), and a per-component relative band on a near-zero
signal would be meaningless.

The inert leg is no longer bitwise equal to the off leg: with the seeded
injection velocity it couples momentum with zero evaporation
(`total_vapor_kg` exactly 0, gas momentum nonzero) — the #63 note's
"momentum-only coupling" line, made real. The off leg (zero parcels) keeps
the no-coupling property: every audit field exactly zero and its marched vtk
field byte-identical to the pre-coupling commit's field (md5
6ea7297ae6de6fde24dfd2323ab23d07, carried in the receipt as
`no_coupling_field_md5`), which is the receipt that the zero-parcel path did
not drift when the coupling shipped.

Honest limits, stated plainly:

- the drag work (the kinetic-energy exchange between parcel and gas) is NOT
  composed into the gas energy: the wake heating a real drag force deposits
  is not modelled. The bound: the parcels' total kinetic energy at the
  seeded 20 m/s is 0.5 * 1.0e-7 kg * 400 m2/s2 = 2.0e-5 J against the
  chamber's ~1.1e3 J of internal energy, so the unmodelled heating is
  bounded by ~2e-5 J (2e-8 relative), and the momentum audit is unaffected.
- the gas viscosity is a stated constant (3.5e-5 Pa s, hot O2/N2
  Sutherland order), not a marched transport property: the lane carries no
  gas transport model.
- the parcels' position is clamped to the domain, so a parcel reaching a
  wall keeps its edge cell instead of reflecting or leaving the grid.
- the drag closure is the isolated-sphere correlation; parcel-shaded
  interaction inside a dense lattice is out of a dilute point-particle lane
  (the #63 note's stated limit).

## MPI scope, stated plainly

The spray leg is serial single-writer state: the parcels, their accounting
and the deposit are one rank's work. Under mpirun a spray case refuses the
replicated all-rank cut march (every rank would race the same serial carrier)
and falls to the loud rank-0 fallback, the one serial writer the existing
guard leaves standing; the non-root ranks stand down without touching a file
(the report-writer guard the engine lane already carries, now also on the
spray fallback). A spray case without mpirun (the composed gates' shape)
never reaches the mpirun branch. Verified: `mpirun -np 2 nufor run
case-off.toml` prints the refusal once, writes one field, one report.

**The guard is an announcer, not the mechanism.** Removing the spray guard's
`!spray_serial` term does NOT parallelize spray: at np=2 the case still falls
to the rank-0 fallback through the `engine_mpi` non-cut branch, printing the
generic "no mpi lane serves this axisymmetric class" notice instead of the
spray cause, and the field stays byte-identical to serial. The spray case
(`euler_axi` + combustion eos, closed slip-wall chamber, no cut wall) can
never reach the axisymmetric lane's only all-rank MPI path — the windowed
cut-cell lane, which requires `wall_representation = "cut"` — so there is no
parallel gas march for spray to ride today. Lifting the guard would only lose
the single-writer cause from the notice.

**np-scaling measurement** (`tools/bench_spray_mpi.py`, bench_mpi.py idiom:
march `wall:` line only, every rank count including np=1 under mpirun with
`NFOR_MPI=1` so all rows take the mpi path; the serial reference sets neither,
so it is the true serial path; 3 repeats, `nice -19`; per-run external
busy-core score). Two case sizes: the committed 12x12 closed chamber
(29929 parcels, 600 steps) and a larger 24x24 probe (119716 parcels, same
physics, 600 steps). The receipt `spray-np-*.json` carries every row.

| case | np=1 best | np=2 | np=4 | np=8 | field == serial |
|---|---:|---:|---:|---:|---|
| 12x12 serial (reference) | 10.04 s | - | - | - | - |
| 12x12 mpirun | 10.08 s (0.996x) | 10.31 s (0.974x) | 10.76 s (0.933x) | 11.52 s (0.871x) | byte-identical, all ranks |
| 24x24 serial (reference) | 40.30 s | - | - | - | - |
| 24x24 mpirun | 40.58 s (0.993x) | 41.53 s (0.970x) | 43.91 s (0.918x) | 47.09 s (0.856x) | byte-identical, all ranks |

The marched vtk field is byte-identical across every rank count at both case
sizes (md5 `d1af6755...` at 12x12, `94a94882...` at 24x24, carried in the
receipts). The speedup is ~1.0 and degrades with rank count: np=8 is slower
than np=1 at both sizes. That is the launcher's stand-down and finalize tax,
not parallel work — the single writer marches the untouched serial kernel at
every rank count, so a higher rank count only adds spin-up/tear-down cost.
There is no per-step tax to remove and no parallel speedup to recover at
current case sizes.

Verdict: **single-rank spray is the product shape for now**, stated loudly
by the guard (`mpi_cli_spray_guard.rs` pins it at np=2) and measured above.
A parallel spray lane re-enters scope only when a committed spray case grows
to a size where the serial march is measured to hurt, and a parcel-to-rank
affinity scheme plus a parallel gas march for the axisymmetric
staircase-combustion shape are built — both research rungs, not hardening.

## Deviation log

1. **Closed chamber, not the full chamber-throat.** The brief's design settled
   on the composed case over the chamber-throat mesh with a closed slip-wall
   chamber. The full chamber-throat march with a 30k-parcel spray leg is
   unaffordable per leg on this box; the #67 precedent (bounded chamber,
   cheaper honest subset, compute reported) is what ships. The closed chamber
   is not a convenience: it is what makes the identities close exactly,
   because the gas march conserves mass and energy in a closed domain and the
   deposit is the only source/sink.

2. **The CLI inject leg burns; the #67 gate's energy identity is not claimed
   on it. CLOSED AS BOUNDED (two-way coupling lane).** The momentum
   closure lane does not change this row's verdict: the two-leg energy
   closure stays unclaimed, because the inject leg's marched field still
   diverges from the frozen legs the moment chemistry burns the vapor. What
   the coupling lane adds in its place is the row's honest replacement: the
   per-leg momentum closure audit (the gas's measured momentum gain against
   the parcels' momentum change, integrated per leg, receipts carrying all
   three audit legs) plus the bounded drag-work statement (the unmodelled
   wake heating is bounded by the parcels' own kinetic energy, 2e-5 J
   against ~1.1e3 J, 2e-8 relative — see the momentum section's limits).
   The evaporative-cooling statement still rides the chem-off leg's deposit
   evidence, not a two-leg energy difference.

3. **The no-inject leg writes no receipt.** The CLI writes a spray receipt
   only when the case carries a `[physics.spray]` block; the no-inject leg is
   defined by carrying none. Its baseline role is therefore carried by the
   `off` leg (block present, mode off), which is bit-identical to no-spray by
   construction: the leg's step is a no-op on the gas state with zero parcels.

4. **The lattice seeding differs from #67's example binary in one place.**
   The CLI leg seeds its lattice over the full grid extent
   (`g.xmin + (a + 0.5) * lx / n_col`), the example binary over `[0, lx)`.
   On these cases (xmin = ymin = 0) the two are the same lattice to the bit;
   the CLI form is the general one.

5. **Restart limitation, stated plainly.** Parcels are seeded from the
   initial condition and do not survive a restart file. A spray case that
   restarts re-seeds its lattice; the receipts of chained legs then describe
   the re-seeded carriers, not the original ones.

6. **The coupling lane's momentum-only receipt needed a seeded injection
   velocity.** A quiescent uniform chamber with parcels seeded at rest has
   zero relative velocity, hence zero drag, and the inert leg would stay
   bitwise equal to the off leg for a trivial reason. The case block gained
   `injection_velocity_m_s = 20.0` (seeded along +x): the lattice rides a
   real velocity deficit against the gas, so the drag channel is exercised
   and the inert leg's divergence from `off` is a coupling receipt, not a
   seeding artifact. The field starts at rest (`u = 0.0`), so the chamber
   still begins quiescent; the parcels are the moving part.

7. **The gas viscosity is a case constant, not a transported property.**
   The drag closure needs mu_g and the lane carries no gas transport model,
   so the case states it (3.5e-5 Pa s, hot O2/N2 Sutherland order at the
   1300 K fill). A marched-viscosity lane would replace the constant with
   the cell's own state; that is future work, not a claim of this receipt.

8. **Parcels clamp at the domain edge instead of reflecting.** The seeded
   lattice advects at up to 20 m/s and the march window is short, so no
   parcel reaches a wall in these cases; the clamp is the stated guard for
   longer windows, and a reflecting or sub-cell wall model is future work.

## Reproducibility

`receipts/SOURCES.md5` carries the md5 of every committed artifact, and the
gate verifies the manifest first. The receipts were produced by
`nufor run case-<leg>.toml` (release build, toolchain Rust 1.100.0, nice -19,
`LD_LIBRARY_PATH=/usr/lib64/openmpi/lib` for the binary's openmpi linkage —
the box's standing quirk). The off leg's marched field carries the
pre-coupling commit's md5 (6ea7297ae6de6fde24dfd2323ab23d07) in its receipt
(`no_coupling_field_md5`), and the gate verifies the fresh off leg matches
it: the zero-parcel path is bitwise unchanged by the coupling lane.

## Wall time

Each leg runs in 20-30 seconds (release build, nice -19, 600 steps, 12x12
grid, 29929 parcels): the whole five-leg set (all legs plus the manifest
check) is under two and a half minutes of compute. The box was verified idle
of other marches before launch (pgrep + systemctl --user, per the compute
discipline), and the legs ran under one systemd-run --user transient unit at
nice -19, never parented to an interactive shell.

## Negative controls (verified biting, 2026-12-26)

- inert receipt's gas_spray_momentum_x doctored -> the momentum closure FAILS.
- a leg's gas_spray_momentum_deposited doctored -> the deposited-identity check FAILS.
- off receipt's gas momentum made nonzero -> the off-baseline check FAILS.
- inject receipt's mean_y_h2o zeroed -> the chemistry-burns check FAILS.
- chem-off receipt's mean_y_h2o made nonzero -> the frozen control FAILS.
- off receipt's ridden parcel count made nonzero -> the off-mode accounting FAILS.
- a leg's case file d0 doctored -> the case-agreement check FAILS.
- CODE-level control (verified 2026-12-26): the gas-side drag reaction sign
  flipped in spray_wiring.rs (the one-line doctoring
  `deposit_momentum(&mut sources, k, vapor_x - jx, vapor_y - jy, dt)` ->
  `deposit_momentum(&mut sources, k, jx - vapor_x, jy - vapor_y, dt)`),
  release build, inert leg re-marched, gates.py re-run -> the momentum
  closure FAILS with worst residual rel 2.000e+00 (the gas side flips sign
  against the parcel side, so the pair doubles instead of cancelling) and
  the inert leg's gas momentum reads -1.948741e-06; the restore re-builds,
  re-marches the inert leg (receipt and vtk byte-identical to the committed
  artifacts, md5 01517f8a... and 525eaec7...) and the gate goes green.