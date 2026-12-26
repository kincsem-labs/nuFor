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
| droplets | 29929 parcels (173x173 lattice), d0 = 2.0e-5 m | a uniform fuel load |
| fuel | rho_l 800, L 4.0e5 J/kg, cp_l 2400 | representative light fuel (#67 values) |
| vapor species | H2 (the mechanism's fuel) | burns through the Li2004 9-species chemistry |
| march | 600 steps (max_steps), cfl 0.4 | all droplets burn out in the window |

The legs, each a full case file in this directory:

| leg | file | knob varied |
|---|---|---|
| inject | case-inject.toml | mode = "inject", chemistry = "on" (full coupling) |
| no-inject | case-no-inject.toml | no `[physics.spray]` block at all (baseline) |
| inert | case-inert.toml | mode = "inert" (droplets, no evaporation) |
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
| momentum gap | inert leg bitwise == off leg, every receipt field | exact, all 9 fields |
| momentum gap (field) | inert and off marched vtk fields byte-identical | exact, one md5 |
| off-mode accounting | off rides zero parcels, zero injected liquid | exact |
| chemistry burns | inject y_h2o 8.995e-4 > 0; chem-off y_h2o == 0 | exact zero |
| chemistry isolated | chem-off deposits (vapor == inject's, y_h2 2.61e-4 > 0) but burns none | exact zero water |
| vapor species | inject mean_y_vapor == mean_y_h2 | rel 0 |
| case agreement | every leg's case file == its receipt's params block | exact |

## The momentum channel: an honest open gap, stated plainly

The #63 verdict table binds: mass, energy and species compose onto the film
deposit-loop surface (`nufor_core::spray::apply_spray_sources`), but momentum
(drag) is not composed — the conservation update carries no momentum source.
This lane ships that verdict as-is:

- the inert leg is bitwise equal to the off leg (and both are byte-identical
  in marched field): inert droplets produce NO gas coupling at all, which is
  the receipt that the drag channel is absent;
- "momentum-only coupling, pressure response differs from evaporating"
  reduces to "no coupling" here, and the receipt says so plainly.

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
   on it.** #67's energy balance compared its inject leg against its no-inject
   leg and closed to 1.3e-9, because its inject leg's water fraction (~9e-4)
   burned at fixed total energy in the operator-split substep — the split runs
   chemistry at fixed internal energy, so combustion neither adds nor removes
   energy, and the only energy exchange was the deposit's latent heat. The
   CLI gate deliberately does NOT claim a mass-or-energy closure between the
   inject leg and the baseline: the inject leg's marched field diverges from
   the frozen legs the moment chemistry burns the vapor (a different dt
   trajectory, a different transport history), and a gate that compared those
   fields to round-off would be comparing apples to oranges. The identities
   the CLI gate claims are the ones the wiring itself proves: the burn-out
   accounting (the parcel ledger), the bitwise inert==off identity (the
   momentum-gap receipt, on the receipt AND the marched field), the
   chemistry-burns control, the off-mode accounting, and the case-file
   agreement. The evaporative-cooling statement is carried by the chem-off
   leg's deposit evidence (vapor == inject's vapor, deposited at the same
   liquid load), not by a two-leg energy difference.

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

## Reproducibility

`receipts/SOURCES.md5` carries the md5 of every committed artifact, and the
gate verifies the manifest first. The receipts were produced by
`nufor run case-<leg>.toml` (release build, toolchain Rust 1.100.0, nice -19,
`LD_LIBRARY_PATH=/usr/lib64/openmpi/lib` for the binary's openmpi linkage —
the box's standing quirk). The march is deterministic across rebuilds: the
inert and off legs were re-marched after a code change elsewhere in the CLI
and reproduced their committed receipts and vtk fields byte-identically
(md5 6ea7297ae6de6fde24dfd2323ab23d07 for both fields).

## Wall time

Each leg runs in 60-70 seconds (release build, nice -19, 600 steps, 12x12
grid, 29929 parcels): the whole gate (all legs plus the manifest check) is
under six minutes of compute. No long-march supervision was needed; no
systemd-run transient unit was required (the box was idle of other marches —
verified with pgrep before launch, per the compute discipline).

## Negative controls (verified biting, 2026-12-26)

- inert receipt's chamber_mass doctored -> the inert==off identity FAILS.
- inject receipt's mean_y_h2o zeroed -> the chemistry-burns check FAILS.
- chem-off receipt's mean_y_h2o made nonzero -> the frozen control FAILS.
- off receipt's ridden parcel count made nonzero -> the off-mode accounting FAILS.
- a leg's case file d0 doctored -> the case-agreement check FAILS.