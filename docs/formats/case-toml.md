---
title: case.toml
---

`case.toml` = reproducibility root: every defining number lives here → archive/diff/re-run. Dir holds toml + solved outputs (`mesh/`,`results/`,`logs/`,`research/`). Schema versioned (=1; newer rejected). Validation: `nufor-config`.

## Full example

Tutorial: `cases/tutorial/case.toml` (Sod):

```toml
schema_version = 1

[metadata]
name = "sod-shock-tube"
description = "Classic Sod shock tube on a coarse tutorial mesh"
case_revision = 1

[physics]
equations = "euler_1d"
gamma = 1.4
gas_constant = 287.0
unit_system = "si"
reference = { rho = 1.0, p = 1.0, u = 0.0, l = 1.0 }

[mesh]
nx = 100
x0 = 0.0
x1 = 1.0
source = "uniform"

[initial_condition]
type = "two_state"
left = { rho = 1.0, u = 0.0, p = 1.0 }
right = { rho = 0.125, u = 0.0, p = 0.1 }

[boundaries]
left = "wall"
right = "wall"

[numerics]
flux = "hll"
reconstruction = "first_order"
cfl = 0.5

[time]
final_time = 0.2
max_steps = 10000
residual_target = 1.0e-10

[output]
interval_steps = 100
formats = ["csv", "vtk"]
fields = ["rho", "u", "p"]
```

## Field reference

Unlisted keys rejected (misspelling = loud failure). Behavior links → owning page.

| Key | Type | Required | Constraint | Meaning |
|-----|------|----------|------------|---------|
| `schema_version` | int | yes | = 1 | Schema version gate. |
| `metadata.name` | string | yes | non-empty | Case name, used in logs and results. |
| `metadata.description` | string | no | | Free text: goal, expected result. |
| `metadata.case_revision` | int | no (default 1) | >= 1 | Revision counter for the case definition. |
| `physics.equations` | string | yes | see list below | Equation set; `nufor run` chooses solver by this. |
| `physics.gamma` | float | yes | > 1 | Specific-heat ratio; eqair fallback for degenerate cells only. |
| `physics.eos` | string | no (default `perfect`) | see list below | Thermodynamic closure. |
| `physics.gas` | string | no (default `air`) | `air` \| `n2` | Freestream composition for park5. |
| `physics.gas_constant` | float | yes | > 0 | Specific gas constant, J/(kg K) in SI. |
| `physics.mechanism` | string | no (default `li2004-h2`) | `li2004-h2` \| `gri30` | Reacting-lane mechanism; sets species width. `gri30` needs `eos = "combustion"`. |
| `physics.unit_system` | string | no (default `si`) | `si` \| `nondim` | Unit convention for reported fields. |
| `physics.reference` | table | no | rho, p, l > 0 | Nondimensionalization reference state. |
| `physics.mu` | float | no | > 0 | Dynamic viscosity; required for rans_2d_sa. Any positive value routes planar euler_2d viscous. |
| `physics.wall_temperature` | float | no (default 0) | >= 0 | Wall K; 0 or absent = adiabatic, positive = cold wall. |
| `physics.wall_emissivity` | float | no (default 0) | 0..1 | Grey-body emissivity; 0 omits radiation. See [[numerics/2d/engine-wall-bracket]]. |
| `physics.wall_film_coefficient` | float | no (default 0) | >= 0 | Film coefficient W/(m^2 K), actively cooled regime; omit to leave film out. |
| `physics.pr` | float | no (default 0.72) | > 0 | Molecular Prandtl number. |
| `physics.turbulence.nu_tilde_inf` | float | with rans_2d_sa | > 0 | Freestream SA variable; usual: 3x kinematic viscosity. |
| `physics.turbulence.pr_t` | float | no (default 0.9) | > 0 | Turbulent Prandtl number. |
| `physics.turbulence.sa_production_filter` | string | no (default `off`) | `off` \| `even_odd` | Parity-selective filter breaking the u+ checkerboard. See [[numerics/2d/sa-model]]. Serial lane only; refuses under mpirun. |
| `mesh.nx` | int | yes | >= 2 | Cells (x for 2D/3D). |
| `mesh.x0`, `mesh.x1` | float | yes | x1 > x0 | Domain edges. |
| `mesh.ny` / `nz` | int | no | >= 1 | y/z cells; default `nx`; required per dimension. |
| `mesh.y0`,`y1`,`z0`,`z1` | float | no | nested pair valid | Axis edges; default the x pair. |
| `mesh.source` | string | no (default `uniform`) | see list below | Grid builder. |
| `mesh.path` | string | with source=file | | Mesh file read. |
| `mesh.format` | string | no | `vtk` \| `coordinates` | File dialect; auto-detected when absent. |
| `mesh.first_cell` | float | clustered: yes | > 0 | First-cell height at refined side. |
| `mesh.growth` | float | no (default 1.15) | > 1 | Geometric growth ratio. |
| `mesh.cluster` | string | no (default `wall`) | `wall` \| `channel` \| `top` | Side refined; `channel` needs even ny. |
| `initial_condition.type` | string | yes | see list below | IC shape. |
| `initial_condition` states | rho, u, p (+t opt.) | yes | rho, p > 0 | Uniform/two_state/blast payloads; reacting lane reads optional `t`. |
| `boundaries.left`/`right` | string | yes | kind list below | Boundary conditions. |
| `boundaries.top`/`bottom` | string | no (default `outflow`) | kind list below | 2D solvers; `wall` is no-slip, what SA expects. |
| `boundaries.inflow_profile` | table | with profile_inflow | type `blasius` \| `table` | Prescribed inflow; blasius needs `leading_edge` strictly upstream. Table: `y u v` rows. |
| `boundaries.inflow_state` | table | supersonic/characteristic inflow | rho, p > 0 | Fixed inlet state; optional `v` (0), `t` (K); reservoir expanded isentropically to face pressure. |
| `boundaries.outflow_state` | table | subsonic/characteristic outflow | p > 0 | Back pressure; density/velocity entries ignored. |
| `boundaries.outflow_state.relaxation` | float | no (default 0.25) | >= 0 | Rudy-Strikwerda factor; 0 = non-reflecting, cannot hold mean p. |
| `sponge.depth_cells` | int | no | >= 1 | Damping-band width per edge. |
| `sponge.absorption` | float | with sponge | > 0 | E-folds absorbed per transit; peak rate derived, grid-independent. |
| `sponge.edges` | string list | no (all four) | left/right/top/bottom | Edges carrying the band; belongs on far-field edges. |
| `numerics.flux` | string | yes | `hll` \| `hllc` | Riemann solver. |
| `numerics.reconstruction` | string | yes | `first_order` \| `muscl` | Spatial reconstruction; honored everywhere incl. cut cells. |
| `numerics.cfl` | float | yes | (0, 1] | CFL number. |
| `numerics.local_time_stepping` | bool | no (default false) | | Steady-state Heun sweep, per-cell bounds. Not time-accurate; intermediates not conservative. |
| `time.final_time` | float | no (default 0) | >= 0 | Stop time; 0 = none. |
| `time.max_steps` | int | no (default 0) | >= 0 | Step cap; 0 = none. |
| `time.residual_target` | float | no | > 0 | Early stop below target; residual = largest per-field change. See Termination. |
| `time.residual_streak` | int | no (default 1) | >= 1 | Consecutive steps meeting target before stop. |
| `time.restart_in` / `restart_out` | string | no | | Seed from restart (mesh matches; resumes at file time) / write at end. |
| `time.settle_enabled` | bool | no (default false) | | Run the in-loop settle detector. Off = no behaviour change. See Termination. |
| `time.settle_warmup_steps` | int | no (default 0) | >= 0 | Steps excluded from the verdict before judging starts. |
| `time.settle_window` | int | no (default 0) | >= 0 | Judged window in samples; 0 disables the detector even when enabled. |
| `time.settle_slope_tolerance` | float | no | | Standard errors the fitted slope may stand from flat before the window counts as trending; unset judges drift against noise only. A small value only ever refuses qualification. |
| `time.settle_decision` | bool | no (default false) | | Whether a qualified window may end the march; false reports only. |
| `body` | table | no | | Immersed body; shapes + keys in [[formats/case-body]]. |
| `output.interval_steps` | int | yes | >= 1 | Write cadence, steps. |
| `output.formats` | string list | yes | non-empty csv/vtk/hdf5 | Writers. |
| `output.fields` | string list | yes | non-empty | Fields written. |

Enumerated value lists:

- `equations`: `euler_1d`, `euler_2d`, `euler_3d`, `euler_axi` ([[formats/case-body|body section]]), `rans_2d_sa` ([[numerics/2d/sa-model|SA model]])
- `eos`: `perfect`, `eqair` ([[numerics/foundations/equilibrium-air|equilibrium air]]), `park2t` ([[numerics/foundations/two-temperature|two-temperature]]), `park5` ([[numerics/foundations/five-species|five species]])
- `mesh.source`: `uniform`, `file` (reads `mesh.path`), `clustered` (`first_cell`/`growth`/`cluster`)
- `initial_condition.type`: `uniform`, `two_state`, `blast` (fireball in ambient; natural 2D/3D shock tube)
- boundary kinds: `wall`, `inflow`, `outflow`, `periodic`, `profile_inflow`, `slip_wall`, `supersonic_inflow`, `supersonic_outflow`, `subsonic_outflow`, `reservoir_inflow`, `characteristic_inflow`, `characteristic_outflow`

## Validation rules

Parse errors (bad TOML/unknown keys/wrong types) → immediate reject. Post-parse value rules report all violations at once:

- name non-empty; case_revision >= 1
- gamma > 1; gas_constant > 0; reference rho/p/l > 0 when present
- mu, pr > 0 when present; rans_2d_sa requires mu + turbulence block with nu_tilde_inf > 0
- nx >= 2; x1 > x0; every state rho > 0, p > 0; CFL in (0, 1]
- final_time >= 0; residual_target > 0 when present; residual_streak >= 1
- at least one termination criterion: final_time > 0, max_steps > 0, or residual_target
- interval_steps >= 1; formats and fields non-empty

Minimal `rans_2d_sa` (no-slip channel):

```toml
schema_version = 1

[metadata]
name = "sa-channel"

[physics]
equations = "rans_2d_sa"
gamma = 1.4
gas_constant = 287.0
mu = 0.05

[physics.turbulence]
nu_tilde_inf = 0.15

[mesh]
nx = 64
ny = 64
x0 = 0.0
x1 = 1.0
y0 = 0.0
y1 = 1.0

[initial_condition]
type = "uniform"
rho = 1.0
u = 0.2
p = 1.0

[boundaries]
left = "outflow"
right = "outflow"
top = "wall"
bottom = "wall"

[numerics]
flux = "hllc"
reconstruction = "muscl"
cfl = 0.3

[time]
final_time = 1.0
max_steps = 100000

[output]
interval_steps = 500
formats = ["vtk"]
fields = ["rho", "u", "p"]
```

## Termination semantics

Criteria (any combo): `final_time`, `max_steps`, `residual_target` (stop after `residual_streak` steps ≤ target; residual = max |Δfield|). Time/steps = hard limits; residual never past final_time. Honored 1D/2D/axi/curvi/3D/MPI. Residual-target run reports:

```
steps: 1948
time: 22.2791
final residual: 4.778e-03
converged: true
```

## What is not stored here

Solver identity stamped at run time (not hand-edited). HDF5 = data; `case.toml` = interpretable desc (units/ref/mesh/BC/IC/termination/output).

## See also

- [[architecture|Architecture]]
- [[numerics/foundations/output|Output]]
- [[numerics/foundations/restart|Restart]]
- [[numerics/foundations/diagnostics|Diagnostics]]
- [[operations/memory-budget|Memory budget]]