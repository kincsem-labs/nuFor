---
title: "Ramjet feasibility on the current codebase"
---

Can nuFor simulate a ramjet engine today. This is a code-reading assessment, not a marched result. Every capability row carries a file:line receipt so the claim is checkable against the tree at `main`.

## Verdict

| capability | status | receipt |
| --- | --- | --- |
| supersonic freestream inflow (Mach 2-4 air) | runs today, case-file only | `schema.rs:693` `SupersonicInflow`; mapped `main.rs:1218`; consumed `solver2d.rs:151,274,297` |
| high-Mach freestream already marched | runs today | `cases/capsule-peak-q/case.toml:5,25` (Mach 22); `cases/cylinder-m20-park5/gates.py:35` |
| combustion closure on a supersonic inflow ghost | composes, case-file only; no committed case marches it yet | `axi.rs:1654-1668` `(SupersonicInflow, Combustion)` ghost arm; `combustion_march.rs:1174-1188` planar test uses it |
| air dilution / N2 in the mixture | representable | `combustion_thermo.rs:23-45`, N2 is index 8 of the 9-species set |
| discrete transverse H2 fuel jet into a supersonic stream | needs code | fuel today enters only via a reservoir face (`validate.rs:216-220`) or wall film (`combustion_viscous_axi.rs:473`) |
| inlet diffusion / starting-unstart / pressure recovery | not in the codebase | no inlet-start or unstart module exists; see gaps |
| cut-cell engine lane with a supersonic inflow | untested composition, no new kernel | planar cut rejects combustion (`cutcell_planar_march.rs:32`); axi cut shares the flux machinery (`cutcell_combustion.rs:287`) but no committed cut test uses supersonic inflow (`cutcell_combustion.rs:1151-1154`) |
| thrust post + settle detector + wall heat flux | runs today, reuse the convention | `cases/chamber-throat/thrust.py`; `settle.rs` + `schema.rs:794`; `cases/engine-wall-bracket/record/*/duty.csv` |

The air side of a ramjet is a solved problem in nuFor. A supersonic inflow face, a combustion closure that reads it, and a nine-species mixture that carries N2 all exist and are gated on other cases. What is missing is the fuel side and the inlet physics.

Lane details live in [[numerics/2d/combustion|H2/O2 combustion]] and [[numerics/2d/boundaries|2D boundary conditions]].

A ramjet injects fuel through a transverse jet into a supersonic air stream, and nuFor has no discrete supersonic injector. Fuel today rides a subsonic reservoir face or a wall film, neither of which is a ramjet's fuel path. Inlet starting and unstart, the transient that decides whether a scramjet engine stays lit, is not in the codebase.

## What a first ramjet case would look like

| element | value | why |
| --- | --- | --- |
| equations | `euler_2d`, `eos = "combustion"` | planar reacting lane; the axi cut lane is the only cut lane that accepts combustion |
| geometry | wedge/diffuser inlet polygon, constant-area combustor, nozzle | the 1-D cycle is inlet diffusion, Rayleigh heating, nozzle expansion |
| flight condition | Mach 2-4 air on the left face | `left = "supersonic_inflow"` with an `inflow_state` at the freestream rho/u/p |
| fuel | H2, equivalence ratio ~0.3 | H2 carries ~120 MJ/kg against ~44 for JP-7, so less mass for the same heat release |
| right face | `supersonic_outflow` | the exhaust leaves supersonic |
| top/bottom | slip wall or cut-cell wall | the duct walls; cut needs a body polygon |
| expected physics | oblique shock train at the inlet, Rayleigh heating toward thermal choke, nozzle expansion | HLLC captures the shocks; thermal choke is emergent from the Rayleigh limit, not a model |
| thrust post | reuse `chamber_fields.py` / `thrust.py` convention | momentum-plus-pressure thrust at the exit plane |

The freestream half of this case is genuinely case-file-only. The fuel half is not, and that is the honest split. Set `left = "supersonic_inflow"` with an H2-heavy `injection` composition and the inflow face injects the case fill into the domain; the species ghost carries the stored fill, not the burned edge cell (`solver2d.rs:274`).

But that is a single stream: one face, one composition, one thermodynamic state. It cannot carry air and fuel as separate streams at different velocities, which is what a ramjet's inlet and fuel injector do. So even a faithful single-stream version would be an approximation, not a real air-plus-fuel ramjet.

One more honesty note. Supersonic inflow is marched end-to-end on the inert and park5 lanes (`cylinder-m20-park5`, `capsule-peak-q`). The un-marched piece is the COMBINATION: every committed combustion case is `euler_axi` fed by a subsonic reservoir inflow (`chamber-throat`, `engine-integrated`, `tank-feed`).

The supersonic-inflow-plus-combustion ghost composition is verified at the library level (`combustion_march.rs:1174-1188`) and the CLI wires planar combustion (`main.rs:3954`), but no committed case has marched it.

So "case-file-only" for the freestream half means the code path exists and is kernel-verified, not that a ramjet case has already been run.

## What already marches nearby

The ramjet pieces are not starting from zero. Several committed cases already exercise the infrastructure a ramjet would borrow.

| case | lane | what it proves for a ramjet |
| --- | --- | --- |
| `cases/chamber-throat` | `euler_axi`, combustion eos, reservoir inflow, subsonic outflow | a settled reacting-duct march with a thrust post and wall-duty sampling |
| `cases/engine-integrated` | same lane, clustered wall grid, Rao bell | cut-cell engine geometry with a detector-qualified stop |
| `cases/cylinder-m20-park5` | planar `euler_2d`, park5 N2, supersonic inflow+outflow | a committed case that already runs supersonic inflow end-to-end (`gates.py:35` bounds freestream Mach to 2%) |
| `cases/capsule-peak-q` | axisymmetric euler, Mach 22 freestream | hypersonic freestream and the wall-pump fix at high Mach |
| `cases/engine-wall-bracket` | combustion, five wall conditions | wall heat-flux accounting across adiabatic/film/radiating/conjugate/regenerative legs |

So the reacting duct, the supersonic freestream, the wall heat flux, and the thrust post all have working precedents. A ramjet assembles those, not new physics.

## The cut-cell-vs-axi boundary composition finding

This was the open question: does a `SupersonicInflow` ghost compose with the combustion closure's ghost handling, or must a ramjet run on the axi Euler/species lane instead. It composes.

The shared flux machinery answers it in three places. First, `axi.rs:1654-1668` has an explicit ghost arm for the pair `(Bc2d::SupersonicInflow, ThermoModel::Combustion)`. It inverts the inflow (rho, p) through the lane closure at the edge cell's composition, so the ghost carries the internal energy the inflow gas holds, and a stated inflow temperature wins so a premix can cross its ignition limit.

Second, `solver2d.rs:256-300` `ghost_value` returns the freestream rho/u/v/p for the conserved slots and, for a species slot, injects the case fill (`solver2d.rs:274`), so a burned edge cell does not feed itself back through the inflow. Third, the planar combustion march is tested with exactly this composition. `combustion_march.rs:1174-1188` sets a `SupersonicInflow` west face with a `SupersonicOutflow` east face and asserts the west edge keeps injecting the unburned fill.

So the ramjet does not need a new boundary kernel. It runs on the existing axi/planar combustion lane, and the ghost state composes with the closure. Two caveats keep this honest.

The planar cut-cell lane rejects the combustion model outright. `cutcell_planar_march.rs:32` maps `Park5 | Combustion` to `Error::InvalidArgs`, so a cut-cell ramjet cannot ride the planar cut lane. The axi cut lane is the only cut lane that accepts combustion (`cutcell_combustion.rs:917`), and it routes through the same `compute_axi_fluxes` the staircase uses (`cutcell_combustion.rs:287`), so the ghost machinery above is shared and would answer a supersonic inflow there too.

But no committed cut-cell test exercises that combination. Every cut-cell combustion test in the file uses `Transmissive` or `SlipWall` ghosts (`cutcell_combustion.rs:1151-1154,1277-1280,1370-1373`). The composition is structurally sound and untested, which is a validation gap, not a code gap.

## Gaps and cost

| gap | what it needs | cost |
| --- | --- | --- |
| discrete supersonic H2 injector | a new boundary/injection path that adds fuel mass and species into a supersonic stream, separate from the air stream | medium; new BC variant plus species source, not a kernel rewrite |
| cut-cell supersonic-inflow composition | a gate test on the axi cut lane with a supersonic inflow face | low; the flux machinery already handles it, this is test work |
| inlet starting / unstart / pressure recovery | an inlet-start and unstart model, plus a pressure-recovery criterion | high; this physics does not exist in the tree and is the defining scramjet transient |
| air-plus-fuel two-stream inlet | the inflow face must carry air while fuel enters elsewhere | folds into the injector gap |

The inlet physics is the one to be plain about. Inlet diffusion, the shock train that slows and compresses the freestream, and the starting-unstart transient are not in the codebase. There is no inlet-start module, no unstart detector, no pressure-recovery criterion.

A committed case can march a heating duct behind a supersonic inflow, but it cannot yet answer the question a ramjet designer cares about: does the inlet swallow the flow and stay started.

## Why hydrogen, and the thermal-choke limit

Thermal choke is the ceiling on heat addition. Rayleigh flow says that adding heat to a supersonic stream drives its Mach number toward unity, and past the sonic point no more heat can be added without changing the upstream flow. That is the limit a ramjet's fuel schedule has to respect.

The fuel choice matters because of it. Hydrogen releases about 120 MJ/kg against roughly 44 for JP-7, so a given heat release needs about a third of the fuel mass. That keeps the added mass and the total-temperature rise lower and pushes the choke point further downstream.

The operability window is fuel-dependent too: hydrogen and ethylene achieve supersonic and dual-mode combustion over a wider equivalence-ratio range than methane.

Thermal choke itself is emergent in nuFor, not a model. It falls out of the HLLC fluxes and the Rayleigh limit of the closure, so a case that over-fuels will choke the way the physics says it should.

## Citations

1. Heiser, W.H., Pratt, D.T., Daley, D.H., Mehta, U.B., "Hypersonic Airbreathing Propulsion", AIAA Education Series, 1994. Anchors the 1-D ramjet cycle (inlet diffusion, Rayleigh heating, nozzle expansion), the thermal-choke/Rayleigh criterion, and the H-K diagram. https://arc.aiaa.org/doi/10.2514/4.470356
2. Curran, E.T., Murthy, S.N.B., "Scramjet Propulsion", Progress in Astronautics and Aeronautics, AIAA, 2001. Anchors inlet pressure recovery and scramjet-combustor basic performance. https://arc.aiaa.org/doi/10.2514/4.866609
3. Smart, M.K., Hass, N.E., Paull, A., "Flight data analysis of the HyShot 2 scramjet flight experiment", AIAA Journal 44(10) 2366-2375, 2006. External validation anchor: double-wedge intake, hydrogen-fueled combustor, flight Mach ~8. https://doi.org/10.2514/1.20661
4. Laurence, S.J., Martinez Schramm, J., Karl, S., Hannemann, K., "An Experimental Investigation of Steady and Unsteady Combustion Phenomena in the HyShot II Combustor", DLR Göttingen (HEG facility). Anchors steady/unsteady combustion and the transient thermal-choke behaviour in a HyShot II reproductions. https://elib.dlr.de/71489/1/hyshotii.pdf
5. Dobrowolski, A., "Analysis of Nonconstant Area Combustion and Mixing in Ramjet and Rocket-Ramjet Hybrid Engines", NASA TN D-3626, October 1966. Anchors the generalized Rayleigh process, the thermal-choke critical point, and the pressure-area relation form. https://ntrs.nasa.gov/citations/19660030241
6. "Zero-dimensional Analysis of Thermal Choking in Arbitrary Duct with Application to Dual-mode Ramjet Combustor", arXiv:2407.16287, 2024. Anchors thermal choking as the maximum heat addition and the upper Rayleigh-line segment. https://arxiv.org/pdf/2407.16287
7. Walton, J.T., "Aerothermodynamic Flow Phenomena of the Airframe-Integrated Supersonic Combustion Ramjet", NASA TM-4376, November 1992. Anchors inlet starting, inlet spillage, thermal choking, and combustor-inlet interaction, the component phenomena a ramjet inlet study has to reproduce. https://ntrs.nasa.gov/citations/19930006339
8. Bonanos, A.M., "Scramjet Operability Range Studies of an Integrated Aerodynamic-Ramp-Injector/Plasma-Torch Igniter with Hydrogen and Hydrocarbon Fuels", PhD dissertation, Virginia Tech, 2005. Anchors the H2 vs hydrocarbon operability limits (0.07 < phi < 0.31 for hydrogen) and the thermal-choke pressure ratio. https://vtechworks.lib.vt.edu/handle/10919/28847