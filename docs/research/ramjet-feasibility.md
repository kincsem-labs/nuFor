---
title: "Ramjet feasibility on the current codebase"
---

Can nuFor simulate a ramjet. The supersonic-inflow reacting duct now marches
(`cases/ramjet-duct/`): it settles hot at 2166 K with the energy ledger closed
to 2.8e-5 relative. A bare constant-area duct carries net drag, because heating
decelerates a supersonic flow toward Mach 1 (Rayleigh). Thrust needs a nozzle,
out of scope. Inlet starting and unstart stay out of the codebase.

![Temperature against axial station, the heated duct](../img/readme-ramjet-profile.png)

## What marches today

| capability | status | receipt |
| --- | --- | --- |
| supersonic freestream inflow (Mach 2-4 air) | runs, case-file only | `schema.rs:693`; mapped `main.rs:1218`; consumed `solver2d.rs:297` |
| high-Mach freestream already marched | runs today | `cases/capsule-peak-q` (Mach 22); `cases/cylinder-m20-park5` |
| combustion closure on a supersonic inflow ghost | composes | `axi.rs:1654-1668` ghost arm |
| reacting duct, settled hot, ledger closed | marches today | `cases/ramjet-duct/receipts/` |
| discrete transverse H2 fuel jet | needs code | fuel enters via reservoir face or wall film only |
| inlet diffusion / starting-unstart / pressure recovery | not in the codebase | no inlet-start or unstart module |

The air side is a solved problem. The fuel side and the inlet physics are not.

## The settled duct

| quantity | value | receipt |
| --- | --- | --- |
| settled temperature | 2166 K | `receipts/profile.csv` |
| energy ledger closure | 2.8e-5 relative | `receipts/wall-flux.json` |
| wall heat flux | 0 W/m2, adiabatic slip | same |
| net thrust | -1894 N | `receipts/thrust.json` |
| gross thrust vs ram drag | 23306 N vs 25200 N | same |

Constant-area heating decelerates the supersonic flow (Rayleigh). Net negative
is the physics, not a defect.

$$\text{thermal choke: } \frac{dT_0}{dx} > 0 \text{ drives } M \to 1$$

Thermal choke is emergent in nuFor, not a model: it falls out of the HLLC fluxes
and the Rayleigh limit of the closure.

## The ghost composition finding

Does a `SupersonicInflow` ghost compose with the combustion closure? It composes,
in three places:

1. `axi.rs:1654-1668` has an explicit ghost arm for the pair
   `(Bc2d::SupersonicInflow, ThermoModel::Combustion)`. It inverts the inflow
   (rho, p) through the lane closure at the edge cell's composition.
2. `solver2d.rs:256-300` `ghost_value` injects the case fill for a species slot,
   so a burned edge cell does not feed itself back through the inflow.
3. `combustion_march.rs:1174-1188` tests exactly this composition: a
   `SupersonicInflow` west face with a `SupersonicOutflow` east face, asserting
   the west edge keeps injecting the unburned fill.

Caveats: the planar cut-cell lane rejects combustion outright
(`cutcell_planar_march.rs:32`); the axi cut lane is the only cut lane that
accepts combustion, and no committed cut test exercises the supersonic-inflow
combination. Structurally sound, untested: a validation gap, not a code gap.

## Gaps and cost

| gap | what it needs | cost |
| --- | --- | --- |
| discrete supersonic H2 injector | a new boundary/injection path into a supersonic stream | medium; new BC variant, not a kernel rewrite |
| cut-cell supersonic-inflow composition | a gate test on the axi cut lane | low; test work |
| inlet starting / unstart / pressure recovery | an inlet-start and unstart model | high; defining scramjet transient, absent |

A committed case can march a heating duct behind a supersonic inflow. It cannot
yet answer whether the inlet swallows the flow and stays started.

Lane details live in [[numerics/2d/combustion|H2/O2 combustion]] and
[[numerics/2d/boundaries|2D boundary conditions]].

## Citations

1. Heiser, Pratt, Daley, Mehta, "Hypersonic Airbreathing Propulsion", AIAA Education Series, 1994. https://arc.aiaa.org/doi/10.2514/4.470356
2. Curran, Murthy, "Scramjet Propulsion", Progress in Astronautics and Aeronautics, AIAA, 2001. https://arc.aiaa.org/doi/10.2514/4.866609
3. Smart, Hass, Paull, "Flight data analysis of the HyShot 2 scramjet flight experiment", AIAA Journal 44(10):2366-2375, 2006. https://doi.org/10.2514/1.20661
4. Laurence, Martinez Schramm, Karl, Hannemann, "An Experimental Investigation of Steady and Unsteady Combustion Phenomena in the HyShot II Combustor", AIAA 2011-2310, 2011. https://elib.dlr.de/71489/
5. Dobrowolski, "Analysis of Nonconstant Area Combustion and Mixing in Ramjet and Rocket-Ramjet Hybrid Engines", NASA TN D-3626, 1966. https://ntrs.nasa.gov/citations/19660030241
6. "Zero-dimensional Analysis of Thermal Choking in Arbitrary Duct", arXiv:2407.16287, 2024. https://arxiv.org/pdf/2407.16287
7. Walton, "Aerothermodynamic Flow Phenomena of the Airframe-Integrated Supersonic Combustion Ramjet", NASA TM-4376, 1992. https://ntrs.nasa.gov/citations/19930006339
8. Bonanos, "Scramjet Operability Range Studies of an Integrated Aerodynamic-Ramp-Injector/Plasma-Torch Igniter", PhD dissertation, Virginia Tech, 2005.