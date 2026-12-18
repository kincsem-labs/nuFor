---
title: Conjugate engine walls
---

A rocket chamber's wall is not a boundary condition from a menu: it is a thick steel tube with hydrogen or kerosene running through milled channels, and the gas next to that metal depends on the whole thermal circuit between them. This page: the conjugate treatment — three series resistances, the liner's temperature profile, and the benchmark against the engine wall bracket. Receipts: `cases/engine-wall-bracket/gates.json`; the pages' table regions are tool-written (`publish_bracket_results.py`) and carry every measured number.

```mermaid
flowchart LR
  gas["gas in the chamber"] -->|"gas-side film<br/>1/h"| inner["liner's inner surface"]
  inner -->|"conductor<br/>delta/k"| outer["liner's outer surface"]
  outer -->|"coolant passage<br/>1/(m_dot cp)"| coolant["coolant"]
```

## The three resistances

Heat crosses three obstacles in series; resistances add, duty follows from the total:

```
R_total = 1/h_gas + delta/k_liner + 1/(m_dot cp)
q       = (T_gas - T_coolant) / R_total
```

A thick liner and a weak coolant starve the gas of cooling; a large gas-side coefficient lets the gas's own temperature stand in for the metal's. No liner reduces the model to the two-resistance regenerative wall; no coolant substitutes the wall's stated temperature for the coolant's. Case-file exposure:

```toml
[physics]
wall_temperature = 400.0
wall_film_coefficient = 2000.0
wall_coolant_mass_flux = 2.0
wall_coolant_capacity = 14300.0
wall_coolant_temperature = 300.0
wall_liner_thickness = 0.005
wall_liner_conductivity = 45.0
```

Where the resistances meet matters. Heat arrives at the surface two ways at once (gas convection + gap radiation) and leaves by radiation AND one series path into metal + coolant. The surface temperature solves that balance — it is not a junction in a linear chain. With no backing it takes the wall's stated temperature, reproducing the plain wall exactly. Consequence: a coolant-backed wall does not sit at its nominal temperature. It floats above its coolant because some difference drives heat inward at all, running warmer than a plain isothermal wall at the same nominal figure. Its reported duty comes from solving that balance — why the bracket's duty split and the surrogate's used to disagree.

Capacity rate arithmetic: `m_dot cp` is W/m²/K. Hydrogen at 2 kg/m²/s x 14.3 kJ/kg/K gives 28.6 kW/m²/K, resistance 3.5e-5 m²K/W. Against a 2000 W/m²/K gas film (resistance 5e-4) the coolant resistance is small: at this operating point the gas-side film dominates and the liner barely shifts the result — a property of the point, not the model, which is why the bracket reports resistances alongside duty.

## What the correlations say

Bartz's correlation is the industry's lumped shortcut: chamber geometry + coolant properties -> effective heat-transfer coefficient referred to the OUTER structural skin. Two consequences for a code predicting metal temperature rather than quoting a coefficient: the coefficient refers to the outer skin, not the gas (cannot drop into a gas-side film value without stating its reference side); it lumps liner conduction and coolant warming into one number, so it cannot produce a liner temperature profile. Modern formulations (Prasad, Kuznetsov, Larsen & Lisbjerg) refine by separating wall conduction from coolant heating and using faithful coolant temperature rise; Bazynski & Prasad extend to manned cryogenic stages where margins beat accuracy.

| | Bartz's correlation | nuFor's series resistance |
| --- | --- | --- |
| what it returns | one effective coefficient | a duty and a surface temperature |
| coefficient reference | outer structural skin | the gas-side film |
| liner conduction | lumped inside the coefficient | explicit resistance `delta/k` |
| coolant warming | lumped inside the coefficient | explicit resistance `1/(m_dot cp)` |
| metal temperature profile | impossible | surface temperature from the balance |
| own calibration data | yes, from chamber designs | none; resistances are measured quantities |

Not competitors. A correlation is cheaper and carries accumulated industry calibration, which is why nobody throws it away. But it cannot answer this bracket's question (where the gas's heat GOES once it arrives at the metal): the correlation's answer depends on its reference surface, and shifting that reference shifts the answer by whatever the liner dropped. Commercial codes differ at the plant end: Fluent/CFX solve wall conduction on a conjugate mesh beside the fluid, iterated between domains (STAR CCM+ similar); NASA Chimera/CoQT tailor to discrete holes and splash-on cooling where injector geometry must be resolved; hyStrath DyM couples chamber fluid to a solid wall with a conservative interface scheme balancing energy across the coupling. Their common defence against instability is worth recording: a cold wall strips heat from a thin boundary layer aggressively, and explicit flux treatment drives near-wall gas negative — industrial codes treat the coupling implicitly or with an operator-split Robin boundary condition, solving flux as part of the update instead of imposing it on the finished one. NuFor's bracket needed the same care: the limiter in `combustion_viscous_axi.rs` admits only the wall's withdrawals, never gains, scaling them together so conduction, radiation and film duties keep their proportions.

## The bracket

Wall treatments compared on ONE chamber geometry, changing nothing but the wall:

| leg | wall | what it establishes |
| --- | --- | --- |
| adiabatic | insulated | reference end, no heat sink |
| radiating | 400 K, emissive | heat out by radiation + conduction |
| film cooled | 400 K, emissive, filmed | gas-side film added |
| regenerative | hydrogen coolant through wall | coolant capacity rate in series |
| conjugate | 5 mm steel liner in series | liner conduction in series |

All five marches share mesh and clock.

![the bracket's steadiness](../../img/engine-wall-bracket-steadiness.png)

Every limb holds flat residual across the march; cooled limbs pass comfortably the steps where the older solver diverged (practical result of the energy-bookkeeping repair on [[numerics/2d/engine-wall-bracket|the wall bracket page]]). Density creeps in every limb because the chamber itself charges, so settlement is judged per limb's departure from the adiabatic leg, not absolute level — criterion and evidence on that page.

![how the bracket settles on each wall's own effect](../../img/engine-wall-bracket-settlement.png)

![the bracket's duty](../../img/engine-wall-bracket-duty.png)

The figure splits each wall's heat leaving the gas into the three channels it can travel by; the table carries the same numbers:

```
<!-- BEGIN TABLE duties -->
radiating:       duty 0.5707 MW, conduction 0.1430 MW, radiation 0.5624 MW, film 0.0000 MW
filmcooled:      duty 0.8647 MW, conduction 0.1400 MW, radiation 0.5448 MW, film 0.4081 MW
regenerative:    duty 0.8119 MW, conduction 0.1235 MW, radiation 0.5472 MW, film 0.3583 MW
conjugate:       duty 0.6249 MW, conduction 0.0738 MW, radiation 0.5124 MW, film 0.2124 MW
<!-- END TABLE duties -->
```

Radiation dominates conduction ~fourfold on the radiating/film legs (0.5624 vs 0.1430; 0.5448 vs 0.1400 MW), exactly as expected for 3700 K gas facing a 400 K wall: radiation scales as T⁴, conduction linearly. Against the film's own exchange the margin is narrower — radiation leads by about a third (0.5448 vs 0.4081 MW). Coolant-backed legs are different animals: their gas faces a surface the coolant itself warms, so most heat leaves INTO the coolant, not into the sky. The gate therefore applies radiation-dominates-conduction only to the radiating legs and holds coolant legs to their own contracts: each draws heat; the two differ because the liner's resistance is real; the liner leaves the gas facing a hotter inner surface than the bare coolant wall. Getting this wrong once cost a real finding: the old report measured the raw film law against the wall's STATED temperature rather than the surface the solver used, so regenerative and conjugate printed identical duties and the liner vanished from results. One routine now serves solver and diagnostic alike; the log carries the surface temperature the gas saw beside the nominal one.

![the bracket's stations](../../img/engine-wall-bracket-stations.png)

![the bracket's wall surfaces](../../img/engine-wall-bracket-surface.png)

The surface panel shows why coolant legs are a different kind of wall:

```
<!-- BEGIN TABLE surfaces -->
radiating:       duty 0.5707 MW into a 400 K wall, surface 400.0 K, settled 400.0 K
filmcooled:      duty 0.8647 MW into a 400 K wall, surface 400.0 K, settled 400.0 K
regenerative:    duty 0.8119 MW into a 400 K wall, surface 795.5 K, settled 779.6 K
conjugate:       duty 0.6249 MW into a 400 K wall, surface 1957.0 K, settled 1921.0 K
<!-- END TABLE surfaces -->
```

Plain radiating/film walls sit where the case puts them (400 K: that IS the boundary condition). Coolant-backed walls float above nominal; conjugate floats higher than bare regenerative — the liner's resistance showing up as a temperature the gas can feel. Duty is not spread evenly: contraction and bell carry most of it, chamber shoulder hardly contributes, because wall area and gas temperature vary together along the axis.

## What this does not settle

Wall conductance here is steady. A real liner develops a boundary layer thinning the film coefficient along the axis; regeneration tubes bring roughness. This treatment bounds the effect of the wall's thermal circuit on the gas — the first question an engine report asks, not the last. Reported duty and the gas's own response stay deliberately separate: the gate measures the wall's claim from marched fields and asks the near-wall gas whether it agrees, because a diagnostic repeating the solver's own assumption cannot falsify it.