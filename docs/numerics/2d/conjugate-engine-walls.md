---
title: Conjugate engine walls
---

A chamber wall = thick steel tube with coolant in milled channels; gas sees the whole thermal circuit. Page: conjugate treatment (3 series resistances, liner T profile, benchmark vs wall bracket). Receipts: `cases/engine-wall-bracket/gates.json`; tables tool-written (`publish_bracket_results.py`).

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

Thick liner / weak coolant starves gas of cooling; large gas-side h ≈ gas T stands in for metal T. No liner → 2-resistance regenerative; no coolant → wall stated T replaces coolant T. Exposure:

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

Resistances aren't a linear chain: heat arrives as convection + gap radiation, leaves via radiation AND one series path (metal+coolant). Surface T solves that balance — no backing → stated T reproduces plain wall. Coolant-backed wall floats ABOVE nominal T (driving Δ needed for inward heat), warmer than plain isothermal at same nominal. Duty comes from solving that balance — why bracket split and surrogate disagreed.

Arithmetic: H2 at 2 kg/m²/s × 14.3 kJ/kg/K = 28.6 kW/m²/K → R = 3.5e-5 m²K/W vs 2000 W/m²/K gas film (R = 5e-4). Gas film dominates here; liner barely shifts result — a property of THIS point, not model. Bracket reports resistances alongside duty for that reason.

## What the correlations say

Bartz = industry lumped shortcut: geometry + coolant props → effective h ref'd to OUTER skin. For a code predicting metal T (not quoting h): coefficient ref'd to outer skin (can't drop into gas-side film w/o stating reference); lumps liner conduction + coolant warming into one number → cannot give liner T profile. Modern (Prasad, Kuznetsov, Larsen & Lisbjerg) separate conduction from coolant heating; Bazynski & Prasad extend to manned cryogenic stages.

| | Bartz's correlation | nuFor's series resistance |
| --- | --- | --- |
| what it returns | one effective coefficient | a duty and a surface temperature |
| coefficient reference | outer structural skin | the gas-side film |
| liner conduction | lumped inside the coefficient | explicit resistance `delta/k` |
| coolant warming | lumped inside the coefficient | explicit resistance `1/(m_dot cp)` |
| metal temperature profile | impossible | surface temperature from the balance |
| own calibration data | yes, from chamber designs | none; resistances are measured quantities |

Not competitors: correlation cheaper + industry-calibrated. Can't answer 'where does heat GO': answer depends on reference surface; shift reference → shift by liner drop. Industrial codes: Fluent/CFX solve wall conduction on conjugate mesh iterated with fluid; Chimera/CoQT resolve discrete holes/splash-on; DyM conservatively couples fluid↔solid. Common defence: cold wall + thin BLayer + explicit flux → negative near-wall gas; they treat coupling implicitly / operator-split Robin. NuFor: limiter in `combustion_viscous_axi.rs` admits only withdrawals (never gains), scaling proportionally across conduction/radiation/film.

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

Every limb holds flat residual; cooled limbs pass where older solver diverged ([[numerics/2d/engine-wall-bracket|wall bracket]] energy-bookkeeping repair). Density creeps (chamber charging), so settlement judged per limb vs adiabatic, not absolute — criterion/evidence there.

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

Rad ≫ cond on radiating/film legs (~4×): T⁴ vs linear at 3700→400 K. Margin vs film narrower (rad leads ~⅓: 0.5448 vs 0.4081 MW). Coolant-backed legs: gas faces coolant-warmed surface; most heat → coolant, not sky. Gate: rad-dom-cond only on radiating legs; coolant legs held to own contract (each draws heat; liner = real resistance; inner surface hotter than bare coolant wall). Prior defect: old report used wall STATED T for film law → regen+conj printed identical duty, liner vanished. One routine now serves solver+diagnostic; log carries solved surface T.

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

Radiating/film walls sit at BC (400 K IS the BC). Coolant-backed float above nominal; conjugate > regen (liner resistance → felt T). Duty concentrated in contraction+bell (wall area × gas T co-vary); shoulder negligible.

## What this does not settle

Conductance assumed steady; real liner grows BLayer (thins h along axis); regen tubes add roughness. Treatment bounds wall-circuit effect — first question, not last. Duty and gas response kept separate: gate measures wall claim from marched fields, checks near-wall gas agrees (a diagnostic repeating solver assumption can't falsify).