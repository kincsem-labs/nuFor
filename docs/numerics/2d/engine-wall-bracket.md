---
title: Engine wall bracket
---

An engine burns gas at seven megapascal and drives it through a nozzle. The wall it runs against takes heat, and how much changes the thrust. This page measures the bracket between the wall that draws heat and the wall that does not, on the chamber geometry the throat case uses. Receipts: `cases/engine-wall-bracket/gates.json` plus `studies/*.json`; every number below is read from those artefacts.

```mermaid
flowchart LR
  tank["burned gas<br/>7 MPa, 3700 K"] --> chamber["chamber"]
  chamber --> conv["converging section"]
  conv --> throat["throat, mach 1"]
  throat --> bell["bell"]
  bell --> exit["exit"]
  wall["the wall<br/>adiabatic, radiating, film-cooled"] -. "takes heat from the gas" .-> chamber
```

## The wall treatment

The axisymmetric combustion lane grew a viscous sibling: an engine contour is a body, so the wall is one-sided and isothermal.

- no slip; tangential velocity vanishes at the wall
- Fourier conduction to the wall temperature, one-sided through the wall value and the two adjacent gas cells
- black-body radiation scaled by the wall's emissivity
- a film coefficient standing for coolant crossing the boundary layer
- no composition gradient at the wall

Transport is Wilke's mixture rule, as in the planar and park lanes. The radial flux carries the annular weight $(r_p f_n - r_m f_s)/(r_c \Delta r)$, matching the reactive axisymmetric march. Zero or absent wall temperature means adiabatic.

## The five legs

| leg | wall | establishes |
| --- | --- | --- |
| `wall-adiabatic` | adiabatic | the no-heat-sink reference |
| `wall-radiating` | 400 K, emissive | heat out by radiation + conduction |
| `wall-filmcooled` | 400 K, emissive, filmed | adds film loss |
| `wall-regenerative` | filmed, H2 coolant behind | loss into a coolant through its own resistance |
| `wall-conjugate` | same, behind 5 mm steel at 45 W/m·K | the liner's series resistance |

Neither coolant-backed leg prescribes the wall temperature any more; the liner inner surface is solved. The heat path is three resistances in series:

$$\frac{1}{h_{gas}} + \frac{\delta}{k_{liner}} + \frac{1}{\dot m c_p}$$

Duty per leg, mechanism split, and settled surface temperature (`gates.json`, `bracket[i]`):

| leg | duty MW | cond | rad | film | surface K | settled K |
|---|---:|---:|---:|---:|---:|---:|
| adiabatic | 0.000 | 0.000 | 0.000 | 0.000 | 3689.5 | 3694.0 |
| radiating | 0.571 | 0.143 | 0.562 | 0.000 | 400.0 | 400.0 |
| filmcooled | 0.865 | 0.140 | 0.545 | 0.408 | 400.0 | 400.0 |
| regenerative | 0.812 | 0.124 | 0.547 | 0.358 | 795.5 | 779.6 |
| conjugate | 0.625 | 0.074 | 0.512 | 0.212 | 1957.0 | 1921.0 |

Radiation dominates conduction about fourfold at these temperatures. A coolant-backed wall floats above its coolant because some temperature difference is what drives heat inward at all; pinning it to the stated 400 K would erase the distinction the last two legs exist to measure.

The gate contracts (`cases/engine-wall-bracket/gates.py`): adiabatic draws no heat; cooled walls draw heat; the coolant legs' duties differ (the liner's series resistance is real); the conjugate inner surface runs hotter than the bare wall's; each cooled leg's mass flow matches the choked relation on the chamber state that leg actually produced. That last contract replaced the fixed-chamber assumption the audit at `WALL_DIVERGENCE_AUDIT.md` withdrew. At fixed total pressure a cooler chamber passes less mass while the throat static pressure barely moves; the wall removes energy, so $p_0$ falls with $t_0$ and the effects partly cancel. Choking remains the sensitive observable, moving roughly as

$$\dot m = \frac{A^* p_0 \sqrt{\gamma}}{\sqrt{R}\,\sqrt{t_0}}$$

The gate checks the wall's measured duty against a bulk-temperature-drop prediction of the mass-flow shift; a contrast disagreeing with its own prediction by more than a factor of three fails.

## How the flow is measured

The march does not converge: residual stagnates near 3.29 against a 1e-10 target, and stopped-on-time means no number here inherits a convergence guarantee. The throat's choked mass flow swings about 6 percent trough-to-peak during the run, settling well under one percent across the final fields the judgement uses.

There is a common motion in the chamber, and the first reading of it was wrong. It is not a periodic orbit (the step-250/step-3750 byte-repeat claim was a comparison artifact; the fields differ), and the wall is not driving it: the wall's imprint on the throat state is at most 0.206 percent, under the mode's own 0.417 percent amplitude, and the two are separable (mode common to every leg; wall departure measured against the adiabatic reference leg by leg). What is left is a chamber mode: period 7085 steps (plateau 6709-7531 within 1 percent of best fit; the printed period is the plateau centre, not a four-digit measurement), phase coherence 0.9977, explains 7.2 percent of the throat variation, worst cross-leg prediction 0.27. Frequency and phase are properties of the chamber; the amplitude riding on them belongs to each march, so the mode is a warning, not a correction. Subtracting a fitted trajectory would replace a measured series with a modelled one, and the bracket does not do it. Across the whole period plateau the largest ring stays in 0.388-0.418 percent while the wall's imprint never exceeds 0.206 percent, so the central claim survives anywhere in the valley.

![the chamber's common mode, and the evidence that it cannot be removed](../../img/engine-wall-bracket-mode.png)

Receipts: `gates.json` `shared_mode`.

## What counts as settled

Every leg's absolute level drifts: chamber total pressure rises through the whole march in every leg at once, and judged on its own level every leg fails stationarity, the adiabatic reference included. That is the chamber charging itself (integrated gas mass climbs 1.7-1.9 percent in every leg alike), not the walls. So the bracket settles on what each wall changes: the departure from the adiabatic leg at the same saved field, normalised against its level. Field-to-field the subtraction is exact; all five legs share saved-field numbering.

Four cooled legs against the reference over three core bulk observables is twelve screens. A naive two-sigma slope test applied twelve times rejects a wholly settled bracket about half the time, so tolerance is Bonferroni-corrected across the family and drawn from a student-t distance carrying the window's degrees of freedom: 3.53 standard errors per screen at the fourteen-field window, not the 2.87 a normal quantile gives. Slope error bars are widened for serial correlation before comparison. The window is DECLARED (last fourteen of sixty-three saved fields, covering the final 0.386 ms), which removes window-shopping from the family; its length was chosen while examining this campaign, so it is a registered horizon for later runs, not one justified independently of the data it judges. The realised error rate is measured, not inferred: 400 trend-free surrogate records run through the whole judge procedure decline at 76.5 percent (calibration.json; the null removes linear drift but preserves residual structure, so this is a rejection rate for that named null, not a general false-alarm probability). An earlier rotate-each-series construction kept the embedded secular trend and changed the answer by an order of magnitude; both constructions sit behind `--null`. Neither number licenses "five percent chance of false settlement". What is earned: a stated clearing margin, a measured false-certificate rate under a named null, and a measured power curve.

Settlement criterion result (`gates.json` `settlement_criterion`): qualified, 12 screens, tolerance 3.53 SE. Secondary near-wall screens report separately: filmcooled and regenerative legs carry unsettled near-wall temperature departures (drift bias 0.140 vs 0.128 noise; 0.196 vs 0.085 noise, trend 6.6 SE from flat). Physically: a cold wall relaxes its own surface on its own thermal timescale, so near-wall gas keeps feeling the grip sharpen while the bulk has taken the mean change. Reported apart so it neither hides the bulk result nor vetoes a correct bracket. Bulk contrasts clear tolerance with room to spare.

Near-wall departure from the adiabat and duty-implied cooling (`gates.json` `near_wall_t_paired_contrast`, `duty_scale_effect`):

| leg | implied ΔT0 K | measured near-wall ΔT K |
|---|---:|---:|
| radiating | -45.6 | -50.7 |
| filmcooled | -69.0 | -71.4 |
| regenerative | -64.8 | -62.7 |
| conjugate | -49.9 | -52.8 |

Agreement in sign and size to within the wall-treatment spread is the strongest single evidence that the reported duty describes the wall the solver actually used. Single-field comparisons mislead here: chamber motion swings per-column differences by over a hundred kelvin between phases of otherwise equivalent legs, which is why differencing happens at the same saved field.

Detection power (`studies/power.json`, `detection_power.py`, 800 paired surrogates per amplitude, drift added to one arm only): the screen resolves a whole-record drift of about 0.2 percent (91 percent of baseline-certified pairs caught), and inside the declared horizon catches every baseline-certified pair at 0.1 percent or more, 0 survivors of 800. Counts travel in the artefact; the full two-design table lives in power.json, quoted here only at the decision points.

What the horizon search would cost if allowed (`studies/search.json`, `search_multiplicity.py`): on quiet records the unrestricted scan certifies 99.25 percent of surrogates versus 48.25 capped-at-horizon-width and 25.75 for the registered horizon. Certifying a trend-free surrogate is correct behaviour, so these are discrimination rates, not type-I errors. Letting the screen pick widths costs 8.8-14.0 percentage points of miss rate at weaker whole-record drifts because it accepts records the declared horizon rejects, then protects them by choosing the stretch that hides the drift. At 0.01 percent whole-record drift 98.75 percent of unrestricted certificates survive, against 21.75 for the registered horizon. The registered horizon is stricter in both directions: fewer quiet certifications, more withdrawals once drift arrives.

![how the bracket settles on each wall's own effect](../../img/engine-wall-bracket-settlement.png)

## Density climb is contraction, not a leak

Peak density rises over the march: 0.4 percent adiabat, 7.5 radiating, 10.9 filmcooled, 10.3 regenerative, 7.9 conjugate (`record/*/steadiness.csv`). Read naively that says four walls charge the chamber. The chamber's own total says otherwise: integrated gas mass climbs 1.7-1.9 percent in every leg alike because the chamber starts below equilibrium and charges as it proceeds. Paired against the adiabat at the same saved field, the part the wall alone contributed is 0.10-0.14 percent of chamber mass, and a wall booking mass the reference did not would show up there and nowhere else. Cooler gas at the same pressure is denser: the gas under the densest cell cooled 165-265 K. That fall is what the old buggy solver lacked, and it is what tells a cold wall apart from a leaky one. Peak temperature has flattened for every leg, placing the drift in the bulk rather than the flame.

![how each leg behaved against the clock](../../img/engine-wall-bracket-steadiness.png)

Primary observable, throat choked mass flow (`gates.json` `mass_flow_paired_contrast`, `predicted_effect`):

| leg | measured Δ % | predicted Δ % | error pp |
|---|---:|---:|---:|
| radiating | -0.064 | -0.190 | 0.127 |
| filmcooled | -0.206 | -0.303 | 0.097 |
| regenerative | -0.123 | -0.260 | 0.137 |
| conjugate | -0.095 | -0.215 | 0.120 |

Cooling the chamber lowers the choked mass flow and the four walls separate; every leg agrees with its own choked-relation prediction within 0.14 percentage points. The wall's duty shows up in the throat's mass flow and in the gas against the wall, not in the chamber's bulk temperature (bulk moves by at most 0.58 K). An absolute level quoted from a ringing series inherits the ring's uncertainty, and a contrast below two standard errors is not resolved however attractive the number looks.

![the reported duty against the measured cooling, and where the cooling sits](../../img/engine-wall-bracket-effect.png)

## Defects this bracket found

Three defect families, each caught by a gate contract rather than by inspection; details live in the audits beside the case dir and in git history.

| defect | symptom | fix | proof |
|---|---|---|---|
| radial-face column stride ignored | duty spent on gas above the inlet (~200x shortfall vs bulk ΔT) | index the updated column's own face block | shelf test: gas above a walled shelf must feel its temperature |
| coolant-less wall exchanged against 0 K | film law fine, reference wrong | one routine serves solver and report | duty follows the wall the solver used |
| diagnostic applied raw film coefficient | report described a different wall than the flow | shared wall-state computation | conjugate-vs-regenerative difference required by gate |

Also pinned: radiation-dominates-conduction applies to the radiating leg only; coolant legs rightly carry more than radiation does. The earlier three-leg rule held by accident of geometry and would have rejected the correct answer once a coolant joined the bracket.

Station distribution is set by wetted perimeter, not speed: duty correlates with perimeter at 0.982-0.987 across the twelve stations of every cooled leg (recomputed from `record/*/stations.csv`), while duty per metre spans 0.010-0.041 MW/m within a leg. Ordering is identical at every station, so the ranking belongs to the wall treatment.

![the surface temperature the gas met under each wall treatment](../../img/engine-wall-bracket-surface.png)

![the duty each wall treatment draws from the gas](../../img/engine-wall-bracket-duty.png)

![where along the chamber each wall treatment takes the duty](../../img/engine-wall-bracket-stations.png)

## Energy and sign conventions (audit findings)

Two unit errors lived here for months, invisible because the affected guard never fired. Conserved energy is a density ($\rho e$, J/m³) while closure floors are specific (J/kg); comparing directly made seven positivity guards across four modules inert (density always exceeded the floor by the density itself). Fixed to divide by density before comparing, multiply back after. Same mistake on kinetic energy: momenta are densities, so

$$ke = \frac{0.5 (m_x^2 + m_y^2)}{\rho^2}$$

Dividing once yields newtons, not an energy; the helper now lives in one place. Third fault: film mass arrives per unit area per unit time and must be divided by cell volume before joining a density field; adding kilograms straight to a kg/m³ field drove near-wall energy below the closure floor and destabilised every cooled leg.

Sign audit of the transport lanes: two stores computed opposite quantities under one symbol (+k∇T stored with divergence added vs physical -k∇T subtracted; the second became anti-diffusive when paired with subtraction), and the fuel-burning lanes had momentum shear negated, so wall drag added momentum instead of removing it. A sheared profile near a no-slip wall must lose streamwise momentum; the test failed against the old sign. Viscous work needed a discriminating measurement because totals telescope identically either way: shearing lowers kinetic and raises internal energy by the same amount with the total flat. The test asserts the split, not the total.

## Reproducing the bracket

```bash
bash run-bracket-analysis.sh <runs root>   # gate + analyser + near-wall instrument, one window from one code path
bash regen-figures.sh <runs root> [out-dir]  # bit-for-bit reproducible figure rebuild
```

The gate's exit code is the bracket's verdict. Plotting needs the system interpreter and a clean PYTHONPATH.

## What this does not settle

Viscosity here is constant. A real liner has a boundary layer growing through contraction and bell, and roughness plus film cooling move effective heat transfer far more than bulk wall temperature does. This bracket bounds the wall temperature's effect on the throat state, the first question, not the last.

The certificate rests on the last 0.386 ms of a 1.886 ms march and fourteen saved fields per leg. Against the 400-record trend-free calibration the screen declines 76.5 percent and certifies 94, a rejection rate for that named null. Power: resolves ~0.2 percent whole-record drift at 91 percent detection; inside the horizon, every baseline-certified pair at 0.1 percent or more. Bulk contrasts clear tolerance widely, so the qualitative result stands, but the departure-table margins are cleaner than the method earns. Closing that gap needs a denser march (field every fifty steps); page numbers still come from the coarser campaign until that lands.