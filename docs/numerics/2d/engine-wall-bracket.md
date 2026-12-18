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

Duty per leg, mechanism split, and the surface temperature the gas met (`gates.json`, `bracket[i]`; every block below is republished from the artefact by `publish_bracket_results.py`, so no measurement here is hand-typed):

<!-- BEGIN TABLE duties -->
radiating:       duty 0.5707 MW, conduction 0.1430 MW, radiation 0.5624 MW, film 0.0000 MW
filmcooled:      duty 0.8647 MW, conduction 0.1400 MW, radiation 0.5448 MW, film 0.4081 MW
regenerative:    duty 0.8119 MW, conduction 0.1235 MW, radiation 0.5472 MW, film 0.3583 MW
conjugate:       duty 0.6249 MW, conduction 0.0738 MW, radiation 0.5124 MW, film 0.2124 MW
<!-- END TABLE duties -->

<!-- BEGIN TABLE surfaces -->
radiating:       duty 0.5707 MW into a 400 K wall, surface 400.0 K, settled 400.0 K
filmcooled:      duty 0.8647 MW into a 400 K wall, surface 400.0 K, settled 400.0 K
regenerative:    duty 0.8119 MW into a 400 K wall, surface 795.5 K, settled 779.6 K
conjugate:       duty 0.6249 MW into a 400 K wall, surface 1957.0 K, settled 1921.0 K
<!-- END TABLE surfaces -->

<!-- BEGIN TABLE regenerative-surface -->
wall-regenerative  duty 0.8119 MW into a 400 K wall
                     (conduction 0.1235 MW, radiation 0.5472 MW, film 0.3583 MW)
                   wall surface 795.5 K, averaged over the wall's 22.887 m of perimeter
<!-- END TABLE regenerative-surface -->

<!-- BEGIN TABLE report-line -->
wall duty: 0.8647 MW leaving the gas into a 400 K wall
  conduction 0.1400 MW
  radiation  0.5448 MW
  film       0.4081 MW
<!-- END TABLE report-line -->

Radiation dominates conduction about fourfold at these temperatures. A coolant-backed wall floats above its coolant because some temperature difference is what drives heat inward at all; pinning it to the stated 400 K would erase the distinction the last two legs exist to measure.

The gate contracts (`cases/engine-wall-bracket/gates.py`): adiabatic draws no heat; cooled walls draw heat; the coolant legs' duties differ (the liner's series resistance is real); the conjugate inner surface runs hotter than the bare wall's; each cooled leg's mass flow matches the choked relation on the chamber state that leg actually produced. That last contract replaced the fixed-chamber assumption the audit at `WALL_DIVERGENCE_AUDIT.md` withdrew. At fixed total pressure a cooler chamber passes less mass while the throat static pressure barely moves; the wall removes energy, so $p_0$ falls with $t_0$ and the effects partly cancel. Choking remains the sensitive observable, moving roughly as

$$\dot m = \frac{A^* p_0 \sqrt{\gamma}}{\sqrt{R}\,\sqrt{t_0}}$$

The gate checks the wall's measured duty against a bulk-temperature-drop prediction of the mass-flow shift; a contrast disagreeing with its own prediction by more than a factor of three fails.

## How the flow is measured

The march does not converge: residual stagnates near 3.29 against a 1e-10 target, and stopped-on-time means no number here inherits a convergence guarantee. The throat's choked mass flow swings about 6 percent trough-to-peak during the run, settling well under one percent across the final fields the judgement uses.

There is a common motion in the chamber, and the first reading of it was wrong. It is not a periodic orbit (the step-250/step-3750 byte-repeat claim was a comparison artifact; the fields differ), and the wall is not driving it: the mode is common to every leg and the wall's departure is measured against the adiabatic reference leg by leg. What is left is a chamber mode. Frequency and phase are properties of the chamber; the amplitude riding on them belongs to each march, so the mode is a warning, not a correction. Subtracting a fitted trajectory would replace a measured series with a modelled one, and the bracket does not do it. The wall's imprint stays under the mode's own amplitude across the whole period plateau, so the central claim survives anywhere in the valley.

<!-- BEGIN TABLE mode -->
the chamber's mode: period 7085 steps, phase coherence 0.9977, explains 7.2 percent of the throat variation, worst cross-leg prediction 0.27
the mode's own amplitude on the throat: 0.417 percent at its widest
the wall's imprint on the throat: at most 0.206 percent, against the mode's 0.417 percent
the period's own tolerance: 6709 to 7531 steps hold the fit within 1.0 percent of its best, and the ring stays between 0.388 and 0.418 percent across them
<!-- END TABLE mode -->

![the chamber's common mode, and the evidence that it cannot be removed](../../img/engine-wall-bracket-mode.png)

Receipts: `gates.json` `shared_mode`.

## What counts as settled

Every leg's absolute level drifts: chamber total pressure rises through the whole march in every leg at once, and judged on its own level every leg fails stationarity, the adiabatic reference included. That is the chamber charging itself (integrated gas mass climbs 1.7-1.9 percent in every leg alike), not the walls. So the bracket settles on what each wall changes: the departure from the adiabatic leg at the same saved field, normalised against its level. Field-to-field the subtraction is exact; all five legs share saved-field numbering.

Four cooled legs against the reference over three core bulk observables is twelve screens. A naive two-sigma slope test applied twelve times rejects a wholly settled bracket about half the time, so tolerance is Bonferroni-corrected across the family and drawn from a student-t distance carrying the window's degrees of freedom. Slope error bars are widened for serial correlation before comparison. The window is DECLARED (last fourteen of sixty-three saved fields, covering the final 0.386 ms), which removes window-shopping from the family; its length was chosen while examining this campaign, so it is a registered horizon for later runs, not one justified independently of the data it judges. The realised error rate is measured, not inferred (calibration.json; the null removes linear drift but preserves residual structure, so it is a rejection rate for that named null, not a general false-alarm probability). An earlier rotate-each-series construction kept the embedded secular trend and changed the answer by an order of magnitude; both constructions sit behind `--null`. Neither number licenses "five percent chance of false settlement". What is earned: a stated clearing margin, a measured false-certificate rate under a named null, and a measured power curve.

<!-- BEGIN TABLE screen -->
screens run: 12, over a window of 14 saved fields (49 to 63)
slope tolerance: 3.53 standard errors, bonferroni-corrected over the family
unsettled secondary screen: wall-filmcooled/near_wall_t: the drift biases the mean by 0.140%, more than the 0.128% noise around it
unsettled secondary screen: wall-regenerative/near_wall_t: the drift biases the mean by 0.196%, more than the 0.085% noise around it; the trend stands 6.6 standard errors from flat (tolerance 3.5)
<!-- END TABLE screen -->

<!-- BEGIN TABLE calibration -->
surrogates built: 400, of which 306 were declined, a decline rate of 0.7650
windows the search chose: [14]
smallest drift detected at 0.2 percent, against a target of 0.8
<!-- END TABLE calibration -->

Bulk contrasts clear tolerance with room to spare. Physically: a cold wall relaxes its own surface on its own thermal timescale, so near-wall gas keeps feeling the grip sharpen while the bulk has taken the mean change; the secondary near-wall screens report separately so that neither hides the bulk result nor vetoes a correct bracket.

<!-- BEGIN TABLE settlement -->
radiating:       near-wall departure -50.678 K against the adiabatic reference
filmcooled:      near-wall departure -71.384 K against the adiabatic reference
regenerative:    near-wall departure -62.690 K against the adiabatic reference
conjugate:       near-wall departure -52.765 K against the adiabatic reference

The bracketing settlement criterion is met.
<!-- END TABLE settlement -->

Near-wall departure from the adiabat against duty-implied cooling (`duty_scale_effect` vs `near_wall_t_paired_contrast`):

<!-- BEGIN TABLE cooling -->
radiating:       implied 45.6 K, measured 50.7 K, difference 5.1 K
filmcooled:      implied 69.0 K, measured 71.4 K, difference 2.3 K
regenerative:    implied 64.8 K, measured 62.7 K, difference 2.1 K
conjugate:       implied 49.9 K, measured 52.8 K, difference 2.9 K
<!-- END TABLE cooling -->

Agreement in sign and size to within the wall-treatment spread is the strongest single evidence that the reported duty describes the wall the solver actually used. Single-field comparisons mislead here: chamber motion swings per-column differences by over a hundred kelvin between phases of otherwise equivalent legs, which is why differencing happens at the same saved field.

Detection power (`studies/power.json`, `detection_power.py`, 800 paired surrogates per amplitude, drift added to one arm only):

<!-- BEGIN TABLE powers -->

Drift spread across the whole record:

- drift, percent: detection among baseline, survival overall
- 0.005: 8.96 percent, 24.62 percent
- 0.01: 16.91 percent, 23.50 percent
- 0.02: 23.16 percent, 20.62 percent
- 0.05: 45.67 percent, 17.88 percent
- 0.1: 66.84 percent, 12.12 percent
- 0.2: 90.95 percent, 4.00 percent
- 0.5: 100.00 percent, 0.00 percent

Drift confined to the declared horizon:

- drift, percent: detection among baseline, survival overall
- 0.005: 19.02 percent, 23.25 percent
- 0.01: 49.23 percent, 16.88 percent
- 0.02: 62.84 percent, 13.88 percent
- 0.05: 96.24 percent, 2.25 percent
- 0.1: 100.00 percent, 0.00 percent
- 0.2: 100.00 percent, 0.00 percent
- 0.5: 100.00 percent, 0.00 percent
<!-- END TABLE powers -->

<!-- BEGIN TABLE power-detail -->
whole record 0.005 percent: baseline certified 212, drifted arm certified 197, withdrawn 19
whole record 0.01 percent: baseline certified 207, drifted arm certified 188, withdrawn 35
whole record 0.02 percent: baseline certified 190, drifted arm certified 165, withdrawn 44
whole record 0.05 percent: baseline certified 208, drifted arm certified 143, withdrawn 95
whole record 0.1 percent: baseline certified 193, drifted arm certified 97, withdrawn 129
whole record 0.2 percent: baseline certified 210, drifted arm certified 32, withdrawn 191
whole record 0.5 percent: baseline certified 198, drifted arm certified 0, withdrawn 198
confined 0.005 percent: baseline certified 205, drifted arm certified 186, withdrawn 39
confined 0.01 percent: baseline certified 195, drifted arm certified 135, withdrawn 96
confined 0.02 percent: baseline certified 218, drifted arm certified 111, withdrawn 137
confined 0.05 percent: baseline certified 213, drifted arm certified 18, withdrawn 205
confined 0.1 percent: baseline certified 185, drifted arm certified 0, withdrawn 185
confined 0.2 percent: baseline certified 192, drifted arm certified 0, withdrawn 192
confined 0.5 percent: baseline certified 220, drifted arm certified 0, withdrawn 220
<!-- END TABLE power-detail -->

What the horizon search would cost if allowed (`studies/search.json`, `search_multiplicity.py`): certifying a trend-free surrogate is correct behaviour, so these are discrimination rates, not type-I errors. Letting the screen pick widths accepts records the declared horizon rejects, then protects them by choosing the stretch that hides the drift. The registered horizon is stricter in both directions: fewer quiet certifications, more withdrawals once drift arrives.

<!-- BEGIN TABLE search-yield -->
On a quiet record the unrestricted scan certifies 99.25 percent of surrogates, the scan capped at the horizon's width certifies 48.25 percent, and the registered horizon certifies 25.75 percent.
<!-- END TABLE search-yield -->

<!-- BEGIN TABLE search-table -->

Drift spread across the whole record:

- drift, percent: search cost at matched width, unrestricted scan survival, registered survival
- 0.01: 9.83 percentage points, 98.75 percent, 21.75 percent
- 0.02: 8.80 percentage points, 97.00 percent, 21.75 percent
- 0.05: 12.60 percentage points, 85.25 percent, 14.50 percent
- 0.1: 14.01 percentage points, 58.25 percent, 8.00 percent
- 0.2: 11.02 percentage points, 15.00 percent, 2.50 percent

Drift confined to the declared horizon:

- drift, percent: search cost at matched width, unrestricted scan survival, registered survival
- 0.01: 12.60 percentage points, 99.00 percent, 14.50 percent
- 0.02: 13.10 percentage points, 97.25 percent, 8.50 percent
- 0.05: 6.16 percentage points, 50.50 percent, 1.75 percent
- 0.1: 0.00 percentage points, 5.25 percent, 0.00 percent
- 0.2: 0.00 percentage points, 0.00 percent, 0.00 percent
<!-- END TABLE search-table -->

![how the bracket settles on each wall's own effect](../../img/engine-wall-bracket-settlement.png)

## Density climb is contraction, not a leak

Peak density rises over the march in every leg (`record/*/steadiness.csv`, published below). Read naively that says four walls charge the chamber. The chamber's own total says otherwise: it starts below equilibrium and charges as it proceeds, and paired against the adiabat at the same saved field the part the wall alone contributed is a fraction of a percent of chamber mass; a wall booking mass the reference did not would show up there and nowhere else. Cooler gas at the same pressure is denser: the gas under the densest cell cooled by the hundreds of kelvin the track column reports. That fall is what the old buggy solver lacked, and it is what tells a cold wall apart from a leaky one. Peak temperature has flattened for every leg, placing the drift in the bulk rather than the flame.

<!-- BEGIN TABLE density -->
adiabatic:       peak density climbs 0.38 percent over the march (-0.0308 then 0.0015 percent per thousand steps), cooling 13.4 K under the peak, chamber mass drifts +1.69 percent, wall's departure +0.000 percent of the chamber's mass
radiating:       peak density climbs 7.47 percent over the march (0.5187 then 0.4113 percent per thousand steps), cooling 194.1 K under the peak, chamber mass drifts +1.81 percent, wall's departure +0.103 percent of the chamber's mass
filmcooled:      peak density climbs 10.92 percent over the march (0.8560 then 0.5256 percent per thousand steps), cooling 264.9 K under the peak, chamber mass drifts +1.86 percent, wall's departure +0.139 percent of the chamber's mass
regenerative:    peak density climbs 10.34 percent over the march (0.7848 then 0.4967 percent per thousand steps), cooling 202.6 K under the peak, chamber mass drifts +1.86 percent, wall's departure +0.144 percent of the chamber's mass
conjugate:       peak density climbs 7.90 percent over the march (0.6398 then 0.4120 percent per thousand steps), cooling 164.5 K under the peak, chamber mass drifts +1.82 percent, wall's departure +0.107 percent of the chamber's mass
<!-- END TABLE density -->

![how each leg behaved against the clock](../../img/engine-wall-bracket-steadiness.png)

Primary observable, throat choked mass flow, measured against each leg's own choked-relation prediction (`gates.json` `mass_flow_paired_contrast`, `predicted_effect`):

<!-- BEGIN TABLE mass-flow -->
radiating:       measured 0.064 percent, predicted 0.190 percent, prediction error 0.127 percent
filmcooled:      measured 0.206 percent, predicted 0.303 percent, prediction error 0.097 percent
regenerative:    measured 0.123 percent, predicted 0.260 percent, prediction error 0.137 percent
conjugate:       measured 0.095 percent, predicted 0.215 percent, prediction error 0.120 percent
<!-- END TABLE mass-flow -->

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