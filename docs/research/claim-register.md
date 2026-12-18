---
title: Claim register
---

Every quantitative claim the published docs make, and the artifact that
produces it. Measured = read off a marched field or run log; gated = a shipped
script re-measures it against a stored reference within tolerance; provisional
values are drafts held out of publication; published reference = external paper.

## Aeroshell station sweep

Figures and narrative: `research/results.md`, `numerics/foundations/equilibrium-air`. Numbers live here.

| claim | value | source | state |
|---|---|---|---|
| station count | four, 30.0 to 42.5 km | `cases/aeroshell-h*-a22.5` | measured |
| angle of attack | 22.5 degrees | case files | measured |
| grid | 320x176 | case files | measured |
| march end time | 15 ms | run logs | measured |
| wall temperature | 300 K | case files | measured |
| grids tested against the wall-treatment defect | 120x66 and the native 320x176 | the station re-march | measured |
| density ratio, peak p, max T per station | 11.26 / 3.58e5 / 5079 and peers | `cases/aeroshell-station/gates.py` | gated |
| lift-to-drag per station | 0.318 / 0.341 / 0.330 / 0.329 | run logs | gated |
| peak wall flux per station | 0.0150 / 0.0260 / 0.0441 / 0.0766 MW/m^2 | run logs, shared estimator | gated |
| where the applied peak sits | hottest wall-adjacent cell, 5014 K vs field max 5079 K | the marched field | measured |
| peak gradient against the reported flux | consistent with air conductivity over one cell | the marched field | measured |
| station steps and wall time | 1398 to 2647 steps, 113 to 271 s | run logs | measured |

Gate holds these against `reference.json` within 12% (fluxes), 6% (forces);
the reference regenerates from a fresh sweep, never hand-edited.

## Trim anchor

Narrative: `research/results.md`.

| claim | value | source | state |
|---|---|---|---|
| grid and wall | 384x192, 1600 K radiation-equilibrium wall | `cases/aeroshell-capsule-trim` | measured |
| march length | 1804 steps to t = 2 ms | run log | measured |
| peak surface pressure | 0.959 MPa at (1.549, 1.281) | run log | measured |
| maximum field temperature | 25670 K | run log | measured |
| peak wall heat flux | 0.575 MW/m2 | run log, shared estimator | measured |
| C_D and L/D | 0.3894 and 0.3201 | run log | measured |

## Catalytic wall accommodation

Series table and figures: `numerics/foundations/catalytic-walls`. Peak flux is
withheld at every setting. The wall flow is out of the continuum range
(gradient-length Kn peaks 937 fine / 134 coarse; >10% of cells above
breakdown). Halving the cell drops the peak sevenfold in Kn and from 4.89 to
1.23 MW/m2 -- resolution moves the number but does not clear the threshold.

| claim | value | source | state |
|---|---|---|---|
| non-catalytic / fully-catalytic peak wall flux, amplification | withheld | the two shipped runs | withheld |
| where the applied peak sits | face at (0.963, 0.315), 18342 K (field max 18791 K) | run log + field | measured |
| first-row temperature nose / shoulder / lee | 6678 / 8586 / 11233 K | marched field | measured |
| accommodation series | 3.746, 3.820, 3.895, 4.230, 4.893 MW/m2 at eta 0..1 | five sweep run logs | model study |
| amplification across the ladder | 1.306 at full accommodation | same | model study |
| endpoints against shipped pair; monotonicity | reproduced exactly; peak grows with eta | case-directory gate | gated |
| march peaks, two wall conditions | 3.75 non-catalytic / 4.89 fully catalytic MW/m2 | two run logs | withheld |
| cell temperatures beside the peak | 16137 above, 13180 beside, 18791 below K | marched field | measured |
| conductivity near wall | gradient-length Kn peaks 10.1 / 11.3 % cells above breakdown (fine / coarse) | probe at two resolutions | measured |
| conductance | Wilke mixture of RP-1232 species conductivities | `species_props.rs` | measured |
| earlier constant-conductance (4.93 W/m.K) claim, boundary-cell attribution | withdrawn; hot region smooth over several cells | review | withdrawn |

The old 0.240 / 1.216 MW/m^2 pair came from an outside reporter using a
closure temperature the march never used; not comparable with the march's
own peak, do not cite.

## Stagnation heating gate

Narrative: `research/results.md`; bands: `numerics/foundations/fay-riddell`.

| claim | value | source | state |
|---|---|---|---|
| edge plateau rho, T, p | 2.3e-4 kg/m3, 5040 K, 505 Pa | `cases/cylinder-stagnation-fay` | gated |
| converged conductor band | 10.7 to 11.2 W/cm2 | refined 132x98 mesh | gated |
| spread of settled band | 0.5 W/cm2 | same | gated |
| corrected closed form | 10.69 W/cm2 | CEA mixture transport at edge state | computed |
| agreement | within 5%, closed form at lower band edge | band vs closed form | computed |

`gates.py` recomputes the plateau, both bands, and the mean/ratio, and
cross-checks the committed series against the run's chunk table.

## Dissociating nitrogen cylinder

Narrative: `research/results.md`; fields: `numerics/foundations/five-species`.

| claim | value | source | state |
|---|---|---|---|
| shock standoff | 0.30 m | `cases/cylinder-m20-park5` | gated |
| stagnation-line peak T | 15.3 kK | same | gated |
| stagnation-line N mole fraction | 0.34 | same | gated |
| peak N mass fraction | 0.50 | same | gated |
| drag (eta=1 / non-catalytic) | Cd 1.904 / 2.431 | `drag_report.py`, 400x200 VTKs | measured |
| far field flown vs declared | 220.0 K, 0.890 Pa, M20 vs 220 K, 0.89 Pa, M20 | gate in case dir | gated |

Surface-integrated drag picks up post-shock pressures where the wrapped shock
crosses surface cells; measurement-limited, not citable. The far-field repair
(uniform seed carried air energy into a pure-N2 march; supersonic inflow put
boundary pressure in the internal-energy slot) left standoff and peak
fraction unchanged, peak T +0.8 kK. Gate reads `samples.csv`, so claims check
without re-marching.

## Nozzle cold flow

Narrative: `research/results.md`; figures: `numerics/2d/nozzle-cold-flow`.

| claim | value | source | state |
|---|---|---|---|
| pe/pt = 0.89 exit p and Mach | 0.874 vs 0.890, 0.372 vs 0.411 | `cases/nozzle-cdv` | gated |
| pe/pt = 0.16 exit Mach and mass-flux spread | 1.742 vs 1.854, 0.07% | same | gated |
| pe/pt = 0.75 shock stand-off | x ~ 6 vs 1D 7.56 | same | gated |

## Scheme-width spatial composition

Published in `numerics/2d/spatial-chemistry.md`.

| claim | value | source | state |
|---|---|---|---|
| species in gated spatial composition | 53 | `cases/spatial-chemistry/gates.py` | gated |
| methane transferred across one planar step | 0.195 mass fraction | same | gated |
| least-positive species fraction after step | 0.0045 | same | gated |
| worst cell composition-sum error | 3.775e-15 | same | gated |
| nine-species scheme through same interface | accepted unchanged | `chem_spatial` tests | gated |
| li-2004 <-> gri30 conversion by symbol | lifts all 9 losslessly, rejects restriction with gri-only mass | `chem_convert` tests | gated |

## Spatial reactions

Published in `numerics/2d/spatial-reactions.md`.

| claim | value | source | state |
|---|---|---|---|
| cells advanced on spatial pass | 4 of 4, none deferred | `reaction_gate.py` | gated |
| worst relative error vs 0-D reactor step | 7.153e-12 | same | gated |
| worst composition-sum error after pass | 1.110e-16 | same | gated |

Both sides run the same `backward_euler_step`; match exact up to rounding,
gate asserts < 1e-9.

## Per-cell reaction-set selection

Published in `numerics/2d/spatial-selection.md`.

| claim | value | source | state |
|---|---|---|---|
| mean evolved species per cell | 7.6 of 53 | `selection_gate.py` | gated |
| worst major-species divergence vs dense | 7.063e-08 relative | same | gated |
| worst temperature divergence vs dense | 7.260e-05 relative | same | gated |

Freezing is on the state vector only; rates still see all 53 species.

## Feed-system tanks

Optional `physics.tank_feed` stanza steps the west reservoir's stagnation
state once per march step against chamber inlet pressure; without it the
historic constant reservoir runs unchanged.

| claim | value | source | state |
|---|---|---|---|
| choked blowdown step mass | choked-nozzle flux x area x dt | `feed_system` tests | gated |
| polytropic invariant p/rho^n | preserved to 1e-9 relative over 100 steps | same | gated |
| drawn-mass accounting | sum dm equals level drop to 1e-9 | same | gated |
| coupled smoke march | 23 steps, 2.489e-5 kg of 1.857e-2 kg fill, p_t 1.200e7 -> 1.198e7 pa | chamber-tank run log | measured |
| tank law replays to marched record | all rows match replay to 0.0 relative; flux regime to 1.8e-13; invariant 2.3e-15 | `cases/tank-feed` gate | gated |
| reservoir drains against chamber | 7.716061e-3 kg of 3.0e-2 kg over 1530 steps, 1.86588e7 -> 1.32552e7 pa; choked 428 steps, unchoked 1102 | same | gated |

## Threaded slab-parallel chemistry

| claim | value | source | state |
|---|---|---|---|
| slab-parallel selected source, 257 cells x 53 species, vs serial | 13,621 of 13,621 entries bitwise | `par_slabs_gate.rs` | gated |
| worst composition-sum drift after threaded pass | 1.11e-16 | same | gated |
| slabs | 4 on 4 threads, contiguous | same | gated |
| mpi slab carve/assemble | identical round trip across uneven splits; interleaved pack lossless | `partition` tests | gated |
| mpi 2t plane parity vs serial substep | 0 differing bits of 4096, np=1..5; conserved planes also zero | `cases/mpi-parity/gates.json` | gated |
| mpi 2t split restart | all five planes bit-identical, np=1..4 | same | gated |

Valid because per-cell chemistry depends only on its own state.

## Chamber-throat thrust statement

| claim | value | source | state |
|---|---|---|---|
| exit-plane thrust | 9791 N | `cases/chamber-throat/thrust.json` | gated |
| thrust coefficient Cf | 1.102 | same | gated |
| specific impulse | 264 s | same | gated |
| exit flux Mach | 1.68, supersonic | same | gated |
| marched min throat area vs contour | 1.2566e-3 vs 1.3338e-3 m2 (-5.79%, staircase faces, 110x40) | settled profile.csv vs contour | measured |

## Blown-in film injection

Published in `numerics/2d/film-injection.md`.

| claim | value | source | state |
|---|---|---|---|
| coolant admitted under no-temperature wall | 5.027e-05 kg/ms | `cases/film-injection/gates.py` | gated |
| reported coolant mass flow | 0.050265 kg/s | same | gated |
| chamber gain vs film booking | 1.213e-15 relative | same | gated |
| film area on gated wall | 0.010053 m2 | same | gated |
| nitrogen fraction in receiving cell | 0.029762 | same | gated |

Gate drives solver's own wall application through the same film enumeration;
published mass flow is the mass the chamber took.

## Engine wall condition bracket

Published in `numerics/2d/engine-wall-bracket.md` and
`numerics/2d/conjugate-engine-walls.md`.

| claim | value | source | state |
|---|---|---|---|
| legs marched on contour | adiabatic, radiating, film-cooled, regenerative, conjugate | `wall-*.toml` | measured |
| fields saved per leg | 63, step 250 to 15750 | `record/*/fields.csv` | measured |
| net wall duty (whole march / settled window) | radiating 0.5707/0.5550; film 0.8647/0.8353; regen 0.8119/0.7870; conjugate 0.6249/0.6128 MW | `gates.json` | gated |
| channel magnitudes conduction/radiation/film | rad 0.1430/0.5624/0; film 0.1400/0.5448/0.4081; regen 0.1235/0.5472/0.3583; conj 0.0738/0.5124/0.2124 MW | same | gated |
| adiabatic reference duty | exactly zero in every channel | same | gated |
| choked mass flow, all legs | 3.832-3.840 kg/s (0.030-0.057%) | same | gated |
| paired mass-flow departure from adiabat | <= 0.206% (film leg) | same | gated |
| chamber ring amplitude on throat | 0.417% largest (adiabatic leg) | same | measured |
| chamber mode | period 7085 steps, coherence 0.998, 7.2% of throat variation | same | measured |
| period tolerance | 6709-7531 all within 1% of best objective | same | measured |
| weakest cross-leg prediction of chamber mode | 0.273 | same | measured |
| settlement screens | 12 core pass over last 14 of 63 fields, slope tolerance 3.53 SE | same | gated |
| surrogate null decline rate | 0.765 over 400 detrended rotations | studies/calibration.json | measured |
| unsettled secondary screens | near-wall temperature, film and regen legs | same | gated |
| gas inventory drift | 1.69-1.86%, every leg alike | same | measured |
| screen power at 0.2% whole-record drift | 90.95% of baseline-certified pairs; 0 of 800 escape at 0.1% | studies/power.json | measured |
| cost of self-chosen window | 8.80-14.01 pp extra misses at weak drifts | studies/search.json | measured |

Channels are path magnitudes; net duty is what the gas actually gave up --
registered separately. Three cautions stand. Near-wall temperature drift on
film/regen legs exceeds noise; absolute mass flow inherits chamber-ring
uncertainty (claims rest on the paired contrast, not the absolute); horizon
length was chosen during this campaign, registered for later runs rather than
independently justified. Period is quoted as a plateau centre, not precise.

## Scale and momentum

Not published, tracked so the distinction is explicit.

| quantity | note |
|---|---|
| axial skin friction, wave drag | not modeled; L/D is axisymmetric result only |
| free-electron precursor | not modeled |
| compressible base pressure | cavity plume fills wake, base = freestream |
| centrifugal correction | none; axisymmetric without swirl |
| induced drag | not computed |

## Equilibrium-air closures

Cells read the CEA table; legacy face fits read the older surface fit. Both
live in the same marches, held to a shared tolerance.

| claim | value | source | state |
|---|---|---|---|
| agreement over campaign envelope | median ~5%, p90 ~10% | `closure_tests.rs` | gated |
| envelope | 1.4e5-3e7 J/kg, 1e-4-1 kg/m3 | same | measured |
| hot-corner divergence above 3e7 J/kg | median ~24% | same | gated |
| cold states below 1.4e5 J/kg | outside shared domain (CEA floors at 200 K) | table limits | measured |
| legacy p-to-energy inversion | misses up to 100% at p90 of envelope | lattice measurement | measured |

Gate keeps the closures tied so a change turns it red instead of quietly
moving a published number. Last row is why the legacy inversion is confined
to case initialization. The march reads the closure, never inverts it.

## NACA 2412 wall-treatment study

Published in the README cut-cell section. Campaign trees under `plans/` are
gitignored; the durable receipts are frozen in `cases/naca2412-wall-study/`
(settled.csv, h50-series.csv, PROVENANCE.md).

| claim | value | source | state |
|---|---|---|---|
| settled coefficients, cut lanes | C_D/C_L/L_D = 0.182/1.186/6.53 (h100), 0.115/0.953/8.33 (h200), 0.175/1.091/6.24 (h400), 0.1806/1.185/6.56 (h50) | settled.csv final rows | measured |
| h50 marquee scale | 2572x876 = 2,253,072 cells, 34 chunks, 10.4 h wall | PROVENANCE.md, campaign ledger | measured |
| convergence verdict rule | residual <= 30 held through a 500-step streak AND \|dC_D\|, \|dC_L\| < 2% across the chunk boundary | ledger CONVERGED rows quoted in PROVENANCE.md | measured |
| staircase contrast | never reached the bar at any resolution; h400 stair ends with C_L -0.0718, residual 56.7 | settled.csv verdict rows | measured |
| scheme caveat | first-order magnitudes shift with grid (C_D 0.115-0.182 band); compare within one scheme only; no experimental validation attached | settled.csv spread | stated limitation |

## u+ checkerboard filter, skin-friction cross-check

Published in `research/uplus-checkerboard.md` ("Follow-up: the
experimental cross-check"). Analysis-only follow-up on PR #30's ablation
pair: frozen t = 6.0 dumps distilled into `cases/uplus-validation/` with md5
receipts; every number below re-measures from those CSVs through
`analyze.py`, pinned bitwise by `cases/uplus-validation/gates.py`.

| claim | value | source | state |
|---|---|---|---|
| sim Re_theta envelope at t = 6.0 | 302.7 / 515.8 / 820.9 (filtered arm), virtual leading edge x = -0.2 | coverage_envelope.csv | measured |
| profile admissibility split | filtered 3/3 stations admissible; unfiltered 1/3 (downstream column overshoots U_inf by 30%, theta < 0) | coverage_envelope.csv | gated |
| u+ band score, mid-station | 0.2078 unfiltered vs 0.0260 filtered (8x reduction) | sim_stations_t6.csv | gated |
| local cf ratio on/off at t = 6.0 | +9.9% / +27.0% / -11.0% at the three stations | comparison_t6.csv | gated |
| filtered cf vs ITTC-57 line | 1.11 / 1.13 / 1.22x — tight cluster above the line | comparison_t6.csv | gated |
| unfiltered cf vs ITTC-57 line | straddles 0.89 .. 1.37x, scatter tracking band score | comparison_t6.csv | gated |
| settle contrast, t >= 3 window | unfiltered mid falls 16.9% monotonically, downstream swings 23.5% with 2 sign flips; filtered stations hold inside 0.1% / 8.1% / 12.9% peak-to-trough | settle_summary.csv | gated |
| staged reference coverage | T3A overlaps numerically only (in-band H >= 2.5, transitional); Princeton Smith & Smits starts at Re_theta 4601, above the sim ceiling | ref_t3a.csv, t3a_overlap.csv | measured |
| absolute level | both arms sit 11..22% above an extrapolated correlation; no fully turbulent ZPG experiment reaches this band | comparison_t6.csv, t3a_overlap.csv | stated limitation |

The gate pins direction and bands, not accuracy: filtering moves cf out of
artifact-driven scatter, but nothing staged closes the absolute level here.
That row stays open until a lower-mu or longer-plate march lands inside the
Smith survey band (Re_theta ~5k-13k), or a low-Reynolds turbulent reference
set is staged.