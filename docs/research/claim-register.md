---
title: Claim register
---

Every quantitative claim + the artifact producing it. measured = from a marched field/run log; gated = shipped script re-measures vs stored reference within tolerance; provisional = draft/unpublished; published reference = external paper.

## Aeroshell station sweep

Narrative: `research/results.md`, `numerics/foundations/equilibrium-air`.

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

Gate holds these against `reference.json` within 12% (fluxes), 6% (forces); reference regenerates from a fresh sweep, never hand-edited.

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

Series/figures: `numerics/foundations/catalytic-walls`. Peak flux WITHHELD: wall flow outside continuum (Kn peaks 937 fine/134 coarse; >10% cells above breakdown). Halving cell drops peak 7x in Kn and 4.89->1.23 MW/m2.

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

Old 0.240/1.216 MW/m^2 pair: closure temperature march never ran; not comparable, do not cite.

## Stagnation heating gate

Narrative: `research/results.md`; bands: `numerics/foundations/fay-riddell`.

| claim | value | source | state |
|---|---|---|---|
| edge plateau rho, T, p | 2.3e-4 kg/m3, 5040 K, 505 Pa | `cases/cylinder-stagnation-fay` | gated |
| converged conductor band | 10.7 to 11.2 W/cm2 | refined 132x98 mesh | gated |
| spread of settled band | 0.5 W/cm2 | same | gated |
| corrected closed form | 10.69 W/cm2 | CEA mixture transport at edge state | computed |
| agreement | within 5%, closed form at lower band edge | band vs closed form | computed |

`gates.py` recomputes plateau, both bands, mean/ratio; cross-checks committed series vs run chunk table.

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

Surface drag picks up post-shock p where wrapped shock crosses surface cells: measurement-limited, not citable. Far-field repair left standoff/peak-fraction unchanged, peak T +0.8 kK. Gate reads `samples.csv`.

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

Both sides run the same `backward_euler_step`; match exact up to rounding, gate asserts < 1e-9.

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
| reservoir drains against chamber | 7.716061e-3 of 3.0e-2 kg, 1530 steps; p_t 1.86588e7->1.32552e7 Pa; choked 428, unchoked 1102 | same | gated |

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

Gate drives solver's own wall application via same film enumeration; published mass flow = mass chamber took.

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

Channels = path magnitudes; net duty = what gas gave up. Cautions: near-wall T drift on film/regen exceeds noise; absolute mass flow inherits ring uncertainty (claims rest on paired contrast); horizon registered this campaign; period = plateau centre.

## Combustion stability: the driven rung

The bracket's adiabatic leg driven at its own ring frequency (1200 Hz,
re-derived from the 7085-step ring at this record's 1.1864e-7 s/step =
1189.6 Hz), 1% of pt for one period, then off. The zero-amplitude half
is a Rust bit-identity gate; the driven half is the case record. Design
and literature anchor: `research/combustion-stability-method`.

| claim | value | source | state |
|---|---|---|---|
| zero-amplitude forcing is the unforced march | a=0 restart bitwise equal to unforced; a=0.01 differs (drive active); 4399/4400 cells off seed | `crates/nufor-cli/tests/combustion_stability_gate.rs` | gated |
| drive contract | committed factor matches the solver's modulation rule to 5e-10 inside the on-window, exactly 0 outside; on-window = 1.0000 periods | `cases/combustion-stability/gates.py` | gated |
| bounded driven response | mdot 0.944..1.003 of the 3.836 kg/s choked baseline over the whole record (low end = startup transient, gated not argued away) | same | gated |
| growth-rate sign at the ring | decay: off-tail trailing 12 qualifies, noise 0.278%, drift 0.128%, slope 1.05 sigma vs 2.0 | same | gated |
| settle on the unforced leg | settle check fires step 52, twice independently (19.3 s, 19.7 s wall), decision mode | `cases/combustion-stability/receipts/settle/` | measured |
| lock-in at the drive frequency | 0.887% of the on-window mean, phase -48.9 deg; transient-free late window 0.15..0.34%, at the unforced ring level; one period, not a resonant gain | `cases/combustion-stability/receipts/driven.json` | measured |
| driven chamber ring frequency | withheld: the sweep ran (1200/2400/3600 Hz) and the response stays at the chamber's own broadband level at every frequency, best SNR 0.56 vs the 2.0 threshold; still unresolvable at a=1% drive | `cases/combustion-stability/receipts/sweep/sweep.json` | withheld |
| fitted n-tau pair | withheld: the sweep found no resonant peak to fit (gain flat 0.051..0.087, phases scattered); resolving it needs a separate higher-amplitude or longer-record study | same | withheld |
| frequency-sweep transfer function | \|G\| = 0.070/0.051/0.087, phase +261/-38/+188 deg at 1200/2400/3600 Hz, a=1% drive, lock-in over >=2 clean periods | same | measured |
| sweep resolve verdict | unresolved: best SNR 0.56 vs 2.0 threshold, best \|G\| 0.070 vs median 0.070 (1.5x threshold), n-tau withheld | `cases/combustion-stability/sweep_gates.py` | gated |
| sweep negative controls fail | shuffled drive none of 50 permutations resolves (worst SNR 0.91 < 2); injected resonance recovered 0.0494 vs 0.05 kg/s, phase 32 vs 30 deg; off-resonance floor 1.06x (4x tol); Crocco round-trip exact | same | gated |
| base equivalence across the PR #62 solver change | 700-step driven restart bit-identical at 60b8635 and ba192e3 (md5 b3061097); the PR #62 diff is outside this case's BC path | `cases/combustion-stability/PROVENANCE.md` sec 8.5 | gated |

Cautions: the on-window lock-in includes the startup transient and
overstates the steady response; the off-resonance control is not
resolvable at one period (Fourier resolution 1/T = 1200 Hz). The sweep's
lock-in is detrended to remove the chamber's common-mode seed-relaxation
drift; the verdict is unresolved with or without that detrend. The ring is
bulk- or feed-coupled; no fundamental longitudinal mode is identified here.
No published mode frequency exists for
this geometry, so the mode comparison stays own-derived.

### Combustion stability: the high-amplitude rung (a = 3% / 5%)

The same driven contract at the goal owner's commissioned amplitudes (3%
headline, 5% nonlinear-probe bracket) at 1200/2400 Hz with 4 clean periods
each. PROVENANCE.md section 9.

| claim | value | source | state |
|---|---|---|---|
| ha transfer function | \|G\| = 0.0655/0.0516 (a=3%) and 0.0723/0.0559 (a=5%) at 1200/2400 Hz, phase +255/-87 and +263/-86 deg, lock-in over 4 clean periods | `cases/combustion-stability/receipts/ha-sweep/ha{3,5}/sweep.json` | measured |
| ha resolve verdict | unresolved at both amplitudes: ha3 best SNR 1.40 < 2.0; ha5 ring SNR 2.25 >= 2.0 but peak fails (\|G\| 0.0723 vs median 0.0641, 1.13x < 1.5x); SNR scales with amplitude (ratio 1.61 vs 1.67), not a resonance | same | gated |
| ha harmonic check: 5% linear | harmonic amplitudes amplitude-invariant across 3%->5% (h2 0.00126->0.00129, h3 0.00049->0.00044 kg/s at 1200 Hz): broadband floor, not distortion products; 5% does NOT saturate nonlinearly; response linear over the commissioned range | same + `cases/combustion-stability/PROVENANCE.md` sec 9.2 | measured |
| fitted n-tau pair, ha rung | withheld: 2-point Crocco fit degenerate, phase intercept ~500 deg off pi/2 at both amplitudes; a 3+-point sweep at a=5% or a longer record would resolve | same | withheld |
| a=5% bracket, 3 points | withheld on a non-degenerate fit: {1200, 2400, 3600} Hz at a=5%, best SNR 2.25 (ring, amplitude scaling) but peak fails (\|G\| 0.0723 vs median 0.0630, 1.15x < 1.5x); 3-point phase line incoherent (residuals to 234 deg, fitted tau -10.6 us unphysical, intercept 53.6 deg off pi/2) | `cases/combustion-stability/receipts/ha-sweep/ha5/sweep.json`, `PROVENANCE.md` sec 10 | withheld |
| a=5% longer record, 1200 Hz | SNR leg passes (2.289 >= 2.0) on the doubled window shrinking the floor, peak leg passes trivially (single point: median = best \|G\| 0.0719); lock-in 0.013861 kg/s, 0.2% off section 9's record, so the longer window does not reveal a resonance; n-tau stays withheld on a structural ground (one frequency, Crocco fit needs >=2) | `cases/combustion-stability/receipts/ha-sweep/ha5-longer/sweep.json`, `PROVENANCE.md` sec 11 | gated |

## Ramjet flowpath (rung 3)

Settled supersonic-inflow flowpath: inlet diffusion + reacting core + C-D
nozzle, euler_axi (the planar combustion lane carries no solid restore;
deviation logged in the case PROVENANCE). Anchors: feasibility note #58,
bare duct #60/#62 (net drag -1894 N; this case adds the nozzle).

| claim | value | source | state |
|---|---|---|---|
| net thrust | +288.934 N positive (gross 3535.756 N, ram 3246.822 N, Isp 2165.07 s on fuel flow); continuity caveat: the posted exit-vs-inlet mdot gap 0.5234 is a reference artifact (col 0 = inlet-shock column, subsonic at 15x freestream p); interior conserves mdot to 2.65%, exit matches interior mean to 0.62% | `cases/ramjet-flowpath/gates.py` (thrust.json re-derived bit-exactly, sign asserted) | gated |
| exit supersonic, reacted | exit flux mach 1.596; OH max 0.035, exit H2O 0.045, N2 held at fill, species sums to 1 | same | gated |
| energy ledger | bounded/partial, does NOT close like #62's 2.8e-5: h0 rises 38.5% freestream->col 0 (localized at the supersonic-inflow BC vs the shocked subsonic lip), col 0->exit flat 0.86% | `cases/ramjet-flowpath/receipts/audit.json`, re-derived bit-exactly by gates.py | gated (bounded verdict) |
| settledness | quasi-steady at 8000 steps: tail rho_ratio and p_peak spreads ~1%, not converged | `cases/ramjet-flowpath/receipts/run-log.csv`, gated | gated |
| wall heat duty | q_wall = 0 W/m^2 structural: adiabatic slip walls, inviscid, no wall temperature; not a measured heat transfer | `cases/ramjet-flowpath/receipts/wall-flux.json`, re-derived bit-exactly by gates.py | gated |
| mesh and run record | 128x18 euler_axi, r(x) contour 81 stations (inlet throat 0.052, core 0.078, nozzle throat 0.060, exit 0.100), 8000 steps in 172.7 s wall | case files + run log | measured |

## Ramjet axisymmetric (rung 3b)

Axisymmetric ramjet flowpath with cold-air reference leg: same geometry as
the planar ramjet-flowpath (rung 3), euler_axi, combustion eos li2004-h2,
supersonic inflow, slip walls. Commissioned under AUTO-GOAL v6 lane-1
2026-12-27. Adds a cold-air perfect-gas leg (chemistry off) as a control.

| claim | value | source | state |
|---|---|---|---|
| net thrust (reacting) | +270.287 N positive (gross 3548.019 N, ram 3277.732 N, Isp 2006.25 s on fuel flow); continuity caveat: col 0 = inlet-shock column (subsonic, 15x freestream p); interior conserves mdot to 2.66%, exit matches interior mean to 0.84% | `cases/ramjet-axisymmetric/gates.py` (thrust.json re-derived bit-exactly, sign asserted) | gated |
| net thrust (cold leg) | +271.659 N positive (gross 3191.932 N, ram 2920.272 N); Isp null (no fuel); exit flux mach 2.167 | `cases/ramjet-axisymmetric/receipts/thrust-cold.json`, re-derived bit-exactly by gates.py | gated |
| cold-vs-reacting discriminator | cold leg carries no combustion state; cold exit mach 2.167 > reacting exit mach 1.642 (thermal-choking signature); both legs h0 identity close row-wise | `cases/ramjet-axisymmetric/gates.py`, `receipts/audit.json` cold_vs_reacting block | gated |
| energy ledger (reacting) | bounded/partial, does NOT close like #62's 2.8e-5: h0 rises 39.9% freestream->col 0 (localized at the supersonic-inflow BC vs the shocked subsonic lip), col 0->exit flat 0.85%; cold leg shows no species state (pure perfect gas) | `cases/ramjet-axisymmetric/receipts/audit.json`, re-derived bit-exactly by gates.py | gated (bounded verdict) |
| settledness | quasi-steady at 8000 steps: tail rho_ratio and p_peak spreads <0.1%, not converged | `cases/ramjet-axisymmetric/receipts/run-log.csv`, gated | gated |
| wall heat duty | q_wall = 0 W/m^2 structural: adiabatic slip walls, inviscid, no wall temperature; not a measured heat transfer | `cases/ramjet-axisymmetric/receipts/wall-flux.json`, re-derived bit-exactly by gates.py | gated |
| mesh and run record | 128x18 euler_axi, bell diffuser contour (smoothstep throat), reacting leg 8000 steps 189.6 s wall, cold leg 8000 steps 21.7 s wall | case files + run log | measured |

## MPI hardening: planar combustion routing

Narrative: `research/mpi-hardening.md`; receipts in `cases/mpi-hardening/receipts/`
(md5 manifest `SOURCES.md5`). Pre-fix = the annular-only fortran core claimed a
planar combustion case; post-fix = rank-0 serial fallback.

| claim | value | source | state |
|---|---|---|---|
| pre-fix peak p on planar ramjet-duct at np=1 | 5.87e8 Pa vs serial 2.24e4 (~26000x); density clamped to GRIP floor 9.9e-6 | `combustion-bug-fields.json`, `before-np{1,2}.log`, `prefix-np1.log` | measured |
| pre-fix wall at np=1 (chem on) | 188-295 s vs serial 0.42 s | `comb20-np1.log`, `prefix-np1.log`, `after-serial.log` | measured |
| post-fix field vs serial | byte-identical VTK (md5 8d913cc6...) at np=1/2/4 | `combustion-bug-fields.json`, `after-np{1,2,4}.log` | measured |
| guard contract at np=2 | exit 0, notice x1, no GRIP, one march summary, one report, field == serial; serial carries no notice | `crates/nufor-cli/tests/mpi_cli_comb_planar_guard.rs` | gated |
| body-lane scaling (station probe, 3 repeats) | np=1 36.50 s; np=2 1.82x; np=4 2.17x; np=8 1.64x | `scaling-body.json` | measured |
| planar serial throughput (li2004, blast-seeded, 100 steps) | 120x16: 3.06 s (0.031 s/step); 480x64: 47.85 s (0.479 s/step), best of 3 | `planar-combustion-bench.json` | measured |
| annular MPI kernel throughput class (lifted-y0 probe, 3 steps) | 120x16: 6.44 s/step np=1 (5.46 np=2, 3.33 np=4); 480x64: 96.3 s/step; GRIP lines at every rank count | `planar-combustion-bench.json`, `planar-combustion-ann-grip.log` | measured |
| planar guard fallback cost at np=2 | 4.45 s vs 3.06 s serial for the same 100 steps; constant launcher tax, rank-invariant march | `planar-combustion-bench.json` | measured |
| planar kernel verdict | no-fix-with-gate: annular-only is the product shape for the MPI combustion lane; no planar Fortran kernel, metric switch, or parallel rust lane pays at current case sizes | `research/mpi-hardening.md` cost-audit section + the receipts above | stated |
| spray np-scaling (2 case sizes, 3 repeats) | 12x12: serial 10.04 s; np=1 0.996x, np=2 0.974x, np=4 0.933x, np=8 0.871x. 24x24: serial 40.30 s; np=1 0.993x, np=2 0.970x, np=4 0.918x, np=8 0.856x. Field byte-identical to serial at every rank count (md5 in receipts) | `cases/liquid-injection/engine-injection-cli/receipts/spray-np-*.json`, `tools/bench_spray_mpi.py` | measured |
| spray np-invariance | marched vtk field identical at np=1/2/4/8 at both case sizes (md5 d1af6755... 12x12, 94a94882... 24x24); the rank count adds launcher tax only, no parallel work | same receipts (`field_identical_to_serial` per row) | measured |
| guard-is-not-the-mechanism control | removing the `!spray_serial` term: np=2 still falls to rank-0 fallback (generic notice), field still byte-identical; the spray guard announces the cause, it is not the barrier | `research/mpi-hardening.md` spray section, PROVENANCE.md MPI scope | measured |
| spray guard contract at np=2 | exit 0, spray notice x1 naming single-writer cause, no GRIP, one march summary, one report, field == serial bitwise; serial carries no notice; both negative controls fire (cause-token, one-report) | `crates/nufor-cli/tests/mpi_cli_spray_guard.rs` | gated |
| spray parallel-lane verdict | single-rank spray is the product shape for now; a parallel lane needs parcel-to-rank affinity + a parallel gas march for the axi staircase-combustion shape (no MPI lane serves that class at any spray case size measured) | `research/mpi-hardening.md` spray section | stated |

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

Cells read CEA table; legacy face fits read older surface fit. Same marches, shared tolerance.

| claim | value | source | state |
|---|---|---|---|
| agreement over campaign envelope | median ~5%, p90 ~10% | `closure_tests.rs` | gated |
| envelope | 1.4e5-3e7 J/kg, 1e-4-1 kg/m3 | same | measured |
| hot-corner divergence above 3e7 J/kg | median ~24% | same | gated |
| cold states below 1.4e5 J/kg | outside shared domain (CEA floors at 200 K) | table limits | measured |
| legacy p-to-energy inversion | misses up to 100% at p90 of envelope | lattice measurement | measured |

Gate keeps closures tied: a change turns the gate red. Legacy inversion confined to case init; march reads closure, never inverts.

## NACA 2412 wall-treatment study

README cut-cell section. `plans/` campaign trees gitignored; receipts frozen in `cases/naca2412-wall-study/` (settled.csv, h50-series.csv, PROVENANCE.md).

| claim | value | source | state |
|---|---|---|---|
| settled coefficients, cut lanes | C_D/C_L/L_D = 0.182/1.186/6.53 (h100), 0.115/0.953/8.33 (h200), 0.175/1.091/6.24 (h400), 0.1806/1.185/6.56 (h50) | settled.csv final rows | measured |
| h50 marquee scale | 2572x876 = 2,253,072 cells, 34 chunks, 10.4 h wall | PROVENANCE.md, campaign ledger | measured |
| convergence verdict rule | residual <= 30 held through a 500-step streak AND \|dC_D\|, \|dC_L\| < 2% across the chunk boundary | ledger CONVERGED rows quoted in PROVENANCE.md | measured |
| staircase contrast | never met bar at any resolution; h400 stair ends C_L -0.0718, residual 56.7 | settled.csv verdict rows | measured |
| scheme caveat | first-order magnitudes shift with grid (C_D 0.115-0.182); compare within one scheme; no experimental validation | settled.csv spread | stated limitation |

## u+ checkerboard filter, skin-friction cross-check

Narrative: `research/uplus-checkerboard.md`. Frozen t=6.0 dumps in `cases/uplus-validation/`; CSVs gated via `analyze.py`.

| claim | value | source | state |
|---|---|---|---|
| sim Re_theta envelope t = 6.0 | filtered 302.7/515.8/820.9 (corrected 666/1134/1788), VLE x=-0.2 | coverage_envelope.csv; quadrature_certification.csv | measured; basis superseded |
| profile admissibility split | filtered 3/3; unfiltered 1/3 (U_inf +30%, theta < 0) | coverage_envelope.csv | gated |
| u+ band score, mid-station | 0.2078 unfiltered vs 0.0260 filtered | sim_stations_t6.csv | gated |
| local cf ratio on/off at t = 6.0 | +9.9% / +27.0% / -11.0% | comparison_t6.csv | gated |
| filtered cf vs ITTC-57 line | 1.11 / 1.13 / 1.22x, cluster above line | comparison_t6.csv | gated |
| unfiltered cf vs ITTC-57 line | straddles 0.89..1.37x, scatter tracks band score | comparison_t6.csv | gated |
| settle contrast t >= 3 | unfiltered mid -16.9%, downstream ±23.5%/2 flips; filtered ≤12.9% pk-pk | settle_summary.csv | gated |
| staged reference coverage | T3A numeric overlap only (transitional); Smith from Re_theta 4601 > sim ceiling | ref_t3a.csv, t3a_overlap.csv | measured |
| absolute level vs extrapolated correlation | both arms 11..22% above ITTC-57; superseded by in-band refs | comparison_t6.csv | superseded |
| in-band low-Re DNS refs staged | JAXA 300-1000 + KTH 670/800; agree within 3% | MANIFEST.md5, inband_summary.csv | gated |
| cf vs in-band DNS at matched Re_theta | filtered +36..+49%; unfiltered +7..+68%; both above refs | inband_comparison.csv | gated |
| absolute-cf gap mechanism | extraction/resolution/quadrature exonerated; model-form layer deficit stands | uplus-cf-diagnosis tables | gated |
| high-Re bridge factors | 0.10 diverged (cf<0, u* floored); 0.25 parity-saturated; zero admissible cells | uplus-smith-band/tables/band_comparison.csv | gated |
| crossing envelope (corrected) | Re_theta 4601 needs factor <= 0.306-0.331; sliver pinned by saturation at 0.25 | uplus-smith-band/tables/crossing_envelope.csv | gated |
| bridge cpu spend | 2.00 of 8 core-h; arms killed pre-settle | uplus-smith-band/tables/runs_inventory.csv | gated |
| bridge blocker | parity mode survives lowered mu under both samplers; stagger retry inverted pre-dump; code reverted | uplus-smith-band-stagger-retry/tables/band_comparison.csv | gated |

Gate pins direction/bands, not accuracy. Row settled per second disjunct: low-Re ref staged in-band (closes row). First disjunct (lower-mu march into Smith band) ACTIVATED and BLOCKED: both factors failed pre-settle (`cases/uplus-smith-band/`). Mechanism per `uplus-cf-diagnosis`: cf route/wall-resolution/quadrature exonerated, residual is layer structure, corrected gap widens to +59..+68%. Attribution stands: SA model form at Re_theta ~700-1800, no constant tuned. Nothing earned above 1788; bridge dead under both samplers, verdict stays regime-local.

## Liquid injection (Lagrangian droplet lane)

Design and literature anchor: `research/liquid-injection-method`. The d^2-law
lane now marches and ships two committed gates; the three gate-backed rows moved
from provisional, the two external-paper rows stay published references.

| claim | value | source | state |
|---|---|---|---|
| d^2-law evaporation | d^2 linear in time, constant slope minus K | Godsave 1953, Spalding 1953 via the method note | published reference |
| breakup model | TAB, Taylor-analogy oscillator per parcel | O'Rourke and Amsden 1987 via the method note | published reference |
| d^2-law reference gate | slope = -K to 1.1e-13, d^2 residual 6.5e-22 m^2, mdot ~ d to 1.2e-13; zero-injection, transient-heating and K-perturbation controls all fail | `cases/liquid-injection/d2-law-reference/gates.py` | gated |
| composed engine-injection gate | burn-out exact (vapor = injected, remaining 0), mass + energy deposit identities to 1e-9, inert leg bitwise == no-injection, frozen-chemistry leg burns none | `cases/liquid-injection/engine-injection/gates.py` | gated |
| two-way coupling surface | mass, energy, species compose onto the deposit surface to 1e-9 on the #67 core-example lane; the CLI lane composes momentum (drag): see the CLI momentum closure row for the receipt | `cases/liquid-injection/engine-injection/gates.py`, `crates/nufor-core/src/spray.rs` | gated |
| CLI spray leg | `[physics.spray]` marches through `nufor run`: operator-split leg in the axisymmetric combustion march, receipt written per run; single-rank only, MPI case refuses the replicated lane with a rank-0 fallback | `crates/nufor-cli/src/spray_wiring.rs`, `crates/nufor-cli/src/main.rs` | gated |
| CLI composed case | five legs (inject/no-inject/inert/chem-off/off) in a closed slip-wall chamber; burn-out rel 1e-12, momentum closure per marching leg to 6.8e-10 rel (band 1e-6), inert couples momentum-only (zero vapor, nonzero gas momentum), off leg's audit exactly zero and field == pre-coupling baseline, chemistry burns (y_h2o 9.0e-4) vs frozen control at exact zero, case-file/receipt agreement exact; seven receipt negative controls plus one code-level control (flipped reaction sign) all fire | `cases/liquid-injection/engine-injection-cli/gates.py`, `PROVENANCE.md` | gated |
| CLI momentum closure (receipt) | drag composes on the CLI leg: Schiller-Naumann force on each parcel, equal-and-opposite impulse on the gas through the per-cell momentum rates, vapor leaves at the post-drag velocity; per-leg audit (gas measured == gas deposited, gas + parcel == 0) closes to 6.8e-10 rel worst (band 1e-6); inert leg couples momentum with zero evaporation; off leg's audit exactly zero and its field byte-identical to the pre-coupling commit | `cases/liquid-injection/engine-injection-cli/receipts/`, PROVENANCE momentum section | gated |
| CLI vs #67 energy identity | NOT claimed on the CLI inject leg: combustion burns the vapor and diverges the marched field from the frozen legs, so a two-leg energy closure does not hold; evaporative cooling rides the chem-off leg's deposit evidence instead | `cases/liquid-injection/engine-injection-cli/PROVENANCE.md` deviation log 2 | stated limitation |

## Integrated engine, legged

Published in `numerics/2d/engine-integrated-legs.md`.

The legged twin of `engine-integrated`: the same integrated march with the
wall legs engaged (400 K radiating wall, 2000 W/m2K film coefficient), so the
case pays a wall duty and posts marched thrust. Case notes and method chain:
`cases/engine-integrated-legs/README.md`, its PROVENANCE.md.

| claim | value | source | state |
|---|---|---|---|
| exit-plane thrust | 11788 N | `cases/engine-integrated-legs/receipts/thrust.json` | gated |
| thrust coefficient Cf | 1.2419 | same | gated |
| specific impulse | 278.3 s | same | gated |
| settle fire step | 53 (window 12, warm-up 40, tolerance 2.0 sigma, decision mode) | `receipts/STDOUT.txt`, `receipts/settled.json` | gated |
| wall duty at the settled state | 1.008 MW total: 0.137 conductive, 0.663 radiative, 0.473 film | `cases/engine-integrated-legs/wall-duty.csv` | measured |
| gate shape | fourteen checks on the committed text artifacts; thrust post re-derives bit-exactly; four negative controls fail | `cases/engine-integrated-legs/gates.py` | gated |
| reproducibility | four independent marches wrote the same restart, md5 4d45782b…5098 | `receipts/SOURCES.md5`, case README | measured |

## Design-loop seed (rung 4)

The scoping study is `cases/design-loop-seed/`; the implementation rung landed
the runner and the first gated sweep. Cross-linked, not restated (rubric E2):
the gated thrust and wall-duty posts this sweep inherits stay in their own case
rows above. The measured trend and the two honest settle FAILs ride in the
sweep's own PROVENANCE; the rows below cite the sweep receipts, not restate
them.

| claim | value | source | state |
|---|---|---|---|
| batch sweep runner shape (manifest variants, per-case receipts, failure isolation, systemd-run budget, MPI awareness) | shipped and exercised: `tools/sweep_runner.py`; 5-variant legs-eps sweep ran under systemd user units, `--self-test` isolates CRASH/FAIL/BUDGET without a march | `tools/sweep_runner.py`, `cases/design-loop-seed/sweep/legs-eps/summary.csv` | measured |
| chosen first trade: Rao bell expansion ratio vs marched Cf and wall duty on engine-integrated-legs | Cf FALLS with eps (1.3269 at 3.5 to 0.9936 at 10.0, monotonic across all five; the design's expected rise is falsified at this 5.4 atm ambient, over-expansion dominates); wall duty RISES (0.969 to 1.212 MW); eps 6.0/10.0 honest settle FAIL (slope 2.19/2.14 sigma vs 2.0) | `cases/design-loop-seed/sweep/legs-eps/summary.csv`, `.../PROVENANCE.md` | measured |
| per-point gate: thrust.py bit-exact re-derivation + gates.py on each variant's receipts | bit-exact re-derivation (rel_tol=0.0, abs_tol=0.0) passes on all five; per-point 0.1% tampered-thrust control fails the bit-exact check and restores byte-exact | `cases/engine-integrated-legs/gates.py:379-380,404-432`, sweep `receipts/gate.txt` + `control.txt` | gated |
