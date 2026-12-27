---
title: "Combustion stability method and literature anchor"
---

Whether the settled chamber is stable. The driven rung and the frequency sweep
have landed (`cases/combustion-stability/`). The resonant gain and the n-tau
pair stay withheld: the response sits at the chamber's own broadband level at
every swept frequency, so nothing resolves above the ring at a = 1% drive.

![Throat mass flow against time, drive window shaded](../img/readme-stability-driven.png)

## Verdict

Three buckets, each with a receipt. "Possible today" means the observable or machinery already ships and a study can read it without new solver code.

| bucket | item | receipt |
|---|---|---|
| possible today | settle qualification of the baseline | judge `settle.rs:218`, observable `settle.rs:458` |
| possible today | settled reacting march with thrust and wall-duty posts, gated | `cases/engine-integrated-legs/`, 14 checks `README.md:41` |
| possible today | post receipts: thrust, wall duty | 1.18e4 N `receipts/thrust.json:14`; 1.008 MW `wall-duty.csv:2` |
| possible today | settled reacting duct, throat contracts vs CEA | `cases/chamber-throat/gates.py` |
| possible today | the chamber's own unforced ring, fitted over five legs | `engine-wall-bracket/acoustic_mode.py`, period 7085 steps `gates.json:1369` |
| possible today | ring phase agreement across legs | 0.9977 `gates.json:1388` |
| possible today | acoustic feedback through the real-gas inflow face | `solver2d.rs:172-176` |
| possible today | absorbing sponge band | `SpongeSpec` `schema.rs:634` |
| possible today | five wall conditions on one chamber | `cases/engine-wall-bracket/` |
| swept, gain still open | driven n-tau gain and phase | drive ships (`boundaries.modulation`); three-frequency sweep ran at a=1%, the high-amplitude rung at a=3%/5%, and the a=5% bracket now has its 3rd point (3600 Hz); gain stays withheld at every amplitude tried and on a non-degenerate 3-point fit at a=5%; response linear over 3%..5% (harmonics amplitude-invariant) `cases/combustion-stability/PROVENANCE.md` sec 8-10 |
| gated | growth-rate sign under drive | decay at the ring: off-tail qualifies, 1.05 sigma `cases/combustion-stability/gates.py` |
| needs new physics | transverse modes | lane is 2D axisymmetric, no azimuth `combustion_march.rs:388` |
| needs new physics | feedline / chug coupling | tank feed is a lumped blowdown, no line lag `main.rs:1563-1568` |
| needs new physics | a prescribed flame-surface response | distributed finite-rate chemistry, no flame surface `combustion_march.rs:601` |

The wall-bracket campaign ([[numerics/2d/engine-wall-bracket|engine wall bracket]]) found a common-mode ripple on the throat mass flow that the march already carries. The ring is measured, not forced. Period 7085 steps, band 6709 to 7531 at 1 percent fit tolerance (`gates.json:1371-1373`), phase agreement 0.9977 across the five legs, amplitude 0.29 to 0.42 percent of the throat level (`gates.json:1378-1379`).

The driven half now exists: `cases/combustion-stability/` drives the
bracket's adiabatic leg at its re-derived ring frequency and gates the
drive contract, the bounded response, and the growth-rate sign
(`cases/combustion-stability/PROVENANCE.md`). The zero-amplitude
negative control is held bit-identically by
`crates/nufor-cli/tests/combustion_stability_gate.rs`. The frequency
sweep below has now run at three frequencies (1200, 2400, 3600 Hz), and
the gain and the n-tau pair stay withheld: the response sits at the
chamber's own broadband level at every swept frequency, so nothing
resolves above the ring at a = 1% drive. The higher-amplitude rung has
now run too (a = 3% and 5%, 1200/2400 Hz, 4 clean periods): still
unresolved at both amplitudes: the 5% ring clears the SNR bar (2.25 vs
2.0) but shows no peak, the SNR gain tracks the amplitude (a linear
response, not a resonance), and the harmonic check certifies the response
stays linear over 3%..5% (harmonic amplitudes amplitude-invariant: no
saturation at 5%). That is a negative result, not a stalled rung. The
a = 5% bracket has now run at three frequencies (1200, 2400, 3600 Hz),
the resolver the 2-point rung named: the verdict stays withheld. The
SNR bar passes at the ring (amplitude scaling, as at 2 points) and the
peak leg fails (best |G| 0.0723 vs median 0.0630, 1.15x against the 1.5x
threshold), and the now non-degenerate 3-point Crocco phase line is
incoherent anyway (residuals to 234 deg, fitted tau -10.6 us unphysical).
The remaining stated resolver, a longer record at fixed amplitude, is
unrun (`cases/combustion-stability/PROVENANCE.md` sec 8-10).


## Method: the response-function family

The classical form couples a pressure oscillation to unsteady mass generation
through two numbers.

$$\dot{m}' = n\,[\,p'(t) - p'(t-\tau)\,]$$

Crocco time-lag source; n interaction index, tau lag. This rung FITS it, never
imposes it. Equivalently a flame transfer function:

$$F(\omega) = \frac{Q'(t)}{Q(t)} = n(\omega)\,e^{-i\omega\,\tau(\omega)}$$

Fourier form; the gain-phase curve this rung fits.

| literature quantity | nuFor observable | receipt |
|---|---|---|
| driving frequency f | modulation period on the reservoir face | shipped, `boundaries.modulation` |
| response gain and phase | throat mass flow at the sonic station | `settle.rs:458` |
| interaction index n, lag tau | fit of gain and phase vs f | gated, withheld |
| growth-rate sign | envelope slope after drive-off | stationarity rule `settle.rs:218` |
| chamber mode frequency | ring period in the settled march | `gates.json:1369`, measured |

## The gated experiment

| step | action | acceptance |
|---|---|---|
| 1 | march to settled state | judge verdict on sonic mass flow |
| 2 | drive at a = 1% of pt, sweep f | linear regime, no distortion at 2f |
| 3 | fit gain and phase of throat mass flow vs f | n-tau pair with error bars |
| 4 | drive off, record throat mass-flow envelope | growth-rate sign vs stationarity floor |
| 5 | compare ring and mode estimates against citations | statement, not a bound |

Frequency targets are derived estimates, re-derived on the settle run.

| quantity | value | derivation |
|---|---|---|
| sound speed c | ~1.5e3 m/s | sqrt(gamma·R·T), gamma 1.2, R 527.2, T ~3700 K |
| quarter-wave estimate | ~2.3e3 Hz | c / (4·x1), x1 0.165 m |
| ring period in time | ~8.4e-4 s | 7085 steps × dt, dt ≈ 1.19e-7 s/step |
| ring frequency | ~1.2e3 Hz | 1 / (8.4e-4 s) |

The ring sits below the quarter-wave estimate, so it is a bulk or feed-coupled
motion, not the fundamental longitudinal acoustic mode.

Negative controls; each must fail:

| control | must show |
|---|---|
| zero amplitude, a = 0 | bit-identical march to the unforced run |
| off-resonance drive | no gain peak, no growth |
| phase-flipped drive, minus a | response flips sign, proving linearity |

## What landed

Shape only, per the register's own header and vocabulary ([[research/claim-register|the register]]). No values until a gate exists; rows land in the same commit as their gate, never before.

The driven rung, the frequency sweep and the high-amplitude rung have
landed: `cases/combustion-stability/`. The register rows that exist now
are in [[research/claim-register|the register]] (Combustion stability:
the driven rung and the high-amplitude rung); the ring-frequency and
n-tau rows below stay withheld, now on the sweeps' own receipts: the
response sits at the chamber's own broadband level at every swept
frequency and every amplitude tried (1%, 3%, 5%), so nothing resolves
above the ring. The 5% rung's harmonic check certifies the
response stays linear over 3%..5% (harmonic amplitudes
amplitude-invariant), so the linear-fit machinery is not invalidated at
the top of the commissioned range; the sweep records no resonance.

| claim | value | source | state |
|---|---|---|---|
| chamber ring frequency, driven | withheld: the sweep ran (1200/2400/3600 Hz at a=1%, 1200/2400 Hz at a=3%, 1200/2400/3600 Hz at a=5%), best SNR 0.56 (a=1%) / 1.40 (a=3%) / 2.25 (a=5%, peak fails) vs the 2.0 threshold + 1.5x peak rule; still unresolvable at every amplitude tried | `cases/combustion-stability/receipts/sweep/sweep.json`, `receipts/ha-sweep/ha{3,5}/sweep.json` | withheld |
| fitted n-tau pair | withheld: no resonant peak to fit at any amplitude; the 3-point a=5% bracket {1200, 2400, 3600} fits a non-degenerate phase line that is incoherent anyway (residuals to 234 deg, fitted tau -10.6 us unphysical); the other stated resolver, a longer record at fixed amplitude, is unrun | `cases/combustion-stability/receipts/ha-sweep/ha5/sweep.json`, `PROVENANCE.md` sec 10 | withheld |
| response linear over 3%..5% | harmonic amplitudes amplitude-invariant across the step (h2 0.00126->0.00129, h3 0.00049->0.00044 kg/s at 1200 Hz): broadband floor, not distortion; no saturation at 5%; \|G\| +10% over a +67% drive step | `cases/combustion-stability/PROVENANCE.md` sec 9.2 | measured |
| growth-rate sign at the ring | decay: off-tail trailing 12 qualifies, 1.05 sigma vs 2.0 tolerance | `cases/combustion-stability/gates.py` | gated |

Full rows in [[research/claim-register|the register]]. Lane details in
[[numerics/2d/combustion|H2/O2 combustion]].

## Citations

1. McManus, Poinsot, Candel, "A review of active control of combustion instabilities", Prog. Energy Combust. Sci. 19(1):1-29, 1993. https://www.sciencedirect.com/science/article/pii/036012859390020F
2. Harrje and Reardon (eds.), "Liquid Propellant Rocket Combustion Instability", NASA SP-194, 1972. https://ntrs.nasa.gov/citations/19720026079
3. Crocco, "Aspects of combustion stability in liquid propellant rocket motors, part I", J. Am. Rocket Soc. 21(6):163-178, 1951. https://arc.aiaa.org/doi/pdf/10.2514/8.4393
4. Crocco and Cheng, "Theory of Combustion Instability in Liquid Propellant Rocket Motors", AGARD, 1956.
5. Culick and Kuentzmann, "Unsteady Motions in Combustion Chambers for Propulsion Systems", RTO AG-AVT-039, 2006. https://www.sto.nato.int/document/unsteady-motions-in-combustion-chambers-for-propulsion-systems
6. Kuo and Coates, "Review of dynamic burning of solid propellants in gun and rocket propulsion systems", Symp. (Int.) Combust. 16(1):1177-1192, 1977.
7. Laurence, Martinez Schramm, Karl, Hannemann, "An Experimental Investigation of Steady and Unsteady Combustion Phenomena in the HyShot II Combustor", AIAA 2011-2310, 2011. https://elib.dlr.de/71489/