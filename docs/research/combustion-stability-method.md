---
title: "Combustion stability method and literature anchor"
---

The marquee question for the combustion lane is whether the settled chamber is stable. No stability or acoustics module exists in the solver today, so this note is a design. It names what composes, what to build, and the gated experiment that closes the rung.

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
| swept, gain still open | driven n-tau gain and phase | drive ships (`boundaries.modulation`); three-frequency sweep ran at a=1% and the high-amplitude rung at a=3%/5%; gain stays withheld: unresolved at every amplitude tried, response linear over 3%..5% (harmonics amplitude-invariant) `cases/combustion-stability/PROVENANCE.md` sec 8-9 |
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
unresolved at both amplitudes — the 5% ring clears the SNR bar (2.25 vs
2.0) but shows no peak, the SNR gain tracks the amplitude (a linear
response, not a resonance), and the harmonic check certifies the response
stays linear over 3%..5% (harmonic amplitudes amplitude-invariant: no
saturation at 5%). That is an honest negative, not a stalled rung;
resolving the gain needs a multi-frequency bracket at a = 5% (three or
more points for a non-degenerate Crocco phase line) or a longer record
(`cases/combustion-stability/PROVENANCE.md` sec 8-9).

## Method: the response-function family

The classical form couples a pressure oscillation to unsteady mass generation through two numbers (citation 2, restated in 5). Call it the lag source:

$$\dot{m}' = n\,[\,p'(t) - p'(t-\tau)\,]$$

Crocco time-lag source; n interaction index, tau lag. Literature form; this rung FITS it, never imposes it.

Equivalently a flame transfer function collects the same information as complex gain and phase. Call it the transfer form:

$$F(\omega) = \frac{Q'(t)}{Q(t)} = n(\omega)\,e^{-i\omega\,\tau(\omega)}$$

Fourier form; the gain-phase curve this rung fits. Validated by the gated experiment in this note, not by any existing gate.

The experiment holds the chamber at its settled state, modulates the injector face by a small periodic signal, measures gain and phase of the mass-generation response at each driving frequency, and reads growth or decay after the drive turns off. The resolved chemistry supplies the response, so the rung fits an effective n-tau pair instead of importing one.

| literature quantity | nuFor observable | receipt or build item |
|---|---|---|
| driving frequency f | modulation period on the reservoir face | build item, forcing section |
| response gain and phase | throat mass flow at the sonic station | `settle.rs:458` |
| interaction index n, lag tau | fit of gain and phase vs f | gated experiment, lag source |
| growth-rate sign | envelope slope of throat mass flow after drive-off | stationarity rule `settle.rs:218` |
| chamber mode frequency | ring period in the settled march | `gates.json:1369`, measured |

### What each citation anchors

| # | work | anchors |
|---|---|---|
| 1 | McManus, Poinsot, Candel, "A review of active control of combustion instabilities", Prog. Energy Combust. Sci. 19(1):1-29, 1993 | forcing and actuation strategies for the drive section |
| 2 | Harrje and Reardon (eds.), "Liquid Propellant Rocket Combustion Instability", NASA SP-194, 1972 | the n-tau and L-star tradition the method follows |
| 3 | Crocco, "Aspects of combustion stability in liquid propellant rocket motors, part I", J. Am. Rocket Soc. 21(6):163-178, 1951 | origin of the time-lag and interaction index |
| 4 | Crocco and Cheng, "Theory of Combustion Instability in Liquid Propellant Rocket Motors", AGARD, 1956 | coupling of chemistry to chamber acoustic modes |
| 5 | Culick and Kuentzmann, "Unsteady Motions in Combustion Chambers for Propulsion Systems", RTO AG-AVT-039, 2006 | response-function framework; lag history in chapter 6 |
| 6 | Kuo and Coates, "Review of dynamic burning of solid propellants in gun and rocket propulsion systems", Symp. (Int.) Combust. 16(1):1177-1192, 1977 | response functions are measured, not computed |
| 7 | Laurence, Martinez Schramm, Karl, Hannemann, "An Experimental Investigation of Steady and Unsteady Combustion Phenomena in the HyShot II Combustor", AIAA 2011-2310, 2011 | phenomenon anchor for unsteady combustor behavior |

## Forcing mechanism: what to build

The injector face is the one place forcing composes cleanly today. `ReservoirInflowRealGas` already scales the face mass flux by `injector_area` (`solver2d.rs:177-193`), and the config rule already pins `injector_area` to a `reservoir_inflow` side (`validate.rs:214-222`). The ghost builder reads the local face pressure each step (`axi.rs:159`), so acoustic feedback through the face survives and a modulation rides on top of that path without touching the ghost construction's physics.

| option | shape | touch points | cost |
|---|---|---|---|
| A, modulated reservoir ghost (recommended) | optional `modulation { amplitude, frequency_hz }` on `reservoir_inflow`; pt(t) = pt·(1 + a·sin(2πft)); mean held fixed | `schema.rs` variant field with serde default, `solver2d.rs:177` ghost arm, `axi.rs:159` builder, `ffi_mpi.rs` mirrors (5+ sites), `validate.rs` unchanged | ~150-250 lines plus tests |
| B, harmonic source term | oscillating mass or momentum source in injector-adjacent cells inside the combustion march | march kernel, case schema, one validator rule | ~80-120 lines |

Option A is the physical knob. Modulating reservoir pressure drives the flux through the injector orifice, which is how a feed system actually gets driven (citation 1). The composition fill can carry an equivalence-ratio modulation later by the same field. Option B decouples the forcing from the feed path and is the fallback if A's ghost plumbing fights the MPI mirrors.

Either way the zero-amplitude setting must reduce to the unforced march bit-identically, because that identity is the zero-amplitude negative control.

The engine MPI lane (`main.rs:1626-1635`) carries the combustion cases, so the modulation field must cross the `ffi_mpi` mirrors with the rest of the boundary state. That is the main hidden cost of option A.

## The gated experiment

Run on the wall-adiabatic leg of the bracket (110x40, x1 = 0.165 m, `wall-adiabatic.toml:28-31`), which already settles under the same judge.

| step | action | acceptance |
|---|---|---|
| 1 | march to settled state, confirm the settle detector fires | judge verdict on sonic mass flow |
| 2 | drive at amplitude a = 1 percent of pt, sweep f over 0.5 to 3 kHz | linear regime; no distortion at 2f |
| 3 | fit gain and phase of throat mass flow vs f | n-tau pair with error bars against the lag source |
| 4 | drive off, record the throat mass-flow envelope | growth-rate sign against the stationarity noise floor |
| 5 | compare the ring and mode estimates against citations 4 and 7 | statement, not a bound |

Frequency targets are derived estimates, not receipts; the implementer re-derives them on the settle run. Arithmetic shown so the numbers can be checked, not trusted.

| quantity | value | derivation | source |
|---|---|---|---|
| sound speed c | ~1.5e3 m/s | sqrt(gamma·R·T), gamma 1.2, R 527.2, T ~3700 K | `wall-adiabatic.toml` |
| quarter-wave estimate | ~2.3e3 Hz | c / (4·x1), x1 0.165 m | `wall-adiabatic.toml:31` |
| ring period in time | ~8.4e-4 s | 7085 steps × dt, dt ≈ 1.19e-7 s/step (run mean over the record) | `gates.json:1369`, `record/wall-adiabatic/steadiness.csv` |
| ring frequency | ~1.2e3 Hz | 1 / (8.4e-4 s) | derived from the row above |

The ring sits below the quarter-wave estimate, so it is not the fundamental longitudinal acoustic mode. It is a bulk or feed-coupled motion, and the implementer identifies its character before forcing at acoustic frequencies.

At the top of the sweep a drive period spans roughly 2800 steps against an 18000-step march, so only about 6 clean cycles fit after settling. The implementer extends max_steps if a fit needs more cycles per frequency. HyShot II (citation 7) anchors the phenomenon class of unsteady combustor behavior; no verified literature mode frequency exists for this geometry, so the mode comparison stays against the chamber's own derived estimates, not a published number.

Negative controls, each must bite:

| control | must show |
|---|---|
| zero amplitude, a = 0 | bit-identical march to the unforced settled run |
| off-resonance drive, far from 1.2e3 and 2.3e3 Hz | no gain peak, no growth |
| phase-flipped drive, minus a | response flips sign, proving linearity |

## Claim register rows, once gated

Shape only, per the register's own header and vocabulary ([[research/claim-register|the register]]). No values until a gate exists; rows land in the same commit as their gate, never before.

The driven rung, the frequency sweep and the high-amplitude rung have
landed: `cases/combustion-stability/`. The register rows that exist now
are in [[research/claim-register|the register]] (Combustion stability:
the driven rung and the high-amplitude rung); the ring-frequency and
n-tau rows below stay withheld, now on the sweeps' own receipts: the
response sits at the chamber's own broadband level at every swept
frequency and every amplitude tried (1%, 3%, 5%), so nothing resolves
above the ring. The 5% rung's harmonic check additionally certifies the
response stays linear over 3%..5% (harmonic amplitudes
amplitude-invariant), so the linear-fit machinery is not invalidated at
the top of the commissioned range — it simply sees no resonance.

| claim | value | source | state |
|---|---|---|---|
| chamber ring frequency, driven | withheld: the sweep ran (1200/2400/3600 Hz at a=1%, 1200/2400 Hz at a=3%/5%), best SNR 0.56 (a=1%) / 1.40 (a=3%) / 2.25 (a=5%, peak fails) vs the 2.0 threshold + 1.5x peak rule; still unresolvable at every amplitude tried | `cases/combustion-stability/receipts/sweep/sweep.json`, `receipts/ha-sweep/ha{3,5}/sweep.json` | withheld |
| fitted n-tau pair | withheld: no resonant peak to fit at any amplitude; the 2-point Crocco fit at a=3%/5% is degenerate (phase intercept ~500 deg off pi/2); resolving it needs a 3+-point sweep at a=5% or a longer record | same | withheld |
| response linear over 3%..5% | harmonic amplitudes amplitude-invariant across the step (h2 0.00126->0.00129, h3 0.00049->0.00044 kg/s at 1200 Hz): broadband floor, not distortion; no saturation at 5%; \|G\| +10% over a +67% drive step | `cases/combustion-stability/PROVENANCE.md` sec 9.2 | measured |
| growth-rate sign at the ring | decay: off-tail trailing 12 qualifies, 1.05 sigma vs 2.0 tolerance | `cases/combustion-stability/gates.py` | gated |

## Citations

Every URL fetched and content-checked during this commission's research pass (2026-12-23).

1. McManus, K.R., Poinsot, T., Candel, S.M., "A review of active control of combustion instabilities", Progress in Energy and Combustion Science 19(1):1-29 (1993). https://www.sciencedirect.com/science/article/pii/036012859390020F (doi:10.1016/0360-1285(93)90020-F)
2. Harrje, D.T., Reardon, F.H. (eds.), "Liquid Propellant Rocket Combustion Instability", NASA SP-194 (1972). https://ntrs.nasa.gov/citations/19720026079
3. Crocco, L., "Aspects of combustion stability in liquid propellant rocket motors, part I: fundamentals. low frequency instability with monopropellants", Journal of the American Rocket Society 21(6):163-178 (1951). https://arc.aiaa.org/doi/pdf/10.2514/8.4393
4. Crocco, L., Cheng, S.I., "Theory of Combustion Instability in Liquid Propellant Rocket Motors", AGARD, Butterworths, London (1956). Review confirmed at https://www.cambridge.org/core/journals/aeronautical-journal/article/abs/theory-of-combustion-instability-in-liquid-propellant-rocket-motors-luigi-crocco-and-sin-i-cheng-agard-butterworth-london-1956-200-pp-illustrated-37s-6d/51DFBA8E26BA9C5CCD07EAC5C446030B
5. Culick, F.E.C., Kuentzmann, P., "Unsteady Motions in Combustion Chambers for Propulsion Systems", RTO AG-AVT-039, NATO STO (2006). https://www.sto.nato.int/document/unsteady-motions-in-combustion-chambers-for-propulsion-systems
6. Kuo, K.K., Coates, G.R., "Review of dynamic burning of solid propellants in gun and rocket propulsion systems", Symposium (International) on Combustion 16(1):1177-1192 (1977). https://www.sciencedirect.com/science/article/pii/S0082078477804062
7. Laurence, S.J., Martinez Schramm, J., Karl, S., Hannemann, K., "An Experimental Investigation of Steady and Unsteady Combustion Phenomena in the HyShot II Combustor", AIAA 2011-2310, 17th AIAA International Space Planes and Hypersonics Systems and Technologies Conference (2011). https://elib.dlr.de/71489/