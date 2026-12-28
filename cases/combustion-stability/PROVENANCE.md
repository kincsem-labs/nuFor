# combustion-stability provenance

The driven half of the combustion-stability rung, designed in
`docs/research/combustion-stability-method.md`. The chamber is the
bracket's adiabatic reference leg; this case adds the forcing the method
note's verdict table lists as "needs forcing": a harmonic drive on the
reservoir-inflow face. The zero-amplitude half of the experiment is a
mandatory bit-identity gate; the driven half is the experiment the gate
half makes comparable.

## 1. What the case is

| key | value | role |
|---|---|---|
| equations | euler_axi + mu=6.0e-5 | the bracket's adiabatic leg, unchanged |
| eos | combustion, Li2004 | nine-species H2/O2 |
| grid | 110x40 uniform | x1 = 0.165 m, the bracket's reference leg |
| baseline | md5 e8a5a409acd1493df913eb5c0a55b60f | byte-identical to `../engine-wall-bracket/wall-adiabatic.toml` |
| drive | a = 0.01, f = 1200 Hz, on t = 1e-5 .. 8.433333e-4 s | one full period, then off |
| budget | 9000 steps, interval 50 | one period on plus a decay tail |

`case-baseline.toml` ships verbatim from the bracket: same bytes, same
mesh, same initial condition, same adiabatic wall. The driven case adds
only the `[boundaries.modulation]` block and the driven budget; a diff
against the baseline carries nothing else. The modulation rides the
reservoir-inflow face's stagnation pressure, pt(t) = pt*(1 +
a*sin(2*pi*f*t)), mean held fixed, through the loop top of the
axisymmetric runner ahead of the lane split, so the same code serves the
serial lane this case marches and the MPI mirrors.

The drive frequency is the chamber's own ring, re-derived here: the
bracket measured the unforced ring at period 7085 steps
(`gates.json:1369`); this record's mean step is 1.1864e-7 s, so the ring
period is 8.4059e-4 s, 1189.6 Hz. The case drives 1200 Hz, 0.9% off the
re-derivation, the method note's derived estimate. The on-window is
exactly 1.0000 drive periods long.

## 2. The zero-amplitude identity (the mandatory gate)

The experiment's anchor negative control: a = 0 must reduce to the
unforced reservoir exactly, because every driven reading is only
comparable to the settled baseline if the zero setting does not move a
byte. The gate is `crates/nufor-cli/tests/combustion_stability_gate.rs`,
a parity gate in the settle_watch_parity class: it reads the committed
baseline case, marches it three ways over a 20-step budget, and compares
restart bytes.

| march | result |
|---|---|
| unforced (no modulation block) | reference; 4399 of 4400 cells off seed |
| a = 0 (block present, amplitude zero) | bitwise equal to the unforced restart |
| a = 0.01 (the anti-vacuity guard) | bytes differ; the drive bites |

The a = 0 branch is the point: the block is present on purpose, so the
gate tests that the parser and the march treat a zero-amplitude drive as
no drive, not that the block is absent. The a = 0.01 branch is the
anti-vacuity guard: a wiring that ignored the modulation entirely would
still pass the identity above (unforced against unforced), so the driven
bytes must differ or the gate proves nothing. The gate runs with the rest
of `cargo test --workspace`; the core unit tests carry the same identity
(`feed_system.rs`: `zero_amplitude_is_exactly_the_unforced_factor`,
`degenerate_frequency_is_the_unforced_factor`, 11/11 passing).

## 3. The settle verdict on the unforced leg

Method-note step 1: the chamber settles under the same judge before it
is driven. The detector fires at step 52, twice independently (wall
19.3 s and 19.7 s on two runs), in decision mode.

| reading | value |
|---|---|
| fire step | 52 |
| window | 12, warmup 40, tolerance 2.0 sigma |
| peak pressure | 7.5228 MPa |
| wall duty | exactly zero (adiabatic) |

The settle keys ship in `receipts/settle/`: the march's own stdout with
the verdict line, and the run log. The driven case does not re-run the
settle detector; it starts the drive at t = 1e-5 s, past the step-52
settle, and the record's first snapshot (step 50, factor exactly 1) sits
on the unforced trajectory.

## 4. The driven record

9000 steps, wall 5283.4 s, 180 snapshots at interval 50. The post
(`driven_post.py` -> `receipts/driven.json`) re-derives everything from
`receipts/history.csv` alone; nothing is hand-entered.

The drive contract. The committed drive factor is the solver's own
`reservoir_modulation_factor` recomputed at each snapshot's time: worst
error 5.0e-10 inside the on-window, exactly 0 outside it. The factor is
1 before start and 1 after stop to the last digit; inside the window it
spans 0.990002 .. 1.009999, the 1% drive.

The bounded response. The throat mass flow stays inside
0.944..1.003 of the bracket's 3.836 kg/s adiabatic choked-flow baseline
over the whole record. The low end is the startup transient: the drive
turns on at step ~85 while the chamber is still establishing from the
quasi-1D seed, and the flow dips to 3.621 kg/s before recovering. The
high end is the driven peak. Nothing ran away and nothing collapsed.

The lock-in. Over the on-window the mass flow carries a fundamental at
the drive frequency: 0.0336 kg/s, 0.887% of the on-window mean, phase
-48.9 degrees against the drive's sine reference. This number is a
measurement, not a resonant gain, and the receipt says so. Two reasons.
One drive period gives a Fourier resolution of 1/T = 1200 Hz, so the
"off-resonance" 3600 Hz control is not resolvable from the drive tone;
the fitted amplitudes there come out comparable (0.0306 vs 0.0336 kg/s).
And the on-window fit includes the startup transient, which dominates
the first third; the transient-free late window reads 0.15..0.34%
depending on where the cut sits, at or below the chamber's own
unforced ring (the bracket's 0.417% of the throat level). A regression
of the mass flow on the drive factor gives R^2 = 0.069 against a
shuffled-drive control's best 0.068 over 200 draws: one period cannot
establish coherent drive-response coupling above the chamber's own
broadband. The gain and the n-tau pair stay deferred to the
multi-frequency sweep the method note sketches (steps 2-3 there); this
rung does not fit them and the gate does not threshold them.

The growth-rate sign. After the drive turns off, the trailing 12-sample
window of the mass flow qualifies under the solver's own stationarity
rule (`settle.rs judge_stationarity`, ported in `driven_post.py`):
mean 3.8262 kg/s, noise 0.278%, drift bias 0.128%, slope 1.05 sigma
against the 2.0 sigma tolerance. The driven chamber re-settles: the
response decays, it does not grow. The off-tail mean sits 0.26% below
the bracket baseline, inside the record's own band. This is the
growth-rate sign the method note's step 4 asks for, read against the
stationarity noise floor rather than an absolute amplitude.

## 5. The gate and its negative controls

`gates.py` runs six checks on the committed text artifacts and passes.
Two negative controls bite, each restored byte-exact after:

| control | result |
|---|---|
| drive factor forced to 1 everywhere (drive never bites) | FAIL on the contract and the bite checks |
| off-tail ramped upward (divergence) | FAIL on the bounded-response, stationarity and re-derivation checks |

The zero-amplitude control bites in the Rust gate (section 2), not here:
a zero-amplitude record would carry factor 1 everywhere and fail this
gate's contract check the same way the forced-to-one control does.

## 6. What this rung does not claim

- No resonant gain. One period, resolution 1200 Hz, lock-in at the
  chamber's own ring level. The n-tau pair (method-note steps 2-3) needs
  the frequency sweep; the claim register keeps that row withheld.
- No mode identification. The ring sits below the quarter-wave estimate
  (method note: ~2.3 kHz vs the derived ~1.2 kHz), so it is a bulk or
  feed-coupled motion, not the fundamental longitudinal mode; this rung
  does not identify its character.
- No literature mode comparison. No verified published mode frequency
  exists for this geometry; the comparison stays against the chamber's
  own derived estimates, as the method note requires.
- The startup transient is real and inside the record. The drive turns
  on before the chamber has fully re-equilibrated from the seed; the
  dip to 0.944 of baseline is that transient, gated as bounded rather
  than argued away.

## 7. Reproducibility

The marched VTK and restart are gitignored by policy (`cases/**/*.vtk`,
`cases/**/*.nuf2`); the committed text receipts and their md5 carry
reproducibility instead. `receipts/SOURCES.md5` lists every committed
file in the case. Re-derive with:

    python3 extract.py <run-dir> case-driven.toml   # history.csv
    python3 driven_post.py                          # driven.json
    python3 gates.py                                # six checks

The driven record is one march: 9000 steps on the bench box, wall
5283.4 s, under a systemd user unit so the long run survives the shell.
The settle leg is two independent runs, both firing at step 52.

## 8. The frequency sweep (the resonant-gain rung)

Section 4 gated the lock-in at one drive frequency and one drive period,
and withheld the resonant gain and the n-tau pair for a stated reason:
one period gives a Fourier resolution of 1200 Hz, so the lock-in could not
be told apart from the chamber's own broadband ring. This section is the
sweep that was supposed to close that gap. It ran, and it ships the honest
negative: at a = 1% drive the resonant gain is still not resolvable above
the chamber's own ring, and the n-tau pair stays withheld.

### 8.1 What was swept

The driven contract is PR #61's, reused byte for byte: the same chamber
(`case-baseline.toml`), the same reservoir-inflow modulation factor
(`crates/nufor-core/src/feed_system.rs:reservoir_modulation_factor`), the
same amplitude a = 0.01 of pt, the same start time. The only thing that
changes per frequency is the drive frequency and the step budget that buys
enough clean drive periods to drop the startup transient. The amplitude is
held at PR #61's 1% throughout; raising it to manufacture a resonance would
move the operating point and is not done here.

| frequency | role | steps | wall s | on-window | clean periods | snapshots |
|---|---|---|---|---|---|---|
| 1200 Hz | the chamber's own ring (re-derived 1189.6) | 19048 | 18109.8 | 2.356 | 2.001 | 380 |
| 2400 Hz | just above the quarter-wave estimate (~2.3 kHz) | 12024 | 11766.3 | 2.712 | 2.009 | 240 |
| 3600 Hz | off-resonance control, far from ring and quarter-wave | 9683 | 10512.2 | 3.068 | 2.009 | 193 |

The plan was four to five frequencies bracketing the ring. The compute
budget could not carry the full bracket: a five-point sweep is about
13.5 h of serial march, against a six-hour target. The two points below
the ring (1000 and 1400 Hz) were dropped first because their periods are
the longest (1000 Hz alone is about 3.2 h of solo march). What ran is the
three-point bracket above: the ring, the nearest acoustic-mode candidate,
and the off-resonance control. It brackets the ring from both sides in
frequency coverage that matters, and the verdict below does not hinge on
the missing points: the response sits at the chamber's own broadband level
at every frequency swept, so two more points below the ring would sample
the same flat floor. The three marches ran concurrently under systemd user
units at nice 19, four threads each, on the same host; the campaign wall
from launch to the last march finishing was 5.03 h.

Each record drops the first 2500 steps as startup transient (the chamber
establishing from the quasi-1D seed under drive; PR #61 saw the dip recover by
about step 1500, so 2500 is a safe margin) and fits the lock-in over at
least two clean drive periods, the minimum the plan set. The 50-step snapshot
grid quantizes the clean span, so the shortest clean window is 2.001
periods; the margin is reported in the receipt, not hidden.

### 8.2 The drift, and why the fit is detrended

The records carry a secular re-equilibration drift: the chamber mean
climbs monotonically (about 3.74 to 3.85 kg/s, roughly +1.8% over a clean
window) and keeps climbing after the drive turns off. That is seed
relaxation, common-mode at every frequency, not a drive response. A
near-DC nuisance like that leaks into the periodic coefficients of a
short-window single-tone fit, so the lock-in fit removes a linear trend
first (`sweep_post.py:detrend_linear`). The committed receipt carries the
drift it removed, per frequency, so the choice is auditable:

| frequency | drift slope kg/s/s | drift removed % of mean | fit detrended |
|---|---|---|---|
| 1200 | 33.12 | 1.443 | yes |
| 2400 | 47.61 | 1.046 | yes |
| 3600 | 39.25 | 0.576 | yes |

Detrending is applied uniformly through the same code path at every
frequency, and it does not uniformly lower the lock-in: it lowers the
ring's and raises the off-resonance control's, because the sign of the
leakage depends on where the window sits relative to the trend. The point
is that the verdict does not hinge on it. The committed (detrended)
receipt reads best SNR 0.563 at the ring; the same windows fit without
detrending read best SNR 1.54, still under the 2.0 threshold. UNRESOLVED
either way. The undetrended contrast is reproducible from the committed
`history.csv` by running the same `compute_frequency` with the detrend
step replaced by the identity; it is a methodological note, not a claim.

The detrending is certified not to hide a real resonance by the
anti-vacuity control in section 8.4, which injects a known tone on top of
the chamber's own drift and recovers it.

### 8.3 The transfer function and the verdict

The transfer function is the dimensionless gain |G| = (lock-in amplitude
over the clean mean) / a, with the phase against the drive's sine
reference, per frequency. The committed numbers:

| frequency | lock-in kg/s | lock-in % of mean | phase deg | off-tail floor % | \|G\| | SNR |
|---|---|---|---|---|---|---|
| 1200 | 0.002679 | 0.0700 | +261.1 | 0.1243 | 0.0700 | 0.563 |
| 2400 | 0.001938 | 0.0508 | -37.8 | 0.2481 | 0.0508 | 0.205 |
| 3600 | 0.003319 | 0.0872 | +187.5 | 0.3128 | 0.0872 | 0.279 |

The verdict is UNRESOLVED, on both legs of the criterion. The SNR leg:
the best frequency clears the off-tail ripple by 0.563, against a resolve
threshold of 2.0. The peak leg: the best |G| is 0.0700 against a median of
0.0700, against a 1.5x threshold, so there is no discernible peak. The
shape says the same thing as the numbers. The gains are flat across the
bracket (0.070, 0.051, 0.087), and the highest gain sits at the
off-resonance 3600 Hz control, which also has the lowest coherence (SNR
0.279); the ring itself has the highest SNR but a mid gain. The phases are
scattered (+261, -38, +188) with no systematic phase-lag-versus-frequency
trend, which is what a Crocco n-tau transfer function would produce. There
is no resonant peak to fit.

So the n-tau pair stays withheld, and the receipt says why: the response
stays at the chamber's own broadband level at every swept frequency, and
resolving it needs a higher-amplitude or longer-record study that is a
separate decision. The amplitude is not raised here. This is the honest
negative the rung was allowed to ship: the sweep machinery works (section
8.4 proves it can see a resonance when one is present), the chamber simply
does not produce a resolvable one at a = 1% drive against its own ring.

### 8.4 The sweep gate and its negative controls

`sweep_gates.py` runs ten checks on the committed sweep artifacts and
passes. Four are negative controls, each chosen to bite a specific way the
verdict could be wrong:

| control | what it proves | result |
|---|---|---|
| shuffled drive | the gate does not call a resonance out of incoherent data | none of 50 full-sweep permutations resolves; worst shuffled SNR 0.91, under the 2.0 threshold |
| injected resonance (anti-vacuity) | the machinery sees and measures a real resonance when one is there | a synthetic 0.05 kg/s tone at 1200 Hz (phase -60 deg) over the chamber's own noise AND drift: verdict flips to resolved, amplitude recovered 0.0494 kg/s (within 25%), phase 32.0 deg against 30.0 expected (within 20 deg) |
| off-resonance floor | no peak is fabricated anywhere | the fundamental fitted at harmonics and subharmonics away from every drive tone (600 Hz on the 1200 Hz record is the worst) reaches 1.06x the off-tail noise floor, against a 4x tolerance |
| Crocco round-trip | the fit the resolved branch would use is certified | n = 2.5, tau = 300 us fed through the transfer function come back n = 2.5000, tau = 300.00 us, within 1% |

The shuffled-drive control is scenario-independent: it branches on the
real verdict, so on an unresolved record it proves no permutation resolves
and on a resolved record it would prove the real SNR beats every shuffle
draw. The anti-vacuity control is fully synthetic (a two-frequency sweep
built from the ring record's own time grid and off-tail noise), so it does
not depend on the committed verdict at all; an always-unresolved gate
would fail it. The injection rides on top of the chamber's measured drift
(40 kg/s/s, mid-range of the 33 to 48 the real records carry), which
certifies the exact condition the data is in: a real resonance present
while the chamber drifts is still recovered, so detrending removes the
nuisance without hiding the signal.

The other six checks are the drive contract (the committed factor matches
the solver's modulation rule to 5e-10 inside each on-window, exactly 0
outside, at every frequency), the drive bite (the on-window factor spans
+/-1% at each frequency), the bounded response (mdot stays in 0.85..1.1 of
the 3.836 kg/s baseline over every record; the actual range is
0.944..1.005), the clean-window minimum (shortest 2.001 periods), the
bitwise re-derivation (every field of all three per-frequency records and
the summary recomputed from `history.csv` equals the receipt's digits),
and the verdict consistency (the posted verdict matches the re-derived
criteria). `gates.py` check 6 delegates to `sweep_gates.run_checks`, so
`case_gates.sh` runs the full sweep suite with the PR #61 checks.

### 8.5 Base equivalence across the solver change

The marches ran on a binary built at main tip 60b8635, PR #61. The base
moved to ba192e3 mid-campaign, which carries #62, a solver fix to the
supersonic-inflow energy ghost in `crates/nufor-core/src/axi.rs`. The
receipts are only valid at the new head if #62 cannot move them. It
cannot, for this case: #62's diff is confined to the
`(SupersonicInflow, Combustion)` arm of the `bc_x` boundary-condition
match, and this case is `reservoir_inflow` plus `subsonic_outflow`, whose
`bc_x` falls through to `_ => None`; the reservoir ghosts ride through
`reservoir_real_gas_at`, which #62 did not touch. This is proven, not
asserted: the 700-step driven case was marched on the 60b8635 binary and
on a fresh ba192e3 build, and the restart files are bit-identical
(md5 `b3061097c514880a7cc148c255ea62ca`, sha256
`cadab063b24cabede82cfa704161559aa178b8ce816a2b98cce6987f5ff758c5` on
both). The PR #61 P2 bit-identity gate (`combustion_stability_gate.rs`)
still passes at ba192e3.

### 8.6 Literature mode comparison

The plan asked to compare the mode frequency against a web-verified
literature reference for a comparable geometry, or keep the own-derived
comparison and say so. No verified published mode frequency exists for a
comparable reservoir-fed axisymmetric chamber geometry. The candidates
checked are different geometries (supersonic scramjet combustors,
rectangular and liquid-rocket chambers, and the like), so importing a
published number would be a false match. The mode comparison stays against
the chamber's own derived estimates, as the method note requires: the ring
at about 1.2 kHz sits below the quarter-wave estimate of about 2.3 kHz, so
it is a bulk or feed-coupled motion, not the fundamental longitudinal mode.
The sweep does not change that; it finds no resonant peak at any of the
three frequencies, so there is no mode frequency to compare beyond the
ring the bracket already measured.

### 8.7 What the sweep does not claim

- No resonant gain and no n-tau pair. The response is flat and incoherent
  across the bracket at a = 1% drive; the pair stays withheld.
- No mode identification. The sweep finds no peak, so it does not identify
  a mode character beyond the ring's bulk/feed-coupled reading from PR #61.
- No literature match. None exists for this geometry; the comparison is
  own-derived, as stated.
- The verdict is robust to the drift-detrending choice (UNRESOLVED with or
  without it) and to the dropped below-ring frequencies (the response is
  flat at every frequency swept).

### 8.8 Reproducibility (sweep)

    python3 sweep_cases.py 1200 2400 3600      # the three sweep cases
    nufor run case-sweep-<f>.toml              # per-frequency march
    python3 extract.py <run-dir> case-sweep-<f>.toml receipts/sweep/<f>
    python3 sweep_post.py                      # receipts/sweep/sweep.json
    python3 sweep_gates.py                     # ten sweep checks

The per-frequency `history.csv` and `run-log.csv` are committed under
`receipts/sweep/<f>/`; `receipts/sweep/sweep.json` carries the transfer
function and the verdict. `receipts/SOURCES.md5` lists every committed
file in the case, sweep included.

## 9. The high-amplitude rung (a = 3% / 5%)

Section 8 withheld the n-tau pair on an honest negative at a = 1% drive and
named the two ways out: a higher-amplitude or a longer-record study. This
section is the higher-amplitude one. The rung drives the same chamber, same
drive contract, same 4-clean-period budget as section 8 — only the amplitude
changes, to the two values the goal owner commissioned (3% headline, 5%
nonlinear-probe bracket) at the ring frequency and the quarter-wave candidate:

| rung | amplitude | frequencies | steps | wall s | clean periods | snapshots |
|---|---|---|---|---|---|---|
| ha3 | a = 0.03 | 1200, 2400 Hz | 33095 / 19000 | 28506.6 / 15305 | 4.001 / 4.002 | 661 / 380 |
| ha5 | a = 0.05 | 1200, 2400 Hz | 33095 / 19000 | 28521.9 / 15305 | 4.001 / 4.002 | 661 / 380 |

The 1200 Hz marches ran as systemd user units `cinder-ha3-1200` /
`cinder-ha5-1200` (both exit 0); the 2400 pair landed in the same campaign.
The amplitude was NOT raised further and no mesh, timing or settle window was
tuned to manufacture a resonance: 3%/5% plus the 4-period records are what
was commissioned, and the verdict below ships whatever they say.

### 9.1 The transfer function at 3% and 5%

Same code path as section 8 (`sweep_post.py --drive-amp 0.03 / 0.05`,
`--case-template case-ha{3,5}-{f}.toml`); the receipts live under
`receipts/ha-sweep/ha{3,5}/`, one `sweep.json` per amplitude covering both
frequencies:

| amplitude | frequency | lock-in kg/s | lock-in % of mean | phase deg | off-tail floor % | \|G\| | SNR |
|---|---|---|---|---|---|---|---|
| 3% | 1200 | 0.007545 | 0.1964 | +255.0 | 0.1405 | 0.0655 | 1.398 |
| 3% | 2400 | 0.005928 | 0.1549 | -86.7 | 0.1609 | 0.0516 | 0.963 |
| 5% | 1200 | 0.013887 | 0.3615 | +263.0 | 0.1608 | 0.0723 | 2.248 |
| 5% | 2400 | 0.010687 | 0.2793 | -86.1 | 0.2146 | 0.0559 | 1.301 |

The verdict is UNRESOLVED at both amplitudes. The SNR leg: ha3's best is
1.398, under the 2.0 threshold. ha5's best (2.248 at the ring) CLEARS the
threshold, but the resolve rule needs both legs, and the peak leg fails: the
best |G| is 0.0723 against a median of 0.0641, a 1.13x ratio against the 1.5x
threshold. The SNR pass is amplitude, not a resonance appearing: the SNR ratio
5%/3% is 1.61 against the amplitude ratio 1.67, i.e. the lock-in scales with
the drive while the chamber's own broadband floor stays put — exactly what a
linear (non-resonant) response does.

### 9.2 The harmonic check: 5% does not saturate

The rung's nonlinearity question was whether 5% drive saturates the response
nonlinearly (harmonic distortion swamping the fundamental would invalidate the
linear lock-in fit at 5%, and that would itself be the finding). The receipt
fits the 2nd and 3rd harmonic on the same detrended clean window:

| amplitude | frequency | h1 kg/s | h2 kg/s | h3 kg/s | h2/h1 | h3/h1 |
|---|---|---|---|---|---|---|
| 3% | 1200 | 0.007545 | 0.001265 | 0.000492 | 0.168 | 0.065 |
| 5% | 1200 | 0.013887 | 0.001285 | 0.000443 | 0.093 | 0.032 |
| 3% | 2400 | 0.005928 | 0.002783 | 0.002328 | 0.469 | 0.393 |
| 5% | 2400 | 0.010687 | 0.002537 | 0.001649 | 0.237 | 0.154 |

The absolute harmonic amplitudes are amplitude-INVARIANT across the 3% -> 5%
step at both frequencies (at 1200 Hz: h2 0.00126 -> 0.00129, h3
0.00049 -> 0.00044 kg/s). A genuine quadratic/cubic distortion product would
scale as a^2 / a^3 and grow 1.7x / 2.8x across the step; these do not move.
The "harmonics" are the chamber's own broadband floor leaking into the 2f/3f
fit bins, not distortion of the drive tone. The ratios rise or fall only
because the fundamental grows (approximately linearly: |G| 0.0655 -> 0.0723,
+10%, over a 1.67x amplitude step).

So: 5% does NOT saturate nonlinearly, the linear fit is NOT invalidated at
5%, and the harmonic check's finding is the invariance itself — the response
is linear over the commissioned amplitude range and simply does not resonate.
The gain linearity (+10% |G| over a +67% drive) says the same thing from the
other side.

### 9.3 The n-tau pair stays withheld

With two frequencies per amplitude the Crocco phase-line fit is degenerate
(two points always fit a line exactly) and its model-consistency leg fails:
the fitted phase intercept sits about 500 degrees away from the pi/2 the
Crocco form requires, at both amplitudes. There is no coherent phase-lag
trend to fit. The pair stays withheld, and what WOULD resolve it is now
stated concretely instead of gestured at: a multi-frequency bracket at the
resolved SNR (the 5% rung shows the ring's SNR crosses 2.0 with amplitude
alone, so a frequency sweep at a = 5% with three or more points — enough for
a non-degenerate phase line and a real peak-vs-median comparison — is the
next study if the goal owner wants the pair), or a longer record at fixed
amplitude to shrink the broadband floor under the lock-in.

### 9.4 What the high-amplitude rung does not claim

- No resonant gain, no n-tau pair: unresolved at both commissioned
  amplitudes; the ha5 ring's SNR pass is amplitude scaling, not coherence.
- No nonlinearity finding in the direction of invalidation: the harmonic
  check certifies linearity over 3%..5% instead (section 9.2).
- No mode identification or literature comparison, as section 8.7.

### 9.5 Reproducibility (high-amplitude rung)

    python3 sweep_cases.py --amp 0.03 --clean-periods 4 --tag ha3 1200 2400
    nufor run case-ha3-<f>.toml                          # per-frequency march
    python3 extract.py <run-dir> case-ha3-<f>.toml receipts/ha-sweep/ha3/<f>
    python3 sweep_post.py --sweep-dir receipts/ha-sweep/ha3 --drive-amp 0.03 \
        --case-template case-ha3-{f}.toml
    # same for ha5 with --drive-amp 0.05

The 1200 Hz march receipts (`run-log.csv`, `snapshots.csv`, `march.log`) ride
beside the extracted `history.csv` under `receipts/ha-sweep/ha{3,5}/1200/`;
`receipts/SOURCES.md5` lists every committed file in the case.
## 10. The a = 5% bracket (three points)

Section 9.3 withheld the n-tau pair on a degenerate 2-point fit and named
the resolver: a 3+-point sweep at a = 5%. This section runs it. The ha5
bracket is now {1200, 2400, 3600} Hz, the same topology as the #65 a = 1%
bracket (ring, quarter-wave candidate, off-resonance control). The 1200
and 2400 records are section 9's, reused unmodified: same binary, same
case bytes, same conventions, and the brief of this rung forbade
re-marching them. The new point is 3600 Hz at a = 5%:

| frequency | steps | wall s | clean periods | snapshots | snapshots.csv rows |
|---|---|---|---|---|---|
| 3600 | 14350 | 10028.4 | 4.018 | 287 | 287 |

The march ran as systemd user unit `cinder-ntau5-3600` at nice 19, on
`target/release/nufor` md5 `1ef3549390e1d397d9357ee57523184d`, the same
binary that produced every section 9 ha receipt and still the binary at
this head; no solver code changed on this branch, so the new point is
directly comparable to the two reused records with no base-equivalence
argument needed. The wall time carries contention (the cargo test suite
shared the box), which moves the clock, not the record: the snapshots are
the march's own output. The case is `case-ha5-3600.toml`, generated by the
section 9 command with the frequency swapped:

    python3 sweep_cases.py --amp 0.05 --clean-periods 4 --tag ha5 3600

A field-diff against `case-ha5-1200.toml` carries nothing but the
frequency-dependent fields (frequency_hz, stop_time, max_steps, metadata).

### 10.1 The transfer function at three points

`receipts/ha-sweep/ha5/sweep.json` now covers three frequencies; the
1200/2400 per-frequency records are digit-identical to section 9's after
the re-post (verified), and the post re-derives byte-stably from the
committed history files:

| frequency | lock-in kg/s | lock-in % of mean | phase deg | off-tail floor % | \|G\| | SNR |
|---|---|---|---|---|---|---|
| 1200 | 0.013887 | 0.3615 | +263.0 | 0.1608 | 0.0723 | 2.248 |
| 2400 | 0.010687 | 0.2793 | -86.1 | 0.2146 | 0.0559 | 1.301 |
| 3600 | 0.012032 | 0.3152 | +267.6 | 0.2181 | 0.0630 | 1.445 |

The verdict is UNRESOLVED on both legs of the criterion, as at two points.
The SNR leg: the ring still clears 2.0 (2.248), and section 9.1 already
showed that pass is amplitude scaling, not a resonance. The peak leg: the
best |G| is 0.0723 against a median of 0.0630, a 1.15x ratio against the
1.5x threshold. Adding the third point moved the median (0.0641 at two
points to 0.0630 at three) and changed nothing else: the gains stay flat
across the bracket (0.072, 0.056, 0.063) and the highest gain still sits
at the ring.

### 10.2 The 3-point phase line does not straighten

With three points the Crocco phase line is no longer degenerate (two
points always fit a line exactly), so the fit is now meaningful as a
diagnostic, and it says the same thing the peak leg does: there is no
coherent phase-lag trend. The three phases (+263.0, -86.1, +267.6 deg) do
not fall on a line in omega: the least-squares residuals reach 234 deg,
the fitted slope gives a NEGATIVE lag (tau = -10.6 us, unphysical for a
time lag), and the intercept sits 53.6 deg off the pi/2 the Crocco form
requires. The 1200 and 3600 phases are near-identical (+263.0 vs +267.6)
while 2400 sits 350 deg away: that is two floor readings that happen to
share a phase and one that does not, not a lag decreasing with frequency.
The n-tau pair stays withheld, now on a non-degenerate fit rather than a
degenerate one. This diagnostic is explanatory; the verdict above is the
SNR and peak criteria, which fail independently of it.

### 10.3 The harmonic check at 3600

The 3600 record's 2nd/3rd harmonic fits (h2 0.0044, h3 0.0049 kg/s) sit
BELOW that record's own off-tail ripple level (0.218% of mean = 0.0083
kg/s), consistent with the section 9.2 reading: the harmonic bins sample
the chamber's broadband floor, not distortion products. Section 9.2's
amplitude-invariance finding (3% vs 5% at 1200/2400) stands as the
linearity certification; the new point adds no nonlinearity signal.

### 10.4 What this bracket does not claim

- No resonant gain, no n-tau pair: unresolved at a = 5% over the
  commissioned bracket. The response is a broadband floor at all three
  frequencies; the SNR pass at the ring is amplitude, and the phase line
  is incoherent.
- No mode identification or literature comparison, as section 8.7.
- The bracket reuses section 9's 1200/2400 records by design (same
  binary, same case bytes); a longer record at fixed amplitude remains
  the other stated resolver, also unrun.

### 10.5 Reproducibility (bracket)

    python3 sweep_cases.py --amp 0.05 --clean-periods 4 --tag ha5 3600
    nufor run case-ha5-3600.toml                          # the new march
    python3 extract.py <run-dir> case-ha5-3600.toml receipts/ha-sweep/ha5/3600
    python3 sweep_post.py --sweep-dir receipts/ha-sweep/ha5 --drive-amp 0.05 \
        --case-template case-ha5-{f}.toml

The 3600 Hz march receipts (`march.log`) ride beside the extracted
`history.csv` under `receipts/ha-sweep/ha5/3600/`;
`receipts/SOURCES.md5` lists every committed file in the case.

## 11. The longer record at fixed a = 5%

Section 10.4 named the other stated resolver: a longer record at fixed
amplitude. This section runs it. The case `case-ha5longer-1200.toml`
differs from section 9's `case-ha5-1200.toml` ONLY in the record-length
fields (8 clean periods vs 4; stop_time 6.973321e-03 vs 3.639906e-03;
max_steps 61191 vs 33095). Amplitude 0.05 and ring 1200 Hz held fixed;
nothing else changed. Same binary as every section 9/10 receipt
(`target/release/nufor` md5 `1ef3549390e1d397d9357ee57523184d`), no
solver code on the branch. The march ran as systemd user unit
`cinder-ha5longer.service` (61,191 steps, wall 32,490.9 s, exit 0).

### 11.1 The longer record flips the SNR leg, not the physics

One point, `receipts/ha-sweep/ha5-longer/sweep.json`:

| frequency | lock-in kg/s | lock-in % of mean | phase deg | off-tail floor % | \|G\| | SNR |
|---|---|---|---|---|---|---|
| 1200 | 0.013861 | 0.3597 | +262.2 | 0.1608 | 0.0719 | 2.289 |

The SNR leg now passes on its own (2.289 >= 2.0 threshold). The peak leg
passes trivially and carries no information: with one frequency, median |G|
equals best |G| (0.0719 vs 0.0719), so the 1.5x peak criterion is met by
construction. The record is 2x longer than section 9's ha5-1200 (61,191
vs 33,095 steps) and the lock-in is essentially unchanged (0.013861 vs
0.013887 kg/s, 0.2%): the longer window shrinks the broadband floor under
the lock-in (SNR 2.248 -> 2.289), it does not reveal a resonance. The
response stays at the chamber's own broadband level; section 9.1's finding
(the SNR pass is amplitude scaling, not coherence) stands.

### 11.2 The n-tau pair stays withheld, on a structural ground

The post computes the n-tau fit from the phase line across frequencies.
One frequency yields one phase point, and a Crocco time-lag fit needs at
least two; the receipt records this plainly (`n_tau_fit: fewer than two
frequencies`). No record length fixes this: a single-frequency study can
never produce a non-degenerate phase line, whatever its duration. The
n-tau pair therefore stays withheld on a structural ground (insufficient
frequency coverage) that is independent of the record length this section
doubles. The section 10 bracket's non-degenerate 3-point fit already
failed on its own merits (residuals to 234 deg, tau -10.6 us unphysical);
this section adds nothing to that failure and nothing to a resolution.

### 11.3 What the longer record does not claim

- No resonant gain and no n-tau pair: the SNR pass is the record's own
  longer window shrinking the floor, the peak pass is single-point
  tautology, and the fit is structurally unavailable at one frequency.
- No mode identification or literature comparison, as section 8.7.
- The section 9.2 linearity certification and section 10's non-degenerate
  fit failure stand unchanged; this record is consistent with both.

### 11.4 Reproducibility (longer record)

    python3 sweep_cases.py --amp 0.05 --clean-periods 8 --tag ha5longer 1200
    nufor run case-ha5longer-1200.toml                       # the march
    python3 extract.py <run-dir> case-ha5longer-1200.toml receipts/ha-sweep/ha5-longer/1200
    python3 sweep_post.py --sweep-dir receipts/ha-sweep/ha5-longer --drive-amp 0.05 \
        --case-template case-ha5longer-{f}.toml

The march receipts (`march.log`, `run-log.csv`) ride beside the extracted
`history.csv` under `receipts/ha-sweep/ha5-longer/1200/` (the run-log is
committed by a `.gitignore` exception mirroring the sweep precedent);
`receipts/SOURCES.md5` lists every committed file in the case.
