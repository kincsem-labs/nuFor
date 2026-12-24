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