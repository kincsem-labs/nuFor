#!/usr/bin/env python3
"""generate the frequency-sweep driven cases from the single-period case.

the sweep reuses PR #61's driven contract exactly: the same chamber
(case-baseline.toml, byte-identical to engine-wall-bracket/wall-adiabatic.toml),
the same reservoir-inflow modulation factor (crates/nufor-core/src/feed_system.rs
reservoir_modulation_factor), the same amplitude a = 0.01 of pt, the same start
time. the ONLY thing that changes per frequency is the drive frequency and the
step budget that buys enough clean drive periods to drop the startup transient.

this is the honest-negative rung's instrument: a = 1% is held FIXED (raising it
to manufacture a resonance would change the operating point and violate the
honesty bar). the sweep reads whether the chamber's resonant response is
resolvable above its own broadband ring at that amplitude.

per-frequency record layout (chosen from the measured step rate and the method
note's ring estimate):

    on-window = transient steps + clean drive periods
    transient steps  the chamber establishing from the quasi-1D seed under
                     drive (PR #61 saw the dip recover by ~step 1500; 2500 is a
                     safe margin). dropped in the lock-in fit, kept in the
                     receipt for transparency.
    clean periods    >= 2 drive periods over which the lock-in amplitude and
                     phase are fitted (one period overstates via the transient,
                     PR #61 PROVENANCE section 6).
    off-tail         drive off; the chamber's own broadband ring gives the
                     noise-floor reference the lock-in is judged against.

the case is written by targeted text replacement on case-driven.toml so the
physics, mesh, initial condition, body polygon and injector area ride through
byte-identical; only [boundaries.modulation] frequency_hz/stop_time, [time]
max_steps and [metadata] change.

usage:
    python3 sweep_cases.py <freq_hz> [<freq_hz> ...]   # write case-sweep-<f>.toml
    python3 sweep_cases.py --plan                      # show the frequency plan + costs

the generated cases are the experiment record; they are committed. the marched
vtk/snapshots stay gitignored (cases/**/*.vtk) and live in a scratch run dir.
"""
import math
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
DRIVEN = os.path.join(HERE, "case-driven.toml")

# the mean step of PR #61's driven record (receipts/history.csv), s/step. the
# march's dt is CFL-set on the same grid/physics, so this is a faithful budget
# estimate; the post reads the ACTUAL t from each snapshot, so a small dt drift
# only shifts where the drive turns off in steps, never the measurement.
DT_MEAN = 1.1864376128949721e-07

# record layout, in steps.
TRANSIENT_STEPS = 2500   # chamber establishing from seed under drive (dropped in fit)
CLEAN_PERIODS = 2        # >= 2 clean drive periods for the lock-in fit (brief minimum)
OFFTAIL_STEPS = 1500     # drive-off broadband ring (noise-floor reference)
MARGIN_STEPS = 1000      # slack so max_steps always covers on-window + off-tail

# the frequency plan. the ring is re-derived at ~1189.6 Hz (PR #61: bracket ring
# period 7085 steps at this record's dt); the method note's quarter-wave estimate
# is ~2.3 kHz. the probe brackets the ring with the ring itself (1200 Hz) and an
# off-resonance control far from both (3600 Hz, #61's control frequency). the
# third point, 2400 Hz, sits just above the quarter-wave estimate and below the
# off-resonance control: it is the nearest acoustic-mode candidate to the ring,
# so it tests whether any resonant gain appears near the chamber's own acoustic
# scale rather than only at the (bulk/feed-coupled) ring. the below-ring points
# (1000/1400 Hz) were dropped from the plan: their periods are the longest
# (1000 Hz alone costs ~3.2 h of solo march), the three marched frequencies
# already fill the ~6 h wall budget, and the probe brackets the ring from both
# sides (the ring below, the off-resonance control above).
PROBE_FREQS = [1200.0, 3600.0]
BRACKET_FREQS = [2400.0]   # the nearest acoustic-mode candidate above the ring


def period_steps(freq):
    return 1.0 / (freq * DT_MEAN)


def budget(freq, clean_periods=CLEAN_PERIODS):
    """return (stop_time, max_steps, on_window_steps) for a frequency."""
    ps = period_steps(freq)
    on = int(round(TRANSIENT_STEPS + clean_periods * ps))
    start = 1.0e-5
    stop = start + on * DT_MEAN
    max_steps = on + OFFTAIL_STEPS + MARGIN_STEPS
    return stop, max_steps, on


def render(freq):
    """produce the case-sweep-<f>.toml text from case-driven.toml."""
    text = open(DRIVEN).read()
    stop, max_steps, on = budget(freq)
    ps = period_steps(freq)

    # metadata: name + description
    text = re.sub(
        r'name = "combustion-stability-driven"',
        f'name = "combustion-stability-sweep-{int(round(freq))}"',
        text,
        count=1,
    )
    text = re.sub(
        r'description = "the reference chamber driven at its own ring frequency.*?"',
        (
            'description = "frequency-sweep rung: the reference chamber driven at '
            f'{freq:g} Hz by a 1% reservoir-pressure modulation for {on} steps '
            f'({TRANSIENT_STEPS} transient + {CLEAN_PERIODS} clean periods), then '
            'off; reads the throat mass-flow lock-in to assemble |G(omega)|"'
        ),
        text,
        count=1,
    )

    # modulation block: frequency + stop_time (amplitude and start stay #61's)
    text = re.sub(
        r"frequency_hz = 1200\.0",
        f"frequency_hz = {freq:g}",
        text,
        count=1,
    )
    text = re.sub(
        r"stop_time = 8\.433333e-04",
        f"stop_time = {stop:.6e}",
        text,
        count=1,
    )

    # time block: max_steps
    text = re.sub(
        r"max_steps = 9000",
        f"max_steps = {max_steps}",
        text,
        count=1,
    )

    # update the drive comment so the case states its own record honestly
    text = re.sub(
        r"# The stability experiment's forcing:.*?then off so the off-resonance decay tail gives the growth-rate sign\.",
        (
            "# The frequency-sweep forcing: a sinusoidal reservoir pressure of amplitude\n"
            "# 1% of the 12 MPa supply at this frequency, on for the transient + clean\n"
            "# periods then off so the off-tail gives the chamber's own broadband ring.\n"
            "# Amplitude is held at PR #61's 1% (the honest-negative rung does not raise\n"
            "# it to manufacture a resonance)."
        ),
        text,
        count=1,
        flags=re.S,
    )
    return text, stop, max_steps, on, ps


def main():
    args = sys.argv[1:]
    if not args:
        print(__doc__)
        return 2
    if args[0] == "--plan":
        print(f"{'freq':>7} {'steps/period':>13} {'on-window':>10} "
              f"{'stop_time':>13} {'max_steps':>10} {'wall@0.527':>11}")
        for f in PROBE_FREQS + BRACKET_FREQS:
            stop, ms, on = budget(f)
            ps = period_steps(f)
            tag = "probe" if f in PROBE_FREQS else "bracket"
            print(f"{f:>7g} {ps:>13.0f} {on:>10} {stop:>13.4e} {ms:>10} "
                  f"{ms*0.527/3600:>8.2f}h  [{tag}]")
        return 0
    written = []
    for tok in args:
        freq = float(tok)
        text, stop, max_steps, on, ps = render(freq)
        path = os.path.join(HERE, f"case-sweep-{int(round(freq))}.toml")
        with open(path, "w") as handle:
            handle.write(text)
        written.append((path, freq, stop, max_steps, on, ps))
        print(f"wrote {path}")
        print(f"  freq {freq:g} Hz  period {ps:.0f} steps  on-window {on} steps  "
              f"stop {stop:.6e}  max_steps {max_steps}")
    return 0


if __name__ == "__main__":
    sys.exit(main())