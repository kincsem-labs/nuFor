#!/usr/bin/env python3
"""generate the frequency-sweep driven cases from the single-period case.

the sweep reuses PR #61's driven contract exactly: the same chamber
(case-baseline.toml, byte-identical to engine-wall-bracket/wall-adiabatic.toml),
the same reservoir-inflow modulation factor (crates/nufor-core/src/feed_system.rs
reservoir_modulation_factor), the same start time. the amplitude is a parameter:
PR #61/#65 ran a = 0.01; the high-amplitude rung (this run) commissions a = 0.03
(headline) and a = 0.05 (nonlinear-probe bracket). the clean-period count is a
parameter too: #65 ran >= 2 clean periods; the high-amplitude rung runs >= 4.

the default invocation (no flags) regenerates the #65 layout (a = 1%, 2 clean
periods) under the #65 naming:

    python3 sweep_cases.py 1200 2400 3600          # case-sweep-<f>.toml, a=1%, 2 periods
    python3 sweep_cases.py --plan                  # show the frequency plan + costs

the high-amplitude rung passes an amplitude, a clean-period count and a tag:

    python3 sweep_cases.py --amp 0.03 --clean-periods 4 --tag ha3 1200
    python3 sweep_cases.py --amp 0.05 --clean-periods 4 --tag ha5 1200

which writes case-ha3-1200.toml / case-ha5-1200.toml (amplitude in the modulation
block, longer on-window, retitled metadata). the receipts land in
receipts/sweep-<tag>/<f>/ (the post/gates take --root), keeping the committed #65
records under receipts/sweep/ untouched.

per-frequency record layout (chosen from the measured step rate and the method
note's ring estimate):

    on-window = transient steps + clean drive periods
    transient steps  the chamber establishing from the quasi-1D seed under
                     drive (PR #61 saw the dip recover by ~step 1500; 2500 is a
                     safe margin). dropped in the lock-in fit, kept in the
                     receipt for transparency. NOT re-tuned for the new run.
    clean periods    >= 2 drive periods over which the lock-in amplitude and
                     phase are fitted (#65's minimum); the high-amplitude rung
                     uses 4 (the brief's >=4-6 record length).
    off-tail         drive off; the chamber's own broadband ring gives the
                     noise-floor reference the lock-in is judged against.

the case is written by targeted text replacement on case-driven.toml so the
physics, mesh, initial condition, body polygon and injector area ride through
byte-identical; only [boundaries.modulation] amplitude/frequency_hz/stop_time,
[time] max_steps, [metadata] and the forcing comment change.

usage:
    python3 sweep_cases.py <freq_hz> [<freq_hz> ...]   # write case-sweep-<f>.toml
    python3 sweep_cases.py --amp A --clean-periods N --tag TAG <freq_hz> ...
    python3 sweep_cases.py --plan                      # show the frequency plan + costs

the generated cases are the experiment record; they are committed. the marched
vtk/snapshots stay gitignored (cases/**/*.vtk) and live in a scratch run dir.
"""
import argparse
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
DEFAULT_CLEAN = 2        # #65's minimum clean drive periods
OFFTAIL_STEPS = 1500     # drive-off broadband ring (noise-floor reference)
MARGIN_STEPS = 1000      # slack so max_steps always covers on-window + off-tail


def period_steps(freq):
    return 1.0 / (freq * DT_MEAN)


def budget(freq, clean_periods=DEFAULT_CLEAN):
    """return (stop_time, max_steps, on_window_steps) for a frequency.

    max_steps is exactly on-window + off-tail (the margin #65 carried was
    slack; the march stops at the last snapshot past the off-tail, which is
    all the noise-floor reference needs).
    """
    ps = period_steps(freq)
    on = int(round(TRANSIENT_STEPS + clean_periods * ps))
    start = 1.0e-5
    stop = start + on * DT_MEAN
    max_steps = on + OFFTAIL_STEPS + MARGIN_STEPS
    return stop, max_steps, on


def amplitude_pct(amp):
    return f"{amp * 100.0:g}%"


def render(freq, amp, clean_periods, tag):
    """produce the case text from case-driven.toml."""
    text = open(DRIVEN).read()
    stop, max_steps, on = budget(freq, clean_periods)
    ps = period_steps(freq)
    amp_s = f"{amp:g}"
    pct = amplitude_pct(amp)
    slug = f"-{tag}" if tag else ""
    name = f"combustion-stability-sweep{slug}-{int(round(freq))}"

    # metadata: name + description
    text = re.sub(
        r'name = "combustion-stability-driven"',
        f'name = "{name}"',
        text,
        count=1,
    )
    text = re.sub(
        r'description = "the reference chamber driven at its own ring frequency.*?"',
        (
            f'description = "frequency-sweep rung: the reference chamber driven at '
            f'{freq:g} Hz by a {pct} reservoir-pressure modulation for {on} steps '
            f'({TRANSIENT_STEPS} transient + {clean_periods} clean periods), then '
            'off; reads the throat mass-flow lock-in to assemble |G(omega)|"'
        ),
        text,
        count=1,
    )

    # modulation block: amplitude + frequency + stop_time (start stays #61's)
    text = re.sub(
        r"amplitude = 0\.01",
        f"amplitude = {amp_s}",
        text,
        count=1,
    )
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

    # update the forcing comment so the case states its own record honestly
    text = re.sub(
        r"# The stability experiment's forcing:.*?then off so the off-resonance decay tail gives the growth-rate sign\.",
        (
            "# The frequency-sweep forcing: a sinusoidal reservoir pressure of amplitude\n"
            f"# {pct} of the 12 MPa supply at this frequency, on for the transient +\n"
            f"# {clean_periods} clean periods then off so the off-tail gives the chamber's own\n"
            "# broadband ring. The amplitude is commissioned by the goal owner for the\n"
            "# high-amplitude rung (3% headline, 5% nonlinear-probe bracket); it is not\n"
            "# raised further to manufacture a resonance."
        ),
        text,
        count=1,
        flags=re.S,
    )
    return text, stop, max_steps, on, ps


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("freqs", nargs="*", help="drive frequencies in Hz")
    ap.add_argument("--amp", type=float, default=0.01,
                    help="drive amplitude as a fraction of pt (default 0.01 = #65)")
    ap.add_argument("--clean-periods", type=int, default=DEFAULT_CLEAN,
                    help=f"clean drive periods after the transient (default {DEFAULT_CLEAN})")
    ap.add_argument("--tag", default="",
                    help="case-name tag, e.g. 'ha3' -> case-ha3-<f>.toml (empty = #65 naming)")
    ap.add_argument("--plan", action="store_true", help="show the plan, write nothing")
    args = ap.parse_args()

    tag = args.tag.strip()
    amp = args.amp
    cp = args.clean_periods

    if args.plan:
        print(f"amp={amp:g}  clean_periods={cp}  tag={tag or '(none, #65 naming)'}")
        print(f"{'freq':>7} {'steps/period':>13} {'on-window':>10} "
              f"{'stop_time':>13} {'max_steps':>10} {'wall@0.53':>11}")
        for tok in args.freqs or ["1200", "2400"]:
            f = float(tok)
            stop, ms, on = budget(f, cp)
            ps = period_steps(f)
            print(f"{f:>7g} {ps:>13.0f} {on:>10} {stop:>13.4e} {ms:>10} "
                  f"{ms*0.53/3600:>8.2f}h")
        return 0

    if not args.freqs:
        print(__doc__)
        return 2

    written = []
    for tok in args.freqs:
        freq = float(tok)
        text, stop, max_steps, on, ps = render(freq, amp, cp, tag)
        name = f"case-{tag + '-' if tag else 'sweep-'}{int(round(freq))}.toml"
        path = os.path.join(HERE, name)
        with open(path, "w") as handle:
            handle.write(text)
        written.append(path)
        print(f"wrote {path}")
        print(f"  amp {amp:g}  freq {freq:g} Hz  period {ps:.0f} steps  "
              f"on-window {on} steps  stop {stop:.6e}  max_steps {max_steps}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
