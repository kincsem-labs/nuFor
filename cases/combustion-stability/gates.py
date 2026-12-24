#!/usr/bin/env python3
"""the combustion-stability driven gate.

the stability experiment drives the settled chamber by oscillating the
reservoir-inflow stagnation pressure, pt(t) = pt*(1 + a*sin(2*pi*f*t)), at
the chamber's own ring frequency, and reads the throat mass-flow response.
the zero-amplitude half of the experiment (a = 0 must be bit-identical to
the unforced march) is held by the Rust gate
crates/nufor-cli/tests/combustion_stability_gate.rs; this gate holds the
driven half on the committed record.

every check re-derives from the committed receipts with the same rule the
solver runs (the drive factor from crates/nufor-core/src/feed_system.rs,
the stationarity judge from crates/nufor-core/src/settle.rs), on the
standard library alone:

- the drive contract: the committed drive factor equals the solver's
  modulation rule exactly outside the on-window (factor 1) and follows
  1 + a*sin(2*pi*f*t) inside it. a drive that did not bite would fail here.
- the bounded response: the throat mass flow stays in a band around the
  bracket's adiabatic choked-flow baseline over the whole record. a driven
  chamber that ran away or collapsed would leave the band.
- the lock-in is present: the mass flow carries a fundamental at the drive
  frequency over the on-window, with a positive amplitude and a phase in
  range. this is a measurement of the forced response, not a resonant-gain
  threshold: one drive period cannot resolve a resonance against the
  chamber's own broadband ring, so the gain and the n-tau pair stay
  deferred to the multi-frequency sweep the method note sketches.
- the off-tail re-settles, the growth-rate sign: after the drive turns off,
  the trailing window of the mass flow qualifies under the solver's own
  stationarity rule, i.e. the response decays rather than grows.
- the posted driven.json re-derives from the committed history.csv: every
  field recomputed from the record equals the receipt's digits.

usage:
    python3 gates.py
"""
import json
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
RECEIPTS = os.path.join(HERE, "receipts")
DRIVEN_JSON = os.path.join(RECEIPTS, "driven.json")

sys.path.insert(0, HERE)
import driven_post  # noqa: E402  (the post's own derivation, reused here)

# contract tolerances, each with its measured source in PROVENANCE.md
DRIVE_CONTRACT_TOL = 1.0e-6   # the factor matches the solver's rule to ~5e-10
MDOT_MIN_OVER_BASELINE = 0.85  # measured 0.944; margin for a bounded march
MDOT_MAX_OVER_BASELINE = 1.10  # measured 1.003; a runaway would exceed this
LOCKIN_AMP_MIN_PCT = 0.01      # the forced response must be above the floor
LOCKIN_AMP_MAX_PCT = 5.0       # ... and below a divergence


def main():
    failures = []

    def check(name, ok, detail):
        print(("PASS " if ok else "FAIL ") + f"{name}: {detail}")
        if not ok:
            failures.append(name)

    # re-derive the whole post from the committed history.csv
    rows = driven_post.read_history()
    mod = driven_post.read_modulation()
    start, stop, freq = mod["start_time"], mod["stop_time"], mod["frequency_hz"]

    worst_in = worst_out = 0.0
    for _, t, _, d in rows:
        err = abs(d - driven_post.modulation_factor(mod, t))
        if start <= t < stop:
            worst_in = max(worst_in, err)
        else:
            worst_out = max(worst_out, err)

    ys = [y for _, _, y, _ in rows if y is not None]
    y_min, y_max = min(ys), max(ys)
    base = driven_post.BASELINE_MDOT

    on = [(t, y) for _, t, y, _ in rows if y is not None and start <= t < stop]
    A, B, on_mean = driven_post.fit_fundamental(
        [t for t, _ in on], [y for _, y in on], freq
    )
    lockin_amp = math.hypot(A, B)
    lockin_pct = lockin_amp / on_mean * 100.0
    lockin_phase = math.degrees(math.atan2(B, A) + math.pi / 2)

    off = [y for _, t, y, _ in rows if y is not None and t >= stop]
    ok_stat, reading = driven_post.qualifies(off[-driven_post.SETTLE_WINDOW:])

    # 1. the drive contract.
    check(
        "the drive factor follows the solver's rule exactly",
        worst_in <= DRIVE_CONTRACT_TOL and worst_out <= DRIVE_CONTRACT_TOL,
        f"worst error {worst_in:.2e} inside the on-window, {worst_out:.2e} "
        f"outside it (tolerance {DRIVE_CONTRACT_TOL:.0e})",
    )
    check(
        "the drive bites: the factor leaves 1 inside the window",
        max(abs(d - 1.0) for _, t, _, d in rows if start <= t < stop) > 0.5 * mod["amplitude"],
        f"the on-window factor spans +/-{mod['amplitude']:.0%} of pt",
    )

    # 2. the bounded response.
    check(
        "the response stays bounded around the choked-flow baseline",
        MDOT_MIN_OVER_BASELINE <= y_min / base <= y_max / base <= MDOT_MAX_OVER_BASELINE,
        f"mdot {y_min:.4f}..{y_max:.4f} kg/s = {y_min/base:.3f}..{y_max/base:.3f} "
        f"of the {base:.3f} kg/s baseline (band "
        f"{MDOT_MIN_OVER_BASELINE}..{MDOT_MAX_OVER_BASELINE})",
    )

    # 3. the lock-in is present (measurement, not a resonant threshold).
    check(
        "the response carries a fundamental at the drive frequency",
        LOCKIN_AMP_MIN_PCT < lockin_pct < LOCKIN_AMP_MAX_PCT
        and -180.0 <= lockin_phase <= 180.0,
        f"lock-in {lockin_amp:.5f} kg/s = {lockin_pct:.3f}% of the on-window "
        f"mean, phase {lockin_phase:+.1f} deg; one period, so this is the "
        f"forced response, not a resolved resonant gain",
    )

    # 4. the off-tail re-settles: the growth-rate sign is decay.
    check(
        "the off-tail window re-settles under the solver's stationarity rule",
        ok_stat,
        f"trailing {driven_post.SETTLE_WINDOW} after drive-off: mean "
        f"{reading.get('mean', float('nan')):.4f} kg/s, noise "
        f"{reading.get('noise', float('nan'))*100:.3f}%, drift bias "
        f"{reading.get('drift_bias', float('nan'))*100:.3f}% -> the driven "
        f"chamber decays back, it does not grow",
    )

    # 5. the posted receipt re-derives from the committed record.
    with open(DRIVEN_JSON) as handle:
        posted = json.load(handle)
    mine = {
        "drive_contract.worst_error_inside_on_window": worst_in,
        "drive_contract.worst_error_outside_on_window": worst_out,
        "response.mdot_min_kg_s": y_min,
        "response.mdot_max_kg_s": y_max,
        "lockin.amplitude_kg_s": lockin_amp,
        "lockin.phase_vs_drive_deg": lockin_phase,
        "off_tail.mean": reading.get("mean"),
        "off_tail.stationary": ok_stat,
    }
    posted_flat = {
        "drive_contract.worst_error_inside_on_window": posted["drive_contract"]["worst_error_inside_on_window"],
        "drive_contract.worst_error_outside_on_window": posted["drive_contract"]["worst_error_outside_on_window"],
        "response.mdot_min_kg_s": posted["response"]["mdot_min_kg_s"],
        "response.mdot_max_kg_s": posted["response"]["mdot_max_kg_s"],
        "lockin.amplitude_kg_s": posted["lockin"]["amplitude_kg_s"],
        "lockin.phase_vs_drive_deg": posted["lockin"]["phase_vs_drive_deg"],
        "off_tail.mean": posted["off_tail"]["mean"],
        "off_tail.stationary": posted["off_tail"]["stationary"],
    }
    exact = all(
        (mine[k] == posted_flat[k]) if isinstance(mine[k], bool)
        else math.isclose(mine[k], posted_flat[k], rel_tol=0.0, abs_tol=0.0)
        for k in mine
    )
    check(
        "the posted driven.json re-derives from the committed history",
        exact,
        f"lock-in {posted['lockin']['amplitude_kg_s']:.6f} kg/s, off-tail mean "
        f"{posted['off_tail']['mean']:.6f} kg/s; every field recomputed from "
        f"history.csv equals the receipt's digits",
    )

    # 6. the frequency-sweep gate. the sweep rung adds the multi-frequency
    # leg (PR #61 withheld the resonant gain + n-tau pair for lack of one);
    # its full check suite runs here through the same collector so the
    # case-gate suite holds both legs together. the sweep gate re-derives
    # from the committed receipts/sweep/ records on the standard library
    # alone, through the same pure computation the post ran.
    import sweep_gates  # noqa: F401  (the sweep gate, reused here)

    sweep_gates.run_checks(check)

    if failures:
        print("FAILED: " + "; ".join(failures))
        return 1
    print("passed")
    return 0


if __name__ == "__main__":
    sys.exit(main())