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
import sweep_gates  # noqa: E402  (the sweep gate's re-derivation, reused here)
import sweep_post  # noqa: E402  (compute_frequency / assemble for the longer record)

# contract tolerances, each with its measured source in PROVENANCE.md
DRIVE_CONTRACT_TOL = 1.0e-6   # the factor matches the solver's rule to ~5e-10
MDOT_MIN_OVER_BASELINE = 0.85  # measured 0.944; margin for a bounded march
MDOT_MAX_OVER_BASELINE = 1.10  # measured 1.003; a runaway would exceed this
LOCKIN_AMP_MIN_PCT = 0.01      # the forced response must be above the floor
LOCKIN_AMP_MAX_PCT = 5.0       # ... and below a divergence


# the longer-record rung: a single a = 5% record at the ring (1200 Hz)
# with a longer clean window than the ha5 bracket's 4 clean periods.
# its sweep.json lives under receipts/ha-sweep/ha5-longer/ and is gated by
# the same bitwise re-derivation the sweep gate uses, drive_amp 0.05.
HA_LONGER_DIR = os.path.join(RECEIPTS, "ha-sweep", "ha5-longer")
HA_LONGER_JSON = os.path.join(HA_LONGER_DIR, "sweep.json")
HA_LONGER_CASE = os.path.join(HERE, "case-ha5longer-{f}.toml")


def run_ha_longer_checks(check):
    """re-derive the committed ha5-longer sweep.json from history.csv and
    gate the drive contract, bite, bounded response and clean window.

    a single frequency cannot yield a Crocco n-tau pair (fit_n_tau needs
    >= 2 frequencies), so the pair is withheld; the verdict rests on the
    SNR leg only (the peak leg is vacuous with one frequency).
    """
    if not os.path.isdir(HA_LONGER_DIR):
        check(
            "the a = 5% longer record was marched",
            False,
            f"no {HA_LONGER_DIR}/: the longer record was never run",
        )
        return
    freqs = sweep_post.sweep_frequencies(HA_LONGER_DIR)
    if not freqs:
        check(
            "the a = 5% longer record carries history.csv",
            False,
            f"no swept frequencies under {HA_LONGER_DIR}",
        )
        return
    with open(HA_LONGER_JSON) as handle:
        posted = json.load(handle)
    per_freq = []
    mods = {}
    worst_contract = 0.0
    all_bounded = True
    all_bite = True
    min_clean = float("inf")
    for f in freqs:
        ftag = str(int(round(f)))
        rows = sweep_post.read_history(
            os.path.join(HA_LONGER_DIR, ftag, "history.csv")
        )
        mod = sweep_post.read_modulation(HA_LONGER_CASE.format(f=ftag))
        mods[f] = (rows, mod)
        per_freq.append(sweep_post.compute_frequency(rows, mod, f, 0.05))
        r = per_freq[-1]
        wc = max(
            r["drive_contract"]["worst_error_inside_on_window"],
            r["drive_contract"]["worst_error_outside_on_window"],
        )
        worst_contract = max(worst_contract, wc)
        resp = r["response"]
        if not (
            MDOT_MIN_OVER_BASELINE
            <= resp["mdot_min_over_baseline"]
            <= resp["mdot_max_over_baseline"]
            <= MDOT_MAX_OVER_BASELINE
        ):
            all_bounded = False
        start, stop = mod["start_time"], mod["stop_time"]
        span = max(
            (abs(d - 1.0) for _, t, _, d in rows if start <= t < stop),
            default=0.0,
        )
        if span <= 0.5 * mod["amplitude"]:
            all_bite = False
        cp = r["clean_window"]["clean_periods"]
        if cp < min_clean:
            min_clean = cp
    mine_per = [dict(r) for r in per_freq]
    mine_summary = sweep_post.assemble(mine_per, 0.05)
    mine = {
        "case": "combustion-stability frequency sweep",
        "drive_amplitude": 0.05,
        "transient_steps_dropped": sweep_post.TRANSIENT_STEPS,
        "frequencies_hz": freqs,
        "per_frequency": mine_per,
        "summary": mine_summary,
    }
    d = sweep_gates.diff_tree(mine, posted)
    check(
        "the posted ha5-longer sweep.json re-derives from history bitwise",
        d is None,
        d if d else f"every field of {len(freqs)} per-frequency records and the summary recomputed from history.csv equals the receipt's digits",
    )
    check(
        "the drive factor follows the solver's rule at every frequency",
        worst_contract <= DRIVE_CONTRACT_TOL,
        f"worst error {worst_contract:.2e} over {len(freqs)} frequencies (tolerance {DRIVE_CONTRACT_TOL:.0e})",
    )
    check(
        "the drive bites at every frequency",
        all_bite,
        f"the on-window factor spans +/-5% of pt at each of {freqs}",
    )
    check(
        "the response stays bounded at every frequency",
        all_bounded,
        f"mdot stays in {MDOT_MIN_OVER_BASELINE}..{MDOT_MAX_OVER_BASELINE} of the {driven_post.BASELINE_MDOT} kg/s baseline over every record",
    )
    check(
        "the clean window spans at least two drive periods per frequency",
        min_clean >= sweep_gates.MIN_CLEAN_PERIODS - 0.01,
        f"shortest clean window {min_clean:.3f} periods "
        f"(minimum {sweep_gates.MIN_CLEAN_PERIODS})",
    )
    # verdict consistency: single frequency -> n-tau not derivable (fit_n_tau
    # needs >= 2 frequencies), so the pair is withheld; the verdict rests on
    # the SNR leg only (peak leg vacuous with one frequency).
    v_post = posted["summary"]["verdict"]
    v_mine = mine_summary["verdict"]
    n_tau_present = v_post.get("n_tau_fit") is not None
    check(
        "the posted ha5-longer verdict matches the re-derived criteria",
        (
            v_post["resolved"] == v_mine["resolved"]
            and v_post["snr_criterion_met"] == v_mine["snr_criterion_met"]
            and v_post["peak_criterion_met"] == v_mine["peak_criterion_met"]
            and n_tau_present == bool(v_mine["resolved"])
        ),
        f"resolved={v_post['resolved']}, best SNR "
        f"{posted['summary']['snr']['best_snr']:.3f} at "
        f"{posted['summary']['snr']['best_frequency_hz']:g} Hz, n-tau fit "
        f"{'present' if n_tau_present else 'withheld'} (single frequency -> "
        f"Crocco fit not derivable)",
    )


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
    sweep_gates.run_checks(check)

    # 7. the a = 5% longer record (run_log + sweep.json under
    #    receipts/ha-sweep/ha5-longer/): single-frequency ring record at
    #    the commissioned 5% amplitude, gated by bitwise re-derivation.
    run_ha_longer_checks(check)

    if failures:
        print("FAILED: " + "; ".join(failures))
        return 1
    print("passed")
    return 0


if __name__ == "__main__":
    sys.exit(main())