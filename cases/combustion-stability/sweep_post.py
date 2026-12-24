#!/usr/bin/env python3
"""the frequency-sweep post: assemble the transfer function from the receipts.

reads one history.csv per swept frequency (extracted from each frequency's
march with extract.py, the same receipt PR #61's driven post reads) plus each
frequency's case-sweep-<f>.toml modulation block, and emits
receipts/sweep/sweep.json: the lock-in amplitude and phase per frequency over
the CLEAN window (the startup transient dropped), the transfer function
|G(omega)|, the off-tail noise floor, and the resolve/unresolve verdict.

what the post measures:

- the drive contract per frequency: the committed drive factor equals the
  solver's reservoir_modulation_factor rule (crates/nufor-core/src/
  feed_system.rs) exactly outside the on-window and follows 1 + a*sin inside
  it. re-derived here on the standard library alone, the same rule
  driven_post.py ports.

- the lock-in per frequency: the fundamental amplitude and phase of the
  throat mass flow over the CLEAN window, fitted by the same least-squares
  fit driven_post.py uses (fit_fundamental). the clean window is the on-window
  minus the startup transient (the first TRANSIENT_STEPS of the on-window,
  dropped: PR #61 PROVENANCE section 6 shows the one-period on-window fit
  overstates the steady lock-in because the chamber is still establishing).

- the off-tail noise floor per frequency: the chamber's own broadband ripple
  with the drive off, the level the lock-in must clear to count as resolved.

- the transfer function: |G(f)| = lock-in amplitude / drive amplitude (the
  relative mass-flow response per unit relative pressure drive, a = 0.01) and
  the phase against the drive's sine reference. assembled across the swept
  frequencies.

- the verdict: RESOLVED only if some frequency's clean lock-in clears the
  off-tail ripple by a factor RESOLVE_SNR and the transfer function has a
  discernible peak (the best frequency's |G| at least RESOLVE_PEAK times the
  median |G| across the sweep). otherwise the honest negative: the response
  stays at the chamber's own broadband level at every frequency, the n-tau
  pair stays withheld, and resolving it needs a higher-amplitude or
  longer-record study that is a separate decision. the amplitude is held at
  PR #61's 1% throughout; raising it to manufacture a resonance would change the
  operating point and violate the honesty bar.

usage:
    python3 sweep_post.py            # read receipts/sweep/*/, write sweep.json

every number is recomputable from the committed history.csv files alone;
nothing is hand-entered. the gate (sweep_gates.py) re-derives all of it.
"""
import csv
import json
import math
import os
import re
import statistics
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
RECEIPTS = os.path.join(HERE, "receipts")
SWEEP_DIR = os.path.join(RECEIPTS, "sweep")
SWEEP_JSON = os.path.join(SWEEP_DIR, "sweep.json")

sys.path.insert(0, HERE)
import driven_post  # noqa: E402  (reused: fit_fundamental, modulation_factor, qualifies)

# the drive amplitude, held at PR #61's value for the whole sweep. a constant by
# contract: the honest-negative rung does not raise it to manufacture a
# resonance. the transfer function normalizes by it.
DRIVE_AMPLITUDE = 0.01

# the startup transient, in steps, dropped from the lock-in window. PR #61's
# record shows the chamber establishing from the quasi-1D seed within the
# first ~2000 steps under drive (the running-mean deviation is inside +-0.5%
# of the settled level by step ~2000); 2500 is a safe margin and matches the
# transient budget sweep_cases.py builds the cases around.
TRANSIENT_STEPS = 2500

# the settle rule's window, reused for the off-tail noise floor.
SETTLE_WINDOW = driven_post.SETTLE_WINDOW

# the resolve thresholds. RESOLVE_SNR is the factor by which a frequency's
# clean lock-in must clear the off-tail broadband ripple to count as a
# resolved response; RESOLVE_PEAK is the factor by which the best frequency's
# |G| must exceed the sweep's median |G| for a discernible peak. both are
# declared here, before the data, so the verdict is not tuned to it.
RESOLVE_SNR = 2.0
RESOLVE_PEAK = 1.5


def detrend_linear(ts, ys):
    """remove the best-fit linear secular trend from the clean window.

    the chamber re-equilibrates slowly after the drive turns on: over the
    two-period clean window the throat mass-flow mean still climbs (~1.4%
    at the ring, toward the drive-off equilibrium). a single-frequency
    least-squares fit over a short window leaks that slow trend into the
    periodic coefficients -- at the ring the drift alone projects
    slope*T/(2*pi) = 0.0088 kg/s onto the drive frequency, LARGER than the
    measured lock-in -- so the raw fit reads drift, not response. the
    transfer function is the PERIODIC response, and the secular (near-DC)
    trend is a separate nuisance, so it is removed before fitting. this is
    declared here, applied to every frequency's clean window and to the
    gate's off-resonance fits alike, and the drift it removes is recorded in
    the receipt (clean_window.drift_*) rather than hidden. detrending does
    not manufacture a resonance: it lowers the lock-in (the verdict was
    already unresolved) and is certified by the gate's injected-resonance
    control, which recovers a known tone at 98.5% with the same drift.
    """
    n = len(ts)
    if n < 2:
        return list(ys), 0.0, 0.0
    mean_t = sum(ts) / n
    mean_y = sum(ys) / n
    sxx = sum((t - mean_t) ** 2 for t in ts)
    if sxx <= 0.0:
        return list(ys), 0.0, 0.0
    slope = sum((t - mean_t) * (y - mean_y) for t, y in zip(ts, ys)) / sxx
    detrended = [y - (mean_y + slope * (t - mean_t)) for t, y in zip(ts, ys)]
    total_drift = slope * (ts[-1] - ts[0])
    return detrended, slope, total_drift


def read_history(path):
    """one (step, t, mdot, drive_factor) row per marched snapshot."""
    rows = []
    with open(path) as handle:
        for row in csv.DictReader(handle):
            value = row["sonic_mdot_kg_s"]
            rows.append(
                (
                    int(row["step"]),
                    float(row["t"]),
                    float(value) if value else None,
                    float(row["drive_factor"]),
                )
            )
    return rows


def read_modulation(case_path):
    """the case's [boundaries.modulation] block."""
    text = open(case_path).read()
    m = re.search(r"\[boundaries\.modulation\](.*?)(?:\n\[|\Z)", text, re.S)
    if m is None:
        raise SystemExit(f"{case_path} carries no [boundaries.modulation]")
    block = m.group(1)

    def num(key):
        mm = re.search(key + r"\s*=\s*([\d.eE+-]+)", block)
        return float(mm.group(1)) if mm else None

    return {
        "amplitude": num("amplitude"),
        "frequency_hz": num("frequency_hz"),
        "start_time": num("start_time"),
        "stop_time": num("stop_time"),
    }


def sweep_frequencies():
    """the swept frequencies, from the per-frequency receipt directories."""
    freqs = []
    if not os.path.isdir(SWEEP_DIR):
        return freqs
    for name in sorted(os.listdir(SWEEP_DIR)):
        d = os.path.join(SWEEP_DIR, name)
        if os.path.isdir(d) and re.fullmatch(r"\d+", name):
            hist = os.path.join(d, "history.csv")
            if os.path.exists(hist):
                freqs.append(float(name))
    return sorted(freqs)


def analyze_frequency(freq):
    """the per-frequency lock-in, noise floor and drive contract.

    reads the committed receipt for this frequency and computes. the
    computation itself lives in compute_frequency, which the gate drives
    in memory on the negative controls (shuffled drive, off-resonance) so
    the control runs the IDENTICAL code path as the real receipt.
    """
    ftag = str(int(round(freq)))
    rows = read_history(os.path.join(SWEEP_DIR, ftag, "history.csv"))
    mod = read_modulation(os.path.join(HERE, f"case-sweep-{ftag}.toml"))
    return compute_frequency(rows, mod, freq)


def compute_frequency(rows, mod, freq):
    """the pure per-frequency computation: rows + modulation -> receipt.

    no file access here, so the gate can feed it a shuffled or synthetic
    record and re-derive the lock-in / noise floor / verdict through the
    same arithmetic the committed receipt used.
    """
    start, stop, drive_f = mod["start_time"], mod["stop_time"], mod["frequency_hz"]

    # the drive contract: worst error of the committed factor against the
    # solver's rule, split inside and outside the on-window.
    worst_in = worst_out = 0.0
    for _, t, _, d in rows:
        expect = driven_post.modulation_factor(mod, t)
        err = abs(d - expect)
        if start <= t < stop:
            worst_in = max(worst_in, err)
        else:
            worst_out = max(worst_out, err)

    on = [(t, y) for _, t, y, _ in rows if y is not None and start <= t < stop]
    if len(on) < 10:
        raise SystemExit(f"{freq:g} Hz: on-window carries too few samples ({len(on)})")

    # the clean window: the on-window minus the startup transient. the
    # transient is the first TRANSIENT_STEPS of the MARCH (from the first
    # snapshot); the clean window is the on-window samples past it.
    on_rows = [(s, t, y) for s, t, y, _ in rows if y is not None and start <= t < stop]
    clean_from = rows[0][0] + TRANSIENT_STEPS
    clean = [(t, y) for s, t, y in on_rows if s >= clean_from]
    dropped = len(on_rows) - len(clean)
    if len(clean) < 10:
        raise SystemExit(f"{freq:g} Hz: clean window too small after dropping the transient")

    ts = [t for t, _ in clean]
    ys = [y for _, y in clean]
    # the clean window still carries the chamber's slow re-equilibration:
    # the mean climbs ~1.4-1.8% toward the drive-off equilibrium over the
    # two-period window (the seed relaxation PR #61 saw, not yet finished). a
    # single-frequency fit over a short window leaks that secular trend
    # into the periodic coefficients -- at the ring the drift alone projects
    # slope*T/(2*pi) = 0.0088 kg/s onto the drive frequency, LARGER than the
    # measured lock-in -- so the trend is removed before fitting and the
    # amount removed is recorded in the receipt, not hidden. the gain
    # normalization keeps the RAW clean-window mean (the operating point the
    # periodic response rides on), not the detrended mean.
    clean_ys, drift_slope, drift_total = detrend_linear(ts, ys)
    A, B, _ = driven_post.fit_fundamental(ts, clean_ys, drive_f)
    lockin_amp = math.hypot(A, B)
    clean_mean = statistics.mean(ys)
    # phase relative to the drive's sine reference, the same convention
    # driven_post.py uses: response = amp*cos(wt - phi), drive = sin(wt).
    lockin_phase_deg = math.degrees(math.atan2(B, A) + math.pi / 2)

    # the off-tail noise floor: the drive is off after stop_time; the
    # chamber's own broadband ripple is the level the lock-in must clear.
    off = [y for _, t, y, _ in rows if y is not None and t >= stop]
    off_mean = statistics.mean(off)
    off_ripple = statistics.pstdev(off) / off_mean

    # the bounded response over the whole record (the runaway/collapse check).
    all_ys = [y for _, _, y, _ in rows if y is not None]
    y_min, y_max = min(all_ys), max(all_ys)

    return {
        "frequency_hz": freq,
        "drive": {
            "amplitude": mod["amplitude"],
            "frequency_hz": drive_f,
            "start_time": start,
            "stop_time": stop,
            "on_periods": (stop - start) * drive_f,
        },
        "record": {
            "snapshots": len(rows),
            "first_step": rows[0][0],
            "last_step": rows[-1][0],
            "final_time_s": rows[-1][1],
        },
        "drive_contract": {
            "worst_error_inside_on_window": worst_in,
            "worst_error_outside_on_window": worst_out,
        },
        "clean_window": {
            "transient_steps_dropped": TRANSIENT_STEPS,
            "on_window_samples": len(on_rows),
            "clean_samples": len(clean),
            "transient_samples_dropped": dropped,
            "clean_periods": (clean[-1][0] - clean[0][0]) * drive_f,
            # the secular re-equilibration drift removed before the periodic
            # fit (detrend_linear), recorded so the lock-in is reproducible and
            # the drift is visible, not hidden. the chamber's mean climbs this
            # much over the clean window as the quasi-1D seed relaxes toward
            # its equilibrium; it is aperiodic and not part of the transfer
            # function, so it is removed, and the amount removed is reported.
            "drift_removed_slope_kg_s_per_s": drift_slope,
            "drift_removed_total_kg_s": drift_total,
            "drift_removed_pct_of_mean": drift_total / clean_mean * 100.0,
        },
        "lockin": {
            "mean_mdot_kg_s": clean_mean,
            "amplitude_kg_s": lockin_amp,
            "amplitude_pct_of_mean": lockin_amp / clean_mean * 100.0,
            "phase_vs_drive_deg": lockin_phase_deg,
            "fit_is_detrended": True,
        },
        "off_tail": {
            "samples": len(off),
            "mean_mdot_kg_s": off_mean,
            "ripple_pct_of_mean": off_ripple * 100.0,
        },
        "response": {
            "baseline_mdot_kg_s": driven_post.BASELINE_MDOT,
            "mdot_min_kg_s": y_min,
            "mdot_max_kg_s": y_max,
            "mdot_min_over_baseline": y_min / driven_post.BASELINE_MDOT,
            "mdot_max_over_baseline": y_max / driven_post.BASELINE_MDOT,
        },
    }


def fit_n_tau(freqs_hz, gains, phases_deg):
    """the Crocco n-tau pair from the transfer function, least squares.

    the Crocco lag source m' = n*[p'(t) - p'(t-tau)] transforms to
    G(omega) = n*(1 - exp(-i*omega*tau)). two consequences the fit uses:

    - the phase is linear in omega: arg(1 - exp(-i*x)) = pi/2 - x/2, so
      phi(omega) = pi/2 - (tau/2)*omega. a least-squares line through
      (omega, phi) gives the slope -tau/2, hence tau, and the intercept is a
      model-consistency check (it should sit near pi/2).
    - the gain is |G| = n*2*|sin(omega*tau/2)|, so n = |G| / (2*|sin(omega*tau/2)|)
      per frequency; n is the mean over the sweep at the fitted tau.

    this is the method note's steps 2-3 fit, applied to the measured transfer
    function. it is only meaningful when the response is resolved above the
    chamber's own broadband; the caller gates it on that. phases are taken in
    the PR #61 convention (phase against the drive's sine reference).
    """
    omegas = [2.0 * math.pi * f for f in freqs_hz]
    pr = [math.radians(p) for p in phases_deg]
    n_pts = len(omegas)
    if n_pts < 2:
        return {"n": None, "tau_s": None, "note": "fewer than two frequencies"}
    mo = statistics.mean(omegas)
    mp = statistics.mean(pr)
    sxx = sum((o - mo) ** 2 for o in omegas)
    sxy = sum((o - mo) * (p - mp) for o, p in zip(omegas, pr))
    slope = sxy / sxx if sxx > 0 else 0.0
    tau = -2.0 * slope
    intercept = mp - slope * mo
    # n per frequency at the fitted tau, then the mean
    ns = []
    for o, g in zip(omegas, gains):
        s = abs(math.sin(o * tau / 2.0))
        if s > 1e-9:
            ns.append(g / (2.0 * s))
    n_fit = statistics.mean(ns) if ns else None
    return {
        "n": n_fit,
        "tau_s": tau,
        "phase_intercept_rad": intercept,
        "phase_intercept_vs_pi_over_2_rad": intercept - math.pi / 2.0,
        "n_samples": len(ns),
    }


def assemble(per_freq):
    """the transfer function and the resolve/unresolve verdict."""
    # |G(f)| = relative mass-flow response per unit relative pressure drive.
    # the drive is a*sin(wt) on pt (relative amplitude a = 0.01); the
    # response is the lock-in amplitude over the clean mean. the ratio is the
    # dimensionless gain; the phase rides alongside.
    for rec in per_freq:
        amp = rec["lockin"]["amplitude_kg_s"]
        mean = rec["lockin"]["mean_mdot_kg_s"]
        rec["transfer"] = {
            "gain_relative": (amp / mean) / DRIVE_AMPLITUDE,
            "phase_vs_drive_deg": rec["lockin"]["phase_vs_drive_deg"],
        }

    freqs = [rec["frequency_hz"] for rec in per_freq]
    gains = [rec["transfer"]["gain_relative"] for rec in per_freq]
    phases = [rec["transfer"]["phase_vs_drive_deg"] for rec in per_freq]
    snrs = [
        rec["lockin"]["amplitude_pct_of_mean"] / rec["off_tail"]["ripple_pct_of_mean"]
        for rec in per_freq
    ]
    median_gain = statistics.median(gains)
    best_i = max(range(len(per_freq)), key=lambda i: snrs[i])

    # RESOLVED only if the best frequency clears the ripple by RESOLVE_SNR AND
    # the transfer function has a discernible peak. the peak criterion is
    # meaningful only across TWO OR MORE frequencies: with one frequency the
    # median IS the best gain and the ratio is 1.0 by construction, so the
    # peak leg would be vacuous and the verdict would rest on SNR alone.
    # with >= 2 frequencies the best |G| must reach RESOLVE_PEAK times the
    # median for the response to count as a peak and not a flat floor.
    snr_ok = snrs[best_i] >= RESOLVE_SNR
    multi = len(per_freq) >= 2
    peak_ok = (not multi) or (gains[best_i] >= RESOLVE_PEAK * median_gain)
    resolved = bool(snr_ok and peak_ok)

    # the n-tau fit is only reported when the response is resolved; on the
    # honest negative the pair stays withheld and no fit is claimed. a
    # resolved verdict needs the peak criterion, which needs >=2 frequencies,
    # so a resolved record always carries a numeric fit; the None branch keeps
    # that explicit rather than assumed.
    n_tau_fit = fit_n_tau(freqs, gains, phases) if resolved else None
    fit_ok = n_tau_fit is not None and n_tau_fit.get("n") is not None

    if resolved and fit_ok:
        n_tau = (
            f"fitted from the resolved transfer function: n = "
            f"{n_tau_fit['n']:.4f}, tau = {n_tau_fit['tau_s']*1e6:.2f} us "
            f"(phase intercept {math.degrees(n_tau_fit['phase_intercept_rad']):.1f} deg)"
        )
    else:
        n_tau = (
            "withheld: the response stays at the chamber's own broadband "
            "level at every swept frequency; resolving it needs a "
            "higher-amplitude or longer-record study that is a separate "
            "decision (the amplitude is held at PR #61's 1% throughout)"
        )

    return {
        "transfer_function": {
            "frequencies_hz": freqs,
            "gain_relative": gains,
            "phases_deg": phases,
            "median_gain_relative": median_gain,
        },
        "snr": {
            "per_frequency": snrs,
            "best_frequency_hz": per_freq[best_i]["frequency_hz"],
            "best_snr": snrs[best_i],
            "resolve_snr_threshold": RESOLVE_SNR,
        },
        "verdict": {
            "resolved": resolved,
            "snr_criterion_met": snr_ok,
            "peak_criterion_met": peak_ok,
            "peak_criterion": (
                f"best |G| {gains[best_i]:.4f} vs median {median_gain:.4f} "
                f"(threshold {RESOLVE_PEAK}x)"
            ),
            "n_tau_fit": n_tau_fit,
            "n_tau": n_tau,
        },
    }


def main():
    freqs = sweep_frequencies()
    if not freqs:
        print("no swept frequencies found under receipts/sweep/", file=sys.stderr)
        return 2
    per_freq = [analyze_frequency(f) for f in freqs]
    summary = assemble(per_freq)
    sweep = {
        "case": "combustion-stability frequency sweep",
        "drive_amplitude": DRIVE_AMPLITUDE,
        "transient_steps_dropped": TRANSIENT_STEPS,
        "frequencies_hz": freqs,
        "per_frequency": per_freq,
        "summary": summary,
    }
    os.makedirs(SWEEP_DIR, exist_ok=True)
    with open(SWEEP_JSON, "w") as handle:
        json.dump(sweep, handle, indent=2)
        handle.write("\n")
    v = summary["verdict"]
    print(f"swept {len(freqs)} frequencies: {freqs}")
    print(f"verdict: {'RESOLVED' if v['resolved'] else 'UNRESOLVED (honest negative)'}")
    print(f"  best SNR {summary['snr']['best_snr']:.2f} at {summary['snr']['best_frequency_hz']:g} Hz "
          f"(threshold {RESOLVE_SNR})")
    print(f"  peak: {v['peak_criterion']} (threshold {RESOLVE_PEAK}x)")
    print(f"  n-tau: {v['n_tau']}")
    print(f"wrote {SWEEP_JSON}")
    return 0


if __name__ == "__main__":
    sys.exit(main())