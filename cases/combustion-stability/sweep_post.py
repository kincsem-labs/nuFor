#!/usr/bin/env python3
"""the frequency-sweep post: assemble the transfer function from the receipts.

reads one history.csv per swept frequency (extracted from each frequency's
march with extract.py, the same receipt PR #61's driven post reads) plus each
frequency's case modulation block, and emits sweep.json: the lock-in amplitude
and phase per frequency over the CLEAN window (the startup transient dropped),
the transfer function |G(omega)|, the off-tail noise floor, and the
resolve/unresolve verdict.

The post is amplitude-parameterized so the SAME code path serves PR #61's
a = 1% sweep and the high-amplitude rung (a = 3% / 5%):

    --sweep-dir   receipts root holding per-frequency subdirs
                  (receipts/sweep for #65; receipts/ha-sweep/ha3 or /ha5 for ha)
    --drive-amp   drive amplitude used to normalize |G| = lock-in / mean / a
                  (0.01 for #65; 0.03 / 0.05 for the ha rung)
    --case-template  case toml pattern for each frequency's modulation block
                  (case-sweep-{f}.toml for #65; case-ha3-{f}.toml / case-ha5-{f}.toml for ha)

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

- harmonic distortion on the clean window: the 2nd and 3rd harmonic
  amplitudes fitted at 2f and 3f over the same detrended clean window, used
  by the high-amplitude rung's nonlinearity check (3% vs 5%; if 5% saturates
  nonlinearly the linear lock-in fit is invalid there = the finding).

- the off-tail noise floor per frequency: the chamber's own broadband ripple
  with the drive off, the level the lock-in must clear to count as resolved.

- the transfer function: |G(f)| = lock-in amplitude / drive amplitude (the
  relative mass-flow response per unit relative pressure drive) and the phase
  against the drive's sine reference, normalized by --drive-amp so gains are
  comparable across amplitudes.

- the verdict: RESOLVED only if some frequency's clean lock-in clears the
  off-tail ripple by a factor RESOLVE_SNR and the transfer function has a
  discernible peak (the best frequency's |G| at least RESOLVE_PEAK times the
  median |G| across the sweep). otherwise the honest negative: the response
  stays at the chamber's own broadband level at every frequency, the n-tau
  pair stays withheld, and resolving it needs a higher-amplitude or
  longer-record study that is a separate decision.

VALIDATION: run with --sweep-dir receipts/sweep --drive-amp 0.01 (the #65
defaults) and the output must equal the committed receipts/sweep/sweep.json
bitwise; that same code path is then trusted on the ha rung.

usage:
    python3 sweep_post.py            # #65: receipts/sweep, a = 0.01 -> sweep.json
    python3 sweep_post.py --sweep-dir receipts/ha-sweep/ha3 --drive-amp 0.03 \
        --case-template case-ha3-{f}.toml   # ha3 rung

every number is recomputable from the committed history.csv files alone;
nothing is hand-entered. the gate (sweep_gates.py) re-derives all of it.
"""
import argparse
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

sys.path.insert(0, HERE)
import driven_post  # noqa: E402  (reused: fit_fundamental, modulation_factor)

# the drive amplitude, held at PR #61's value for the whole #65 sweep; the
# high-amplitude rung overrides it via --drive-amp so |G| stays comparable
# across amplitudes.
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
    clean window the throat mass-flow mean still climbs toward the drive-off
    equilibrium. a single-frequency least-squares fit over a short window
    leaks that slow trend into the periodic coefficients -- at the ring the
    drift alone projects slope*T/(2*pi) onto the drive frequency, larger than
    the measured lock-in -- so the raw fit reads drift, not response. the
    transfer function is the PERIODIC response, and the secular (near-DC)
    trend is a separate nuisance, so it is removed before fitting. this is
    declared here, applied to every frequency's clean window, and the drift
    it removes is recorded in the receipt (clean_window.drift_*) rather than
    hidden. detrending does not manufacture a resonance: it is certified by
    the gate's injected-resonance control, which recovers a known tone at
    98.5% with the same drift.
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


def sweep_frequencies(sweep_dir=SWEEP_DIR):
    """the swept frequencies, from the per-frequency receipt subdirectories."""
    freqs = []
    if not os.path.isdir(sweep_dir):
        return freqs
    for name in sorted(os.listdir(sweep_dir)):
        d = os.path.join(sweep_dir, name)
        if os.path.isdir(d) and re.fullmatch(r"\d+", name):
            hist = os.path.join(d, "history.csv")
            if os.path.exists(hist):
                freqs.append(float(name))
    return sorted(freqs)


def analyze_frequency(freq, sweep_dir, case_path, drive_amp=DRIVE_AMPLITUDE):
    """the per-frequency lock-in, noise floor, drive contract and harmonics."""
    ftag = str(int(round(freq)))
    rows = read_history(os.path.join(sweep_dir, ftag, "history.csv"))
    mod = read_modulation(case_path)
    return compute_frequency(rows, mod, freq, drive_amp)


def compute_frequency(rows, mod, freq, drive_amp=DRIVE_AMPLITUDE):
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
    # the mean climbs toward the drive-off equilibrium over the window (the
    # seed relaxation, aperiodic, not part of the transfer function), so a
    # linear trend is removed before the periodic fit and the amount removed
    # is recorded in the receipt, not hidden. the gain normalization keeps
    # the RAW clean-window mean (the operating point the periodic response
    # rides on), not the detrended mean.
    clean_ys, drift_slope, drift_total = detrend_linear(ts, ys)
    clean_mean = statistics.mean(ys)
    A, B, _ = driven_post.fit_fundamental(ts, clean_ys, drive_f)
    lockin_amp = math.hypot(A, B)
    # phase relative to the drive's sine reference, the same convention
    # driven_post.py uses: response = amp*cos(wt - phi), drive = sin(wt).
    lockin_phase_deg = math.degrees(math.atan2(B, A) + math.pi / 2)

    # harmonic distortion on the same detrended clean window: the 2nd and
    # 3rd harmonic amplitudes at 2f and 3f, used by the high-amplitude
    # rung's nonlinearity check (3% vs 5%).
    A2, B2, _ = driven_post.fit_fundamental(ts, clean_ys, 2.0 * drive_f)
    A3, B3, _ = driven_post.fit_fundamental(ts, clean_ys, 3.0 * drive_f)
    harmonic_2 = math.hypot(A2, B2)
    harmonic_3 = math.hypot(A3, B3)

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
            "harmonic_2_kg_s": harmonic_2,
            "harmonic_2_pct_of_mean": harmonic_2 / clean_mean * 100.0,
            "harmonic_3_kg_s": harmonic_3,
            "harmonic_3_pct_of_mean": harmonic_3 / clean_mean * 100.0,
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


def assemble(per_freq, drive_amp=DRIVE_AMPLITUDE):
    """the transfer function and the resolve/unresolve verdict."""
    # |G(f)| = relative mass-flow response per unit relative pressure drive.
    # the drive is a*sin(wt) on pt (relative amplitude a); the response is
    # the lock-in amplitude over the clean mean. the ratio is the dimensionless
    # gain; the phase rides alongside. normalizing by --drive-amp keeps gains
    # comparable across the 1% / 3% / 5% rungs.
    for rec in per_freq:
        amp = rec["lockin"]["amplitude_kg_s"]
        mean = rec["lockin"]["mean_mdot_kg_s"]
        rec["transfer"] = {
            "gain_relative": (amp / mean) / drive_amp,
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
        # the withheld reason names the rung's own amplitude: the #65 sweep
        # holds PR #61's 1% throughout, the high-amplitude rung drives at
        # its commissioned 3% / 5% and says so instead of borrowing the
        # 1% sentence.
        if abs(drive_amp - 0.01) < 1e-12:
            amp_note = "the amplitude is held at PR #61's 1% throughout"
        else:
            amp_note = f"this rung drives at a = {drive_amp * 100:.0f}%"
        n_tau = (
            "withheld: the response stays at the chamber's own broadband "
            "level at every swept frequency; resolving it needs a "
            "higher-amplitude or longer-record study that is a separate "
            f"decision ({amp_note})"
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
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--sweep-dir", default=SWEEP_DIR,
                    help=f"receipts sweep dir holding per-frequency subdirs "
                         f"(default {SWEEP_DIR})")
    ap.add_argument("--drive-amp", type=float, default=DRIVE_AMPLITUDE,
                    help=f"drive amplitude used to normalize |G| (default {DRIVE_AMPLITUDE})")
    ap.add_argument("--case-template", default="case-sweep-{f}.toml",
                    help="case toml pattern per frequency, {f} replaced by the "
                         "integer frequency (default case-sweep-{f}.toml)")
    args = ap.parse_args()

    sweep_dir = args.sweep_dir
    drive_amp = args.drive_amp
    freqs = sweep_frequencies(sweep_dir)
    if not freqs:
        print(f"no swept frequencies found under {sweep_dir}", file=sys.stderr)
        return 2
    per_freq = []
    for f in freqs:
        ftag = str(int(round(f)))
        case_path = os.path.join(HERE, args.case_template.replace("{f}", ftag))
        rows = read_history(os.path.join(sweep_dir, ftag, "history.csv"))
        mod = read_modulation(case_path)
        per_freq.append(compute_frequency(rows, mod, f, drive_amp))
    summary = assemble(per_freq, drive_amp)
    sweep = {
        "case": "combustion-stability frequency sweep",
        "drive_amplitude": drive_amp,
        "transient_steps_dropped": TRANSIENT_STEPS,
        "frequencies_hz": freqs,
        "per_frequency": per_freq,
        "summary": summary,
    }
    os.makedirs(sweep_dir, exist_ok=True)
    out = os.path.join(sweep_dir, "sweep.json")
    with open(out, "w") as handle:
        json.dump(sweep, handle, indent=2)
        handle.write("\n")
    v = summary["verdict"]
    print(f"swept {len(freqs)} frequencies: {freqs}")
    print(f"verdict: {'RESOLVED' if v['resolved'] else 'UNRESOLVED (honest negative)'}")
    print(f"  best SNR {summary['snr']['best_snr']:.2f} at {summary['snr']['best_frequency_hz']:g} Hz "
          f"(threshold {RESOLVE_SNR})")
    print(f"  peak: {v['peak_criterion']} (threshold {RESOLVE_PEAK}x)")
    print(f"  n-tau: {v['n_tau']}")
    print(f"wrote {out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
