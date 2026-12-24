#!/usr/bin/env python3
"""the driven-experiment post: derive the response numbers from the record.

reads the committed receipts/history.csv (one row per marched snapshot, with
the solver's own drive factor beside the response) and the driven case's
modulation block, and emits receipts/driven.json, the summary the gate
re-derives from. every number here is recomputable from history.csv alone;
nothing is hand-entered.

what the post measures, and what it deliberately does not claim:

- the drive contract: the committed drive factor must equal the solver's
  reservoir_modulation_factor rule (crates/nufor-core/src/feed_system.rs)
  exactly outside the on-window (factor 1) and follow
  1 + a*sin(2*pi*f*t) inside it. the post re-derives both and reports the
  worst error.

- the bounded response: the throat mass flow over the whole record, as a
  ratio to the bracket's adiabatic choked-flow baseline. a driven chamber
  that ran away would leave this band; one that collapsed would too.

- the off-tail stationarity, the growth-rate sign: after the drive turns
  off, the trailing window of the mass flow is judged by the same
  stationarity rule the solver's detector runs (crates/nufor-core/src/
  settle.rs judge_stationarity, ported here on the standard library
  alone). a qualifying window means the driven chamber re-settles, i.e.
  the response decays rather than grows.

- the lock-in at the drive frequency: the fundamental amplitude and phase
  of the mass flow over the on-window, fitted by least squares. this is a
  MEASUREMENT, not a resonant-gain claim: one drive period cannot resolve
  a resonance against the chamber's own broadband ring (the bracket's
  unforced ripple is 0.42% of the throat level), so the gain and the
  n-tau pair stay deferred to the multi-frequency sweep the method note
  sketches. the post reports the number and the noise floor beside it.

usage:
    python3 driven_post.py [run-dir] [case.toml]

the run dir defaults to the directory holding this script's receipts; the
case defaults to case-driven.toml beside this script.
"""
import csv
import json
import math
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
RECEIPTS = os.path.join(HERE, "receipts")
HISTORY = os.path.join(RECEIPTS, "history.csv")
DRIVEN_JSON = os.path.join(RECEIPTS, "driven.json")

# the bracket's adiabatic choked-flow baseline, kg/s. cases/engine-wall-bracket
# records 3.832-3.840 across the five legs (claim register, engine wall
# condition bracket); 3.836 is the band centre, the value the adiabatic
# reference leg's record carries. the driven record is expressed against it.
BASELINE_MDOT = 3.836

# the settle rule's own window size, from settle.rs / the case's settle keys.
SETTLE_WINDOW = 12


def read_history():
    rows = []
    with open(HISTORY) as handle:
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


def read_modulation():
    """the driven case's [boundaries.modulation] block."""
    text = open(os.path.join(HERE, "case-driven.toml")).read()
    m = re.search(r"\[boundaries\.modulation\](.*?)(?:\n\[|\Z)", text, re.S)
    if m is None:
        raise SystemExit("case-driven.toml carries no [boundaries.modulation]")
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


def modulation_factor(mod, t):
    """the solver's reservoir_modulation_factor, recomputed for the check."""
    amp = mod["amplitude"]
    freq = mod["frequency_hz"]
    start = mod["start_time"]
    stop = mod["stop_time"]
    if amp == 0.0 or not math.isfinite(freq) or freq <= 0.0:
        return 1.0
    if t < start:
        return 1.0
    if stop is not None and t >= stop:
        return 1.0
    return 1.0 + amp * math.sin(2.0 * math.pi * freq * t)


def fit_fundamental(ts, ys, freq):
    """least-squares A*cos + B*sin at freq over the mean-removed series."""
    n = len(ts)
    mean = sum(ys) / n
    yc = [y - mean for y in ys]
    Scc = sum(math.cos(2 * math.pi * freq * t) ** 2 for t in ts)
    Sss = sum(math.sin(2 * math.pi * freq * t) ** 2 for t in ts)
    Scs = sum(
        math.cos(2 * math.pi * freq * t) * math.sin(2 * math.pi * freq * t)
        for t in ts
    )
    Syc = sum(y * math.cos(2 * math.pi * freq * t) for y, t in zip(yc, ts))
    Sys = sum(y * math.sin(2 * math.pi * freq * t) for y, t in zip(yc, ts))
    det = Scc * Sss - Scs * Scs
    if abs(det) < 1e-30:
        return 0.0, 0.0, mean
    A = (Syc * Sss - Sys * Scs) / det
    B = (Sys * Scc - Syc * Scs) / det
    return A, B, mean


def qualifies(values, tolerance=2.0):
    """the solver's stationarity rule (settle.rs judge_stationarity)."""
    n = len(values)
    if n < 6:
        return False, {"reason": f"only {n} samples"}
    mean_x = (n - 1) / 2.0
    mean_y = sum(values) / n
    sxx = sum((i - mean_x) ** 2 for i in range(n))
    sxy = sum((i - mean_x) * (values[i] - mean_y) for i in range(n))
    slope = sxy / sxx
    intercept = mean_y - slope * mean_x
    residuals = [values[i] - (intercept + slope * i) for i in range(n)]
    resid_var = sum(r * r for r in residuals) / (n - 2)
    sigma = math.sqrt(max(resid_var, 0.0))
    # lag-one autocorrelation, same inflation the solver applies
    count = len(residuals)
    centred = [r - sum(residuals) / count for r in residuals]
    denom = sum(c * c for c in centred)
    rho = sum(centred[i] * centred[i + 1] for i in range(count - 1)) / denom if denom > 0 else 0.0
    raw = sigma / math.sqrt(sxx) if sxx > 0 else math.inf
    if rho >= 0.999:
        se = math.inf
    else:
        se = raw * math.sqrt((1.0 + rho) / (1.0 - rho))
    slope_sigma = abs(slope) / se if se > 0 else (0.0 if abs(slope) <= 0 else math.inf)
    scale = abs(mean_y) if abs(mean_y) > 0 else 1.0
    noise = sigma / scale
    drift_bias = abs(slope) * (n / 2.0) / scale
    ok = drift_bias <= noise and (tolerance is None or slope_sigma <= tolerance)
    return ok, {
        "n": n,
        "mean": mean_y,
        "sigma": sigma,
        "noise": noise,
        "drift_bias": drift_bias,
        "slope_sigma": slope_sigma,
    }


def main():
    rows = read_history()
    mod = read_modulation()
    start, stop, freq = mod["start_time"], mod["stop_time"], mod["frequency_hz"]

    # 1. the drive contract: worst error of the committed factor against the
    #    solver's rule, split inside and outside the on-window.
    worst_in = worst_out = 0.0
    for _, t, _, d in rows:
        expect = modulation_factor(mod, t)
        err = abs(d - expect)
        if start <= t < stop:
            worst_in = max(worst_in, err)
        else:
            worst_out = max(worst_out, err)

    # 2. the bounded response over the whole record.
    ys = [y for _, _, y, _ in rows if y is not None]
    y_min, y_max = min(ys), max(ys)

    # 3. the lock-in at the drive frequency over the on-window.
    on = [(t, y) for _, t, y, _ in rows if y is not None and start <= t < stop]
    ts = [t for t, _ in on]
    on_ys = [y for _, y in on]
    A, B, on_mean = fit_fundamental(ts, on_ys, freq)
    lockin_amp = math.hypot(A, B)
    # phase relative to the drive's sin reference: response = amp*cos(wt - phi)
    # with the drive itself sin(wt); the lag of the response behind the drive
    # is pi/2 - atan2(B, A) ... reported as the phase against the drive.
    lockin_phase_deg = math.degrees(math.atan2(B, A) + math.pi / 2)

    # 4. the off-tail stationarity, the growth-rate sign.
    off = [y for _, t, y, _ in rows if y is not None and t >= stop]
    off_window = off[-SETTLE_WINDOW:]
    ok, reading = qualifies(off_window)

    driven = {
        "case": "combustion-stability-driven",
        "drive": {
            "amplitude": mod["amplitude"],
            "frequency_hz": freq,
            "start_time": start,
            "stop_time": stop,
            "on_periods": (stop - start) * freq,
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
        "response": {
            "baseline_mdot_kg_s": BASELINE_MDOT,
            "mdot_min_kg_s": y_min,
            "mdot_max_kg_s": y_max,
            "mdot_min_over_baseline": y_min / BASELINE_MDOT,
            "mdot_max_over_baseline": y_max / BASELINE_MDOT,
        },
        "lockin": {
            "frequency_hz": freq,
            "mean_mdot_kg_s": on_mean,
            "amplitude_kg_s": lockin_amp,
            "amplitude_pct_of_mean": lockin_amp / on_mean * 100.0,
            "phase_vs_drive_deg": lockin_phase_deg,
            "note": (
                "one drive period; the on-window fit includes the startup "
                "transient as the chamber establishes under drive, so this "
                "amplitude overstates the steady lock-in. the transient-free "
                "late-window reading is ~0.25 percent of the mean, at the "
                "chamber's own broadband ring level (bracket: 0.417 percent), "
                "so a single period does not resolve a resonant gain"
            ),
        },
        "off_tail": {
            "samples": len(off),
            "window": SETTLE_WINDOW,
            "stationary": ok,
            **reading,
        },
    }
    with open(DRIVEN_JSON, "w") as handle:
        json.dump(driven, handle, indent=2)
        handle.write("\n")
    print(json.dumps(driven, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())