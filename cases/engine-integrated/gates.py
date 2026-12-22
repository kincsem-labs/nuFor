#!/usr/bin/env python3
"""the engine-integrated gate.

the integrated engine case (injector, chamber, converging, throat, Rao
bell) ships its settled record as committed text artifacts, and this
gate re-derives every claim from those artifacts with the same rule the
solver's detector runs (crates/nufor-core/src/settle.rs
judge_stationarity, ported here on the standard library alone):

- the detector fired, and the record shows the step it fired on.
- the trailing window of the committed sonic-mass-flow series qualifies:
  the drift must not bias the window's mean by more than the noise
  around it, and the trend must sit within the case's sigma tolerance.
- the re-derived fire step equals the recorded one.
- the contracts hold on the settled profile: chamber subsonic, exit
  supersonic, throat area within the cut-cell tolerance of analytic,
  the pressure ordering reservoir > peak >= chamber > back.
- the mass flow through the settled field is steady across the chamber
  and the exit stations.

the numbers live in receipts/ (history.csv, profile.csv, settled.json)
and receipts/STDOUT.txt carries the march's own verdict line, so no
figure on any page can drift away from the march without the gate
noticing.

usage:
    python3 gates.py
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
PROFILE = os.path.join(RECEIPTS, "profile.csv")
SETTLED = os.path.join(RECEIPTS, "settled.json")
STDOUT = os.path.join(RECEIPTS, "STDOUT.txt")
CASE = os.path.join(HERE, "case.toml")

# the ported rule's own constants, from settle.rs
MIN_WINDOW = 6

# contract tolerances, each with its measured source in PROVENANCE.md
THROAT_AREA_TOL = 0.03       # cut-cell annuli vs analytic pi*Rt^2 (measured 1.8%)
CHAMBER_MACH_MAX = 0.1       # chamber must run subsonic (measured 0.026)
EXIT_MACH_MIN = 1.0          # exit must run supersonic (measured 2.34)
STATION_MDOT_TOL = 0.05      # chamber-to-exit mdot spread (measured 2.3%)


def read_series():
    """the committed per-step sonic mass flow, steps ascending."""
    out = []
    with open(HISTORY) as handle:
        for row in csv.DictReader(handle):
            value = row["sonic_mdot_kg_s"]
            if not value:
                continue
            out.append((int(row["step"]), float(value)))
    return out


def read_state():
    with open(SETTLED) as handle:
        return json.load(handle)


def read_case_keys():
    """the settle keys and the throat radius the case file carries.

    the throat radius is the polygon's smallest radius: the contour's
    narrowest vertex is the throat, the same anchor cases/engine-
    clustered-pilot's meridian table records (Rt = 0.020605 m).
    """
    text = open(CASE).read()

    def num(pattern):
        m = re.search(pattern, text)
        return float(m.group(1)) if m else None

    throat_r = None
    i = text.index("verts = [")
    depth = 1
    for j in range(i + 9, len(text)):
        if text[j] == "[":
            depth += 1
        elif text[j] == "]":
            depth -= 1
            if depth == 0:
                break
    import ast

    verts = ast.literal_eval(text[i + 8 : j + 1])
    throat_r = min(pt[1] for pt in verts)

    return {
        "warmup": int(num(r"settle_warmup_steps\s*=\s*(\d+)")),
        "window": int(num(r"settle_window\s*=\s*(\d+)")),
        "tolerance": num(r"settle_slope_tolerance\s*=\s*([\d.]+)"),
        "throat_r": throat_r,
    }


def fire_step_from_stdout():
    """the step the march's own verdict line reports."""
    for line in open(STDOUT):
        if "march stopped at step" in line:
            return int(line.split("march stopped at step")[1].split()[0])
    return None


# ---- the ported stationarity rule (settle.rs judge_stationarity) ----


def ols_fit(values):
    n = len(values)
    mean_x = (n - 1) / 2.0
    mean_y = sum(values) / n
    sxx = sum((i - mean_x) ** 2 for i in range(n))
    sxy = sum((i - mean_x) * (values[i] - mean_y) for i in range(n))
    slope = sxy / sxx
    intercept = mean_y - slope * mean_x
    residuals = [values[i] - (intercept + slope * i) for i in range(n)]
    return slope, residuals


def lag_one_autocorrelation(residuals):
    count = len(residuals)
    if count < 3:
        return 0.0
    mean = sum(residuals) / count
    centred = [r - mean for r in residuals]
    denom = sum(c * c for c in centred)
    if denom <= 0.0:
        return 0.0
    return sum(centred[i] * centred[i + 1] for i in range(count - 1)) / denom


def slope_standard_error(residuals, sigma, sxx):
    if sxx <= 0.0:
        return math.inf
    raw = sigma / math.sqrt(sxx)
    rho = lag_one_autocorrelation(residuals)
    if rho >= 0.999:
        return math.inf
    return raw * math.sqrt((1.0 + rho) / (1.0 - rho))


def qualifies(values, tolerance):
    """the case's window, judged exactly as the solver judges it."""
    n = len(values)
    if n < MIN_WINDOW:
        return False, {"reason": f"only {n} samples, below the {MIN_WINDOW} needed"}
    slope, residuals = ols_fit(values)
    mean = sum(values) / n
    resid_var = sum(r * r for r in residuals) / (n - 2)
    sigma = math.sqrt(max(resid_var, 0.0))
    sxx = sum((i - (n - 1) / 2.0) ** 2 for i in range(n))
    se = slope_standard_error(residuals, sigma, sxx)
    slope_abs = abs(slope)
    if se > 0.0:
        slope_sigma = slope_abs / se
    elif slope_abs <= 0.0:
        slope_sigma = 0.0
    else:
        slope_sigma = math.inf
    scale = abs(mean) if abs(mean) > 0.0 else 1.0
    noise = sigma / scale
    drift_bias = slope_abs * (n / 2.0) / scale
    reasons = []
    if drift_bias > noise:
        reasons.append(
            f"drift biases the mean by {drift_bias * 100:.3f}%, "
            f"more than the {noise * 100:.3f}% noise"
        )
    if tolerance is not None and slope_sigma > tolerance:
        reasons.append(
            f"trend stands {slope_sigma:.1f} standard errors from flat "
            f"(tolerance {tolerance})"
        )
    return (not reasons), {
        "n": n,
        "mean": mean,
        "sigma": sigma,
        "noise": noise,
        "drift_bias": drift_bias,
        "slope_sigma": slope_sigma,
        "reason": "; ".join(reasons),
    }


def first_qualified_step(series, keys):
    """replay the detector: the first step whose trailing window passes."""
    buf = []
    for step, value in series:
        if step <= keys["warmup"]:
            continue
        buf.append(value)
        if len(buf) > keys["window"]:
            buf.pop(0)
        if len(buf) == keys["window"]:
            ok, _ = qualifies(buf, keys["tolerance"])
            if ok:
                return step
    return None


def window_reading(series, keys):
    """the trailing window's own reading, for the report line."""
    post = [v for s, v in series if s > keys["warmup"]]
    window = post[-keys["window"]:]
    return qualifies(window, keys["tolerance"])


def main():
    failures = []

    def check(name, ok, detail):
        print(("PASS " if ok else "FAIL ") + f"{name}: {detail}")
        if not ok:
            failures.append(name)

    state = read_state()
    keys = read_case_keys()
    series = read_series()

    # 1. the detector fired, and the record shows it.
    recorded = fire_step_from_stdout()
    check(
        "the detector fired",
        recorded is not None,
        f"verdict line reports step {recorded}",
    )
    check(
        "the window qualified",
        state["settle_keys"]["enabled"] is True
        and state["settle_keys"]["decision"] is True,
        "the case ran the detector in decision mode",
    )

    # 2. the committed window qualifies under the ported rule.
    ok, reading = window_reading(series, keys)
    check(
        "the trailing window qualifies",
        ok,
        f"mean {reading.get('mean', float('nan')):.4f} kg/s, "
        f"noise {reading.get('noise', float('nan')) * 100:.4f}%, "
        f"drift bias {reading.get('drift_bias', float('nan')) * 100:.4f}%, "
        f"slope {reading.get('slope_sigma', float('nan')):.2f} sigma "
        f"(tolerance {keys['tolerance']})",
    )

    # 3. the re-derivation lands on the recorded step.
    rederived = first_qualified_step(series, keys)
    check(
        "the re-derived fire step equals the recorded one",
        rederived == recorded,
        f"re-derived {rederived}, recorded {recorded}",
    )

    # 4. the contracts on the settled profile.
    with open(PROFILE) as handle:
        rows = [
            {
                "col": int(r["col"]),
                "x": float(r["x_m"]),
                "area": float(r["area_m2"]),
                "flux_mach": float(r["flux_mach"]),
                "mdot": float(r["mdot_kg_s"]),
            }
            for r in csv.DictReader(handle)
        ]
    first = rows[0]
    last = rows[-1]
    throat = min(rows, key=lambda r: r["area"])
    throat_analytic = math.pi * keys["throat_r"] ** 2
    area_dev = abs(throat["area"] / throat_analytic - 1.0)
    check(
        "the throat area holds near analytic",
        area_dev <= THROAT_AREA_TOL,
        f"min column {throat['area']:.4e} vs analytic {throat_analytic:.4e} "
        f"(deviation {area_dev * 100:.2f}%)",
    )
    check(
        "the chamber runs subsonic",
        state["chamber_flux_mach"] < CHAMBER_MACH_MAX,
        f"flux mach {state['chamber_flux_mach']:.4f}",
    )
    check(
        "the exit runs supersonic",
        state["exit_flux_mach"] > EXIT_MACH_MIN,
        f"flux mach {state['exit_flux_mach']:.4f}",
    )
    spread = abs(last["mdot"] - first["mdot"]) / first["mdot"]
    check(
        "the settled mass flow is steady chamber to exit",
        spread <= STATION_MDOT_TOL,
        f"chamber {first['mdot']:.4f} vs exit {last['mdot']:.4f} kg/s "
        f"(spread {spread * 100:.2f}%)",
    )

    # 5. the pressure ordering the case declares.
    ordering = (
        state["reservoir_p_pa"] > state["p_max_pa"]
        and state["p_max_pa"] >= state["chamber_p_pa"]
        and state["chamber_p_pa"] > state["back_p_pa"]
    )
    check(
        "the pressures order reservoir > peak >= chamber > back",
        ordering,
        f"{state['reservoir_p_pa'] / 1e6:.1f} > "
        f"{state['p_max_pa'] / 1e6:.3f} >= "
        f"{state['chamber_p_pa'] / 1e6:.1f} > "
        f"{state['back_p_pa'] / 1e6:.3f} MPa",
    )

    if failures:
        print("FAILED: " + "; ".join(failures))
        return 1
    print("passed")
    return 0


if __name__ == "__main__":
    sys.exit(main())
