#!/usr/bin/env python3
"""figures for the engine-integrated docs page.

two panels, one quantity each, written next to the page they illustrate:

    engine-integrated-settle.png   sonic-station mass flow vs step,
                                   warm-up excluded, qualified window shaded
    engine-integrated-profile.png  settled flux mach vs axial station,
                                   sonic crossing marked

reads only the committed receipts, so the figures cannot drift from the
record the gate re-derives. usage:

    python3 figures.py
"""
import csv
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
RECEIPTS = os.path.join(HERE, "receipts")
sys.path.insert(0, os.path.dirname(HERE))
from figtemplate import figure, save  # noqa: E402

OUT = os.path.normpath(os.path.join(HERE, "..", "..", "docs", "numerics", "2d"))


def history():
    path = os.path.join(RECEIPTS, "history.csv")
    with open(path) as handle:
        return [
            (int(row["step"]), float(row["sonic_mdot_kg_s"]))
            for row in csv.DictReader(handle)
            if row["sonic_mdot_kg_s"]
        ]


def settled():
    import json

    with open(os.path.join(RECEIPTS, "settled.json")) as handle:
        return json.load(handle)


def settle_keys():
    state = settled()
    return state["settle_keys"]


def fire_step():
    # the verdict line the march printed; the gate re-derives the same step
    path = os.path.join(RECEIPTS, "STDOUT.txt")
    for line in open(path):
        if "march stopped at step" in line:
            return int(line.split("march stopped at step")[1].split()[0])
    return None


def first_qualified_step():
    # replay the solver's window rule over the committed series: the first
    # step whose trailing window passes is the step the detector fired on.
    keys = settle_keys()
    warmup = keys["warmup_steps"]
    window = keys["window"]
    tol = keys["slope_tolerance"]
    rows = history()
    buf = []
    for step, value in rows:
        if step <= warmup:
            continue
        buf.append(value)
        if len(buf) > window:
            buf.pop(0)
        if len(buf) == window and _qualifies(buf, tol):
            return step
    return None


def _qualifies(values, tol):
    import math

    n = len(values)
    if n < 6:
        return False
    mx = (n - 1) / 2.0
    my = sum(values) / n
    sxx = sum((i - mx) ** 2 for i in range(n))
    sxy = sum((i - mx) * (values[i] - my) for i in range(n))
    slope = sxy / sxx
    intercept = my - slope * mx
    resid = [values[i] - (intercept + slope * i) for i in range(n)]
    var = sum(r * r for r in resid) / (n - 2)
    sigma = math.sqrt(max(var, 0.0))
    # lag-one autocorrelation widens the slope's standard error
    if n >= 3:
        m = sum(resid) / n
        cent = [r - m for r in resid]
        den = sum(c * c for c in cent)
        rho = sum(cent[i] * cent[i + 1] for i in range(n - 1)) / den if den > 0 else 0.0
    else:
        rho = 0.0
    if rho >= 0.999:
        se = math.inf
    else:
        se = (sigma / math.sqrt(sxx)) * math.sqrt((1.0 + rho) / (1.0 - rho))
    slope_sigma = abs(slope) / se if se > 0 else (0.0 if slope == 0 else math.inf)
    scale = abs(my) if my else 1.0
    drift_bias = abs(slope) * (n / 2.0) / scale
    noise = sigma / scale
    return drift_bias <= noise and slope_sigma <= tol


def profile():
    path = os.path.join(RECEIPTS, "profile.csv")
    with open(path) as handle:
        return [
            (float(row["x_m"]), float(row["flux_mach"]))
            for row in csv.DictReader(handle)
        ]


def main():
    state = settled()
    fire = fire_step()
    rederived = first_qualified_step()

    # panel 1: the settle series
    rows = history()
    steps = [s for s, _ in rows]
    mdot = [v for _, v in rows]
    keys = settle_keys()
    fig, ax = figure(nrows=1)
    ax.plot(steps, mdot, color="#D35400", lw=1.6, label="sonic mdot")
    ax.axvline(keys["warmup_steps"], color="#A9A9A9", ls="--", lw=1,
               label=f"warm-up {keys['warmup_steps']}")
    if fire:
        ax.axvspan(keys["warmup_steps"], fire, color="#16A085", alpha=0.12,
                   label=f"qualified window -> step {fire}")
    if rederived and fire and rederived != fire:
        ax.axvline(rederived, color="#C0392B", ls=":", lw=1.4,
                   label=f"re-derived {rederived}")
    ax.set_xlabel("step")
    ax.set_ylabel("sonic-station mass flow [kg/s]")
    ax.set_title("Sonic mass flow, engine-integrated, settle window")
    ax.legend(loc="lower right", fontsize=9)
    save(fig, "engine-integrated-settle", out_dir=OUT)

    # panel 2: the settled axial profile
    prof = profile()
    xs = [x for x, _ in prof]
    ms = [m for _, m in prof]
    fig, ax = figure(nrows=1)
    ax.plot(xs, ms, color="#7D74B5", lw=1.6)
    ax.axhline(1.0, color="#A9A9A9", ls="--", lw=1, label="mach 1")
    sonic_x = state["sonic_x_m"]
    ax.plot([sonic_x], [1.0], "o", color="#C0392B", ms=6,
            label=f"sonic station x={sonic_x:.4f} m")
    ax.set_xlabel("axial station x [m]")
    ax.set_ylabel("flux mach [-]")
    ax.set_title("Flux mach, engine-integrated, settled field")
    ax.legend(loc="upper right", fontsize=9)
    save(fig, "engine-integrated-profile", out_dir=OUT)

    print(f"fire_step={fire} re-derived={rederived} match={fire == rederived}")
    return 0 if fire == rederived else 1


if __name__ == "__main__":
    sys.exit(main())
