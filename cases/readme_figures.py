#!/usr/bin/env python3
"""README figures, generated from committed receipts only.

Each figure reads one case's committed text receipts (history.csv,
profile.csv, summary.csv, sweep.json) so the README cannot drift from the
record the gates re-derive. White-canvas house template via figtemplate.

    python3 cases/readme_figures.py

writes docs/img/readme-*.png
"""
import csv
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from figtemplate import figure, save, ORANGE, PURPLE, GREEN, RED, GRAY  # noqa: E402

OUT = os.path.join(HERE, "..", "docs", "img")


def rows(rel):
    with open(os.path.join(HERE, rel)) as h:
        return list(csv.DictReader(h))


def js(rel):
    with open(os.path.join(HERE, rel)) as h:
        return json.load(h)


def engine_settle():
    """thrust build-up: sonic mass flow vs step, qualified window shaded."""
    hist = rows("engine-integrated-legs/receipts/history.csv")
    steps = [int(r["step"]) for r in hist]
    mdot = [float(r["sonic_mdot_kg_s"]) for r in hist]
    st = js("engine-integrated-legs/receipts/settled.json")
    keys = st["settle_keys"]
    fire = st["steps"]
    fig, ax = figure(nrows=1)
    ax.plot(steps, mdot, color=ORANGE, lw=1.6, label="sonic mdot")
    ax.axvspan(keys["warmup_steps"], fire, color=GREEN, alpha=0.12,
               label=f"qualified window -> step {fire}")
    ax.set_xlabel("step")
    ax.set_ylabel("sonic-station mass flow [kg/s]")
    ax.set_title("Sonic mass flow, engine-integrated-legs, settle window")
    ax.legend(loc="lower right", fontsize=9)
    save(fig, "readme-engine-settle", out_dir=OUT)


def engine_profile():
    """temperature profile: settled T and p against axial station."""
    prof = rows("engine-integrated-legs/receipts/profile.csv")
    x = [float(r["x_m"]) for r in prof]
    T = [float(r["T_k"]) for r in prof]
    st = js("engine-integrated-legs/receipts/settled.json")
    fig, ax = figure(nrows=1)
    ax.plot(x, T, color=RED, lw=1.6, label="T")
    ax.axvline(st["sonic_x_m"], color=GRAY, ls="--", lw=1,
               label=f"sonic station x={st['sonic_x_m']:.4f} m")
    ax.set_xlabel("axial station x [m]")
    ax.set_ylabel("temperature [K]")
    ax.set_title("Temperature, engine-integrated-legs, settled field")
    ax.legend(loc="upper right", fontsize=9)
    save(fig, "readme-engine-profile", out_dir=OUT)


def eps_trade():
    """eps trade curve: Cf and wall duty vs expansion ratio, FAILs marked."""
    summ = rows("design-loop-seed/sweep/legs-eps/summary.csv")
    eps, cf, duty, status = [], [], [], []
    for r in summ:
        eps.append(float(r["eps"]))
        cf.append(float(r["thrust_coefficient"]) if r["thrust_coefficient"] else None)
        duty.append(float(r["wall_duty_mw"]) if r["wall_duty_mw"] else None)
        status.append(r["status"])
    # FAIL points still re-derive; pull their posts from the variant receipts
    cf_full, duty_full = [], []
    for r in summ:
        v = r["variant"]
        t = js(f"design-loop-seed/sweep/legs-eps/{v}/receipts/thrust.json")
        cf_full.append(t["thrust_coefficient"])
        with open(os.path.join(HERE, f"design-loop-seed/sweep/legs-eps/{v}/wall-duty.csv")) as h:
            duty_full.append(float(next(csv.DictReader(h))["heat_mw"]))
    fig, ax = figure(nrows=1)
    ax.plot(eps, cf_full, color=ORANGE, lw=1.6, marker="o", ms=5, label="Cf")
    ax.set_xlabel("bell expansion ratio eps [-]")
    ax.set_ylabel("thrust coefficient Cf [-]")
    ax.set_title("Thrust coefficient, legs-eps sweep, Cf falls with eps")
    for e, c, s in zip(eps, cf_full, status):
        if s == "FAIL":
            ax.plot([e], [c], marker="x", color=RED, ms=9, mew=2)
    ax2 = ax.twinx()
    ax2.plot(eps, duty_full, color=PURPLE, lw=1.4, ls="--", marker="s", ms=4,
             label="wall duty")
    ax2.set_ylabel("wall duty [MW]")
    ax2.spines.top.set_visible(False)
    h1, l1 = ax.get_legend_handles_labels()
    h2, l2 = ax2.get_legend_handles_labels()
    ax.legend(h1 + h2, l1 + l2, loc="center right", fontsize=9)
    save(fig, "readme-eps-trade", out_dir=OUT)


def ramjet_profile():
    """temperature profile: the heated duct settles uniform at 2166 K."""
    prof = rows("ramjet-duct/receipts/profile.csv")
    x = [float(r["x_m"]) for r in prof]
    T = [float(r["T_k"]) for r in prof]
    fig, ax = figure(nrows=1)
    ax.plot(x, T, color=RED, lw=1.6)
    ax.set_xlabel("axial station x [m]")
    ax.set_ylabel("temperature [K]")
    ax.set_title("Temperature, ramjet-duct, settled 2166 K")
    save(fig, "readme-ramjet-profile", out_dir=OUT)


def stability_driven():
    """driven response: throat mass flow vs time, drive window shaded."""
    hist = rows("combustion-stability/receipts/history.csv")
    t = [float(r["t"]) for r in hist]
    mdot = [float(r["sonic_mdot_kg_s"]) for r in hist]
    d = js("combustion-stability/receipts/driven.json")
    fig, ax = figure(nrows=1)
    ax.plot([ti * 1e3 for ti in t], mdot, color=ORANGE, lw=1.2,
            label="throat mdot")
    ax.axvspan(d["drive"]["start_time"] * 1e3, d["drive"]["stop_time"] * 1e3,
               color=PURPLE, alpha=0.15,
               label=f"drive {int(d['drive']['frequency_hz'])} Hz, a={d['drive']['amplitude']}")
    ax.axhline(d["response"]["baseline_mdot_kg_s"], color=GRAY, ls="--", lw=1,
               label="choked baseline 3.836 kg/s")
    ax.set_xlabel("time [ms]")
    ax.set_ylabel("throat mass flow [kg/s]")
    ax.set_title("Throat mass flow, combustion-stability, driven response")
    ax.legend(loc="lower right", fontsize=9)
    save(fig, "readme-stability-driven", out_dir=OUT)


def d2_law():
    """d^2-law: square of diameter linear in time, slope minus K."""
    tr = rows("liquid-injection/d2-law-reference/receipts/d2-trace.csv")
    t = [float(r["t_s"]) * 1e3 for r in tr]
    d2 = [float(r["d_squared_m2"]) for r in tr]
    d0 = float(tr[0]["d0_m"])
    K = float(tr[0]["k_base_m2_s"])
    fig, ax = figure(nrows=1)
    ax.plot(t, d2, color=ORANGE, lw=1.6, marker="o", ms=3, label="d^2")
    tfit = [tt / 1e3 for tt in t]
    ax.plot(tfit, [d0 * d0 - K * tt for tt in tfit], color=GRAY, ls="--",
            lw=1.2, label="d0^2 - K t")
    ax.set_xlabel("time [ms]")
    ax.set_ylabel("d^2 [m^2]")
    ax.set_title("Diameter squared, d2-law-reference, linear in time")
    ax.legend(loc="upper right", fontsize=9)
    save(fig, "readme-d2-law", out_dir=OUT)


def main():
    engine_settle()
    engine_profile()
    eps_trade()
    ramjet_profile()
    stability_driven()
    d2_law()
    return 0


if __name__ == "__main__":
    sys.exit(main())