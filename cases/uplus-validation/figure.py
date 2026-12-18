#!/usr/bin/env python3
"""regenerate the cross-check figure from the frozen receipts.

python3 cases/uplus-validation/figure.py

reads data/*.csv directly (no derived-table dependency), draws cf against
re_x on log-log axes for both arms plus the two turbulent analytic
reference lines, and writes docs/img/uplus-validation-cf.png on the
house figure template (same location every other research figure
commits to). not part of any gate: the png is the committed artifact,
this script exists so the png stays reproducible. matplotlib lives
outside the ci environment, which is why this is a manual script and
not a gate step.
"""

import csv
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, os.path.join(REPO, "cases"))

from figtemplate import figure, save, ORANGE, GREEN, GRAY  # noqa: E402

MU = 4.8e-7
RHO = 1.0
UINF = 0.2
X_LE = -0.2
NU = MU / RHO


def cf_ittc57(re_x):
    return 0.075 / (math.log10(re_x) - 2.0) ** 2


def cf_schlichting(re_x):
    return 0.455 / (math.log10(re_x) ** 2.58)


def main():
    pts = {"off": [], "on": []}
    with open(os.path.join(HERE, "data", "sim_stations_t6.csv"), newline="") as f:
        for r in csv.DictReader(f):
            re_x = UINF * (float(r["x"]) - X_LE) / NU
            pts[r["arm"]].append((re_x, float(r["cf"])))
    for arm in pts:
        pts[arm].sort()

    fig, ax = figure(nrows=1)
    xs = [1.4e5 + i * (7.5e5 - 1.4e5) / 200 for i in range(201)]
    ax.plot(xs, [cf_ittc57(v) for v in xs], color=GRAY, linestyle="--", linewidth=1.4,
            label="ITTC-57 0.075/(log10Re-2)^2 (extrapolated)")
    ax.plot(xs, [cf_schlichting(v) for v in xs], color=GRAY, linestyle=":", linewidth=1.4,
            label="Schoenhauer 0.455/(log10Re)^2.58 (extrapolated)")
    ax.plot([p[0] for p in pts["off"]], [p[1] for p in pts["off"]], marker="o",
            color=ORANGE, linestyle="-", linewidth=1.6, label="filter off (unfiltered)")
    ax.plot([p[0] for p in pts["on"]], [p[1] for p in pts["on"]], marker="s",
            color=GREEN, linestyle="-", linewidth=1.6, label="even_odd filter on")
    # the disqualified unfiltered station: flagged, not hidden
    bad = pts["off"][2]
    ax.plot([bad[0]], [bad[1]], marker="x", color=ORANGE, markersize=10,
            label="unfiltered x=1.084: profile invalid")

    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel(r"$Re_x$ (virtual leading edge $x=-0.2$)")
    ax.set_ylabel(r"$C_f$ (local)")
    ax.set_title("Flat-plate skin friction at t=6.0: filter arms vs analytic lines")
    # keep the legend clear of both data and the reference lines:
    # two compact columns under the axes rather than inside them
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.12), ncol=2, fontsize=9)
    # every research figure commits under docs/img; reference it from
    # docs/research/*.md as ../img/uplus-validation-cf.png.
    img_dir = os.path.join(REPO, "docs", "img")
    os.makedirs(img_dir, exist_ok=True)
    out = save(fig, "uplus-validation-cf", out_dir=img_dir)
    print(out)
    return 0


if __name__ == "__main__":
    sys.exit(main())