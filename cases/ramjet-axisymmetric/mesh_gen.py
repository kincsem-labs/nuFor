#!/usr/bin/env python3
"""the ramjet-axisymmetric wall contour: inlet diffusion (bell), constant-area
reacting core, converging-diverging nozzle — axisymmetric radius profile r(x).

the body polygon (verts.txt) closes this contour over the domain top: the
solid is ABOVE r(x), the fluid is the duct interior 0 <= y < r(x). case.toml
embeds the verts; this script regenerates them and writes contour.csv for the
post-processing gates. run from the case dir:

    python3 mesh_gen.py

diffuser section (0 -> 0.16 m): bell curve with zero wall slope at lip and
throat (smoothstep), matching the flowpath baseline's diffuser stations
(lip r 0.095, throat r 0.052 at x 0.16). chamber (0.16 -> 0.62 m): bell
swell back to r 0.078 then constant-area core. nozzle (0.62 -> 1.0 m):
contraction to throat r 0.060 at x 0.72 then expansion to r 0.100 at the exit.
stations follow the flowpath baseline's 1-D cycle (inlet convergence ~ the
isentropic M=2.76->M=1 area ratio; nozzle expansion ratio ~2.8:1 by area);
see PROVENANCE.md for the design rationale and the deviation log.
"""
import csv
import math
import os

HERE = os.path.dirname(os.path.abspath(__file__))
X1 = 1.0
Y_TOP = 0.12
# (x, r) stations: inlet lip -> diffuser throat -> chamber swell -> core
# -> nozzle throat -> nozzle exit.
STATIONS = [
    (0.00, 0.095),
    (0.16, 0.052),
    (0.32, 0.078),
    (0.62, 0.078),
    (0.72, 0.060),
    (1.00, 0.100),
]
N = 80


def smoothstep(t):
    return t * t * (3.0 - 2.0 * t)


def radius(x):
    for (x0, r0), (x1, r1) in zip(STATIONS, STATIONS[1:]):
        if x0 <= x <= x1:
            t = 0.0 if x1 == x0 else (x - x0) / (x1 - x0)
            if (x0, r0) == (0.00, 0.095):
                # bell diffuser: zero wall slope at lip and at throat
                return r0 + (r1 - r0) * smoothstep(t)
            return r0 + t * (r1 - r0)
    return STATIONS[-1][1]


def main():
    pts = [(X1 * i / N, radius(X1 * i / N)) for i in range(N + 1)]
    verts = pts + [(X1, Y_TOP), (0.0, Y_TOP)]
    with open(os.path.join(HERE, "contour.csv"), "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["x_m", "r_m"])
        for x, r in pts:
            w.writerow([f"{x:.6f}", f"{r:.6f}"])
    with open(os.path.join(HERE, "verts.txt"), "w") as f:
        f.write("[" + "], [".join(f"{x:.6f}, {r:.6f}" for x, r in verts) + "]\n")
    r_in = pts[0][1]
    r_min = min(r for _, r in pts)
    r_exit = pts[-1][1]
    print(f"contour: {len(pts)} pts, r_in={r_in:.4f} r_min={r_min:.4f} r_exit={r_exit:.4f}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
