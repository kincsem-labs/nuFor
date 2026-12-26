#!/usr/bin/env python3
"""the ramjet-flowpath wall contour: inlet diffusion + constant-area reacting
core + converging-diverging nozzle, as an axisymmetric radius profile r(x).

the body polygon (verts.txt) is this contour closed over the domain top: the
solid is ABOVE r(x), the fluid is the duct interior 0 <= y < r(x). case.toml
embeds the verts; this script regenerates them and writes contour.csv for the
post-processing gates. run from the case dir:

    python3 mesh_gen.py
"""
import csv
import os

HERE = os.path.dirname(os.path.abspath(__file__))
X1 = 1.0
Y_TOP = 0.12
# (x, r) stations: inlet lip -> inlet throat -> subsonic-diffuser exit
# -> constant-area core -> nozzle throat -> nozzle exit. area ratios follow
# the 1-D cycle (inlet convergence ~ the isentropic M=2.76->M=1 area ratio,
# nozzle expansion ratio ~2.8:1); see PROVENANCE.md for the design rationale.
STATIONS = [
    (0.00, 0.095),
    (0.16, 0.052),
    (0.32, 0.078),
    (0.62, 0.078),
    (0.72, 0.060),
    (1.00, 0.100),
]
N = 80


def radius(x):
    for (x0, r0), (x1, r1) in zip(STATIONS, STATIONS[1:]):
        if x0 <= x <= x1:
            t = 0.0 if x1 == x0 else (x - x0) / (x1 - x0)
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
        f.write("[[" + "], [".join(f"{x:.6f}, {r:.6f}" for x, r in verts) + "]]\n")
    r_in = pts[0][1]
    r_min = min(r for _, r in pts)
    r_exit = pts[-1][1]
    print(f"contour: {len(pts)} pts, r_in={r_in:.4f} r_min={r_min:.4f} r_exit={r_exit:.4f}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())