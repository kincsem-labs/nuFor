#!/usr/bin/env python3
"""regenerate the ramjet-duct settled profile from a marched vtk.

the case marches a planar 120x16 duct; the gate audits a single settled
COLUMN profile. this script collapses the marched field to that profile:
one row per streamwise column, the column's mean over the 16 spanwise
rows (the field is near-planar, v == 0, so the mean is the column state;
the within-column spread is documented in PROVENANCE.md).

the derived columns are computed from the PRIMITIVES AS WRITTEN, so the
gate's h0 identity (e_int + p/rho + u^2/2 == h0) holds exactly among the
printed digits, the same convention the committed receipts use:

    e_over_rho = e_total / rho
    e_int      = e_over_rho - u^2/2
    h0         = e_over_rho + p/rho

primitives print at seven significant digits (%.7g); the derived columns
and x carry full float precision. species follow the li2004-h2 lane order.

usage:
    python3 extract.py [settled.vtk]   # default: the step-8000 snapshot
                                       # writes receipts/profile.csv
"""
import csv
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
NX, NY = 120, 16
X0, X1 = 0.0, 0.8
SPECIES = ["y_H2", "y_O2", "y_H2O", "y_OH", "y_H", "y_O", "y_HO2", "y_H2O2", "y_N2"]


def read_vtk(path):
    """the scalar fields of a structured-points ascii vtk, in file order."""
    text = open(path).read()
    fields = {}
    for m in re.finditer(
        r"SCALARS (\w+) double 1\nLOOKUP_TABLE default\n(.*?)(?=\nSCALARS|\Z)",
        text,
        re.S,
    ):
        fields[m.group(1)] = [float(x) for x in m.group(2).split()]
    return fields


def col_mean(f):
    """the mean of one field over each streamwise column."""
    return [sum(f[i * NY:(i + 1) * NY]) / NY for i in range(NX)]


def g7(v):
    """seven significant digits, the committed receipts' primitive format."""
    return f"{v:.7g}"


def main():
    vtk = sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, "vtk-008000.vtk")
    if not os.path.exists(vtk):
        raise SystemExit(f"no marched field at {vtk}: run the case first")
    f = read_vtk(vtk)
    need = ["density", "pressure", "energy", "mach", "temperature", "velocity_x", "velocity_y"] + SPECIES
    missing = [k for k in need if k not in f]
    if missing:
        raise SystemExit(f"vtk is missing fields: {missing}")

    rho = col_mean(f["density"])
    p = col_mean(f["pressure"])
    e = col_mean(f["energy"])          # total energy density, J/m^3
    mach = col_mean(f["mach"])
    T = col_mean(f["temperature"])
    u = col_mean(f["velocity_x"])
    v = col_mean(f["velocity_y"])
    y = {s: col_mean(f[s]) for s in SPECIES}

    dx = (X1 - X0) / NX
    out = os.path.join(HERE, "receipts", "profile.csv")
    os.makedirs(os.path.dirname(out), exist_ok=True)
    cols = [
        "col", "x_m", "rho_kg_m3", "p_pa", "T_k", "u_m_s", "v_m_s", "mach",
        "e_total_j_m3", "e_over_rho_j_per_kg", "e_int_j_per_kg", "h0_j_per_kg",
    ] + SPECIES
    with open(out, "w", newline="") as handle:
        # LF line endings: the committed receipts are LF, and the md5
        # manifest must verify from a fresh checkout, not just from this
        # working copy (csv's default \r\n would not survive git's
        # normalization and would break md5sum -c downstream).
        w = csv.writer(handle, lineterminator="\n")
        w.writerow(cols)
        for i in range(NX):
            # primitives as written; derived columns from the written digits.
            rho_w, p_w, u_w = float(g7(rho[i])), float(g7(p[i])), float(g7(u[i]))
            e_w = float(g7(e[i]))
            e_over_rho = e_w / rho_w
            e_int = e_over_rho - 0.5 * u_w * u_w
            h0 = e_over_rho + p_w / rho_w
            row = [
                i, repr((X0 + (i + 0.5) * dx)),
                g7(rho[i]), g7(p[i]), g7(T[i]), g7(u[i]), g7(v[i]), g7(mach[i]),
                g7(e[i]), repr(e_over_rho), repr(e_int), repr(h0),
            ]
            row += [g7(y[s][i]) for s in SPECIES]
            w.writerow(row)
    print(f"wrote {out} ({NX} columns from {vtk})")
    return 0


if __name__ == "__main__":
    sys.exit(main())