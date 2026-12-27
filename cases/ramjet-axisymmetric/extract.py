#!/usr/bin/env python3
"""regenerate the ramjet-axisymmetric settled station profile from a marched vtk.

collapses the marched field (reacting euler_axi or cold perfect-gas axisymmetric)
to a per-column station profile over the FLUID cells only (the solid mask excludes
cells whose centre lies inside the body polygon, the solver's own rule), using the
axisymmetric annular area of each cell.

one row per streamwise column:
    col, x_m, area_m2, rho, p, T, u, mach, mdot, flux_mach, e_total, e_over_rho,
    e_int, h0, + species (reacting leg only)

the derived columns (e_over_rho, e_int, h0) are computed from the PRIMITIVES AS
WRITTEN (%.7g), so the h0 identity (e_int + p/rho + u^2/2 == h0) holds exactly
among the printed digits — the committed ramjet-duct convention.
species follow the li2004-h2 lane order on the reacting leg and are omitted on
the cold leg (no species state under eos = perfect).

usage:
    python3 extract.py [settled.vtk] [case.toml]   # default case.toml,
                                                   # writes receipts/profile.csv
    python3 extract.py [settled.vtk] case-cold.toml # cold leg, profile-cold.csv
"""
import csv
import math
import os
import re
import sys
import tomllib

HERE = os.path.dirname(os.path.abspath(__file__))
SPECIES = ["y_H2", "y_O2", "y_H2O", "y_OH", "y_H", "y_O", "y_HO2", "y_H2O2", "y_N2"]


def read_case(case_path):
    with open(case_path, "rb") as h:
        return tomllib.load(h)


def signed_distance(verts, px, py):
    """signed distance to the polygon: negative inside (the solver's rule)."""
    best = float("inf")
    inside = False
    n = len(verts)
    for i in range(n):
        ax, ay = verts[i]
        bx, by = verts[(i + 1) % n]
        ex, ey = bx - ax, by - ay
        l2 = max(ex * ex + ey * ey, 1e-30)
        t = max(0.0, min(1.0, ((px - ax) * ex + (py - ay) * ey) / l2))
        best = min(best, math.hypot(px - ax - t * ex, py - ay - t * ey))
        if (ay > py) != (by > py) and px < ax + (py - ay) * ex / ey:
            inside = not inside
    return -best if inside else best


def solid_mask(case):
    """cell is solid when its CENTRE lies inside the body polygon."""
    mesh = case["mesh"]
    nx, ny = mesh["nx"], mesh["ny"]
    x0, x1, y0, y1 = mesh["x0"], mesh["x1"], mesh["y0"], mesh["y1"]
    dx = (x1 - x0) / nx
    dy = (y1 - y0) / ny
    verts = case["body"]["verts"]
    mask = []
    for j in range(ny):
        for i in range(nx):
            x = x0 + (i + 0.5) * dx
            y = y0 + (j + 0.5) * dy
            mask.append(signed_distance(verts, x, y) <= 0.0)
    return mask


def read_vtk(path):
    text = open(path).read()
    fields = {}
    for m in re.finditer(
        r"SCALARS (\w+) double 1\nLOOKUP_TABLE default\n(.*?)(?=\nSCALARS|\Z)",
        text,
        re.S,
    ):
        fields[m.group(1)] = [float(x) for x in m.group(2).split()]
    return fields


def g7(v):
    return f"{v:.7g}"


def station(case, fields, nx, ny, col, mask):
    """area-weighted station state over the fluid cells of one column."""
    mesh = case["mesh"]
    y0, y1 = mesh["y0"], mesh["y1"]
    dy = (y1 - y0) / ny
    rho = fields["density"]
    p = fields["pressure"]
    T = fields["temperature"]
    mach = fields["mach"]
    ux = fields["velocity_x"]
    area = psum = tsum = msum = fnum = fvel = 0.0
    for j in range(ny):
        k = j * nx + col
        if mask[k]:
            continue
        ym = y0 + j * dy
        yp = ym + dy
        a = math.pi * (yp * yp - ym * ym)  # annular ring area
        m = max(mach[k], 1.0e-9)
        u = ux[k]
        area += a
        psum += a * p[k]
        tsum += a * T[k]
        msum += rho[k] * u * a
        w = rho[k] * u * a
        fnum += w * m
        fvel += w * u
    if area <= 0.0:
        return None
    return {
        "area": area,
        "p": psum / area,
        "T": tsum / area,
        "mdot": msum,
        "flux_mach": (fnum / msum) if msum > 0.0 else 0.0,
        "velocity": (fvel / msum) if msum > 0.0 else 0.0,
        "rho_mean": sum(rho[j * nx + col] for j in range(ny) if not mask[j * nx + col])
        / max(1, sum(1 for j in range(ny) if not mask[j * nx + col])),
    }


def main():
    vtk = sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, "ramjet-axisymmetric.vtk")
    case_path = sys.argv[2] if len(sys.argv) > 2 else os.path.join(HERE, "case.toml")
    if not os.path.exists(vtk):
        raise SystemExit(f"no marched field at {vtk}: run the case first")
    case = read_case(case_path)
    mesh = case["mesh"]
    nx, ny = mesh["nx"], mesh["ny"]
    x0, x1 = mesh["x0"], mesh["x1"]
    dx = (x1 - x0) / nx
    fields = read_vtk(vtk)
    need = ["density", "pressure", "energy", "mach", "temperature", "velocity_x"]
    missing = [k for k in need if k not in fields]
    if missing:
        raise SystemExit(f"vtk is missing fields: {missing}")
    reacting = "y_H2" in fields
    mask = solid_mask(case)

    out_dir = os.path.join(HERE, "receipts")
    os.makedirs(out_dir, exist_ok=True)
    out = os.path.join(out_dir, "profile-cold.csv" if "cold" in case_path else "profile.csv")

    cols = [
        "col", "x_m", "area_m2", "rho_kg_m3", "p_pa", "T_k", "u_m_s", "flux_mach",
        "mdot_kg_s", "e_total_j_m3", "e_over_rho_j_per_kg", "e_int_j_per_kg",
        "h0_j_per_kg",
    ] + (SPECIES if reacting else [])
    nrows = 0
    with open(out, "w", newline="") as handle:
        w = csv.writer(handle, lineterminator="\n")
        w.writerow(cols)
        for i in range(nx):
            st = station(case, fields, nx, ny, i, mask)
            if st is None:
                continue
            fl = [j for j in range(ny) if not mask[j * nx + i]]
            rho_i = sum(fields["density"][j * nx + i] for j in fl) / len(fl)
            p_i = st["p"]
            e_i = sum(fields["energy"][j * nx + i] for j in fl) / len(fl)
            u_i = st["velocity"]
            rho_w, p_w, u_w = float(g7(rho_i)), float(g7(p_i)), float(g7(u_i))
            e_w = float(g7(e_i))
            e_over_rho = e_w / rho_w
            e_int = e_over_rho - 0.5 * u_w * u_w
            h0 = e_over_rho + p_w / rho_w
            row = [
                i, repr(x0 + (i + 0.5) * dx), repr(st["area"]),
                g7(rho_i), g7(p_i), g7(st["T"]), g7(u_i), g7(st["flux_mach"]),
                g7(st["mdot"]), g7(e_i), repr(e_over_rho), repr(e_int), repr(h0),
            ]
            if reacting:
                for s in SPECIES:
                    row.append(g7(sum(fields[s][j * nx + i] for j in fl) / len(fl)))
            w.writerow(row)
            nrows += 1
    print(f"wrote {out} ({nrows} fluid columns from {vtk})")
    return 0


if __name__ == "__main__":
    sys.exit(main())
