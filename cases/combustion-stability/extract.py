#!/usr/bin/env python3
"""extract the driven-response record from a combustion-stability march.

reads a run directory of numbered VTK snapshots (a STRUCTURED_POINTS
staircase-axisymmetric march) plus its snapshots.csv index, and emits the
committed receipt artifacts the gate re-derives from:

    history.csv    step,t,sonic_mdot_kg_s,drive_factor   one row per snapshot
    driven.json    the driven-experiment summary the gate re-derives from

the sonic observable matches the solver's detector (crates/nufor-core/
src/settle.rs sonic_station_mass_flow): the first column where the
mass-weighted flux mach crosses one, interpolated between the straddling
columns. annuli are pi*(r_out^2 - r_in^2) over the grid's radial FACES
(this lane writes cell-centred POINT_DATA on a STRUCTURED_POINTS grid, so
the face radii are y0 + j*dy, not the cell centres). solid cells come from
the case polygon. the same convention the engine-integrated-legs record
uses (cases/engine-integrated-legs/extract.py), adapted to the
STRUCTURED_POINTS header this lane writes instead of RECTILINEAR_GRID.

drive_factor is the reservoir's modulation factor at the snapshot's time,
recomputed here from the case's [boundaries.modulation] block with the
same rule the solver runs (crates/nufor-core/src/feed_system.rs
reservoir_modulation_factor), so the receipt carries the drive alongside
the response it produced.

usage:
    python3 extract.py <run-dir> [case.toml] [out-dir]

the run dir is the directory the cli wrote (the vtk-*.vtk numbered fields
and snapshots.csv). the case.toml defaults to the one beside this script.
the out-dir defaults to <case dir>/receipts; the frequency sweep passes a
per-frequency directory so each frequency's history.csv lands beside its
own case (receipts/sweep/<freq>/).
"""
import ast
import csv
import json
import math
import os
import re
import sys


def parse_case(path):
    text = open(path).read()
    i = text.index("verts = [")
    depth = 1
    for j in range(i + 9, len(text)):
        if text[j] == "[":
            depth += 1
        elif text[j] == "]":
            depth -= 1
            if depth == 0:
                break
    verts = ast.literal_eval(text[i + 8 : j + 1])
    sections = {}
    current = None
    for line in text.splitlines():
        s = line.strip()
        if s.startswith("[") and s.endswith("]"):
            current = s[1:-1]
            sections[current] = {}
            continue
        if current is None or "=" not in s:
            continue
        k, v = s.split("=", 1)
        v = v.split("#")[0].strip()
        if len(v) >= 2 and v[0] == v[-1] and v[0] in "\"'":
            v = v[1:-1]
        sections[current][k.strip()] = v
    return verts, sections


def parse_vtk(path):
    txt = open(path).read()
    fields = {}
    for m in re.finditer(
        r"SCALARS\s+(\w+)\s+double\s+1\s*\nLOOKUP_TABLE\s+\w+\s*\n((?:.|\n)*?)(?=\nSCALARS|\nCELL_DATA|\Z)",
        txt,
    ):
        fields[m.group(1)] = [float(x) for x in m.group(2).split()]
    # STRUCTURED_POINTS: DIMENSIONS nx ny 1, ORIGIN x0 y0 0, SPACING dx dy 1.
    dim = re.search(r"DIMENSIONS\s+(\d+)\s+(\d+)\s+1", txt)
    org = re.search(r"ORIGIN\s+([-\d.eE+]+)\s+([-\d.eE+]+)\s+0", txt)
    spc = re.search(r"SPACING\s+([-\d.eE+]+)\s+([-\d.eE+]+)\s+1", txt)
    nx, ny = int(dim.group(1)), int(dim.group(2))
    x0, y0 = float(org.group(1)), float(org.group(2))
    dx, dy = float(spc.group(1)), float(spc.group(2))
    return fields, nx, ny, x0, y0, dx, dy


def solid_mask(verts, xc, yc):
    n = len(verts)
    mask = []
    for y in yc:
        for x in xc:
            inside = False
            for a in range(n):
                ax, ay = verts[a]
                bx, by = verts[(a + 1) % n]
                if (ay > y) != (by > y) and x < (bx - ax) * (y - ay) / (by - ay) + ax:
                    inside = not inside
            mask.append(inside)
    return mask


def column_states(fields, nxc, nyc, ys, mask):
    rho = fields["density"]
    p = fields["pressure"]
    T = fields["temperature"]
    ux = fields["velocity_x"]
    mach = fields["mach"]
    states = []
    for c in range(nxc):
        area = flnum = fl = mdot = psum = tsum = velnum = 0.0
        for j in range(nyc):
            if mask[j * nxc + c]:
                continue
            k = j * nxc + c
            rm = ys[j]
            rp = ys[j + 1]
            a = math.pi * (rp * rp - rm * rm)
            m = max(mach[k], 1e-9)
            u = ux[k]
            w = rho[k] * u * a
            area += a
            mdot += w
            fl += w
            flnum += w * m
            velnum += w * u
            psum += a * p[k]
            tsum += a * T[k]
        if area <= 0.0 or fl <= 0.0:
            states.append(None)
        else:
            states.append(
                {
                    "area": area,
                    "flux_mach": flnum / fl,
                    "mdot": mdot,
                    "velocity": velnum / fl,
                    "p": psum / area,
                    "T": tsum / area,
                }
            )
    return states


def sonic_crossing(states):
    for c in range(1, len(states)):
        left = states[c - 1]
        right = states[c]
        if left is None or right is None:
            continue
        if left["flux_mach"] < 1.0 <= right["flux_mach"]:
            frac = (1.0 - left["flux_mach"]) / max(
                right["flux_mach"] - left["flux_mach"], 1e-12
            )
            return {
                "col": c,
                "frac": frac,
                "mdot": left["mdot"] + frac * (right["mdot"] - left["mdot"]),
                "area": left["area"] + frac * (right["area"] - left["area"]),
            }
    return None


def modulation_factor(mod, t):
    """the solver's reservoir_modulation_factor, recomputed for the receipt."""
    if mod is None:
        return 1.0
    amp = float(mod.get("amplitude", 0.0))
    freq = float(mod.get("frequency_hz", 0.0))
    start = float(mod.get("start_time", 0.0))
    stop = mod.get("stop_time")
    stop = float(stop) if stop not in (None, "") else None
    if amp == 0.0 or not math.isfinite(freq) or freq <= 0.0:
        return 1.0
    if t < start:
        return 1.0
    if stop is not None and t >= stop:
        return 1.0
    return 1.0 + amp * math.sin(2.0 * math.pi * freq * t)


def main():
    if len(sys.argv) < 2:
        print(__doc__)
        return 2
    run_dir = sys.argv[1]
    case_path = (
        sys.argv[2]
        if len(sys.argv) > 2
        else os.path.join(os.path.dirname(os.path.abspath(__file__)), "case-baseline.toml")
    )
    out_dir = (
        sys.argv[3]
        if len(sys.argv) > 3
        else os.path.join(os.path.dirname(os.path.abspath(case_path)), "receipts")
    )
    os.makedirs(out_dir, exist_ok=True)
    verts, sections = parse_case(case_path)
    mesh = sections["mesh"]
    x0 = float(mesh.get("x0", 0.0))
    y0 = float(mesh.get("y0", 0.0))
    dx = float(mesh.get("dx", 0.0)) or (float(mesh["x1"]) - x0) / int(mesh["nx"])
    dy = (float(mesh["y1"]) - y0) / int(mesh["ny"])
    mod = sections.get("boundaries.modulation")

    index_path = os.path.join(run_dir, "snapshots.csv")
    history = []
    with open(index_path) as handle:
        for row in csv.DictReader(handle):
            step = int(row["step"])
            t = float(row["t"])
            fields, nxc, nyc, vx0, vy0, vdx, vdy = parse_vtk(
                os.path.join(run_dir, row["vtk"])
            )
            # face radii: STRUCTURED_POINTS cell-centred, faces at y0 + j*dy
            ys = [vy0 + j * vdy for j in range(nyc + 1)]
            xc = [vx0 + (i + 0.5) * vdx for i in range(nxc)]
            yc = [vy0 + (j + 0.5) * vdy for j in range(nyc)]
            mask = solid_mask(verts, xc, yc)
            states = column_states(fields, nxc, nyc, ys, mask)
            sonic = sonic_crossing(states)
            history.append(
                {
                    "step": step,
                    "t": f"{t:.9e}",
                    "sonic_mdot_kg_s": (f"{sonic['mdot']:.9e}" if sonic else ""),
                    "drive_factor": f"{modulation_factor(mod, t):.9e}",
                }
            )
    with open(os.path.join(out_dir, "history.csv"), "w", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=["step", "t", "sonic_mdot_kg_s", "drive_factor"],
            lineterminator="\n",
        )
        writer.writeheader()
        writer.writerows(history)

    print(f"wrote {os.path.join(out_dir, 'history.csv')} ({len(history)} rows)")
    return 0


if __name__ == "__main__":
    sys.exit(main())