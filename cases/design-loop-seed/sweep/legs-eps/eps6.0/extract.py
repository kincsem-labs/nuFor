#!/usr/bin/env python3
"""extract the committed record from an engine-integrated-legs run directory.

reads the case's settled vtk snapshot plus the per-step snapshots.csv
index a `interval_steps = 1` march writes, and emits the committed
receipt artifacts the gate re-derives from:

    history.csv    step,t,sonic_mdot_kg_s   (one row per marched step)
    profile.csv    col,x_m,area_m2,flux_mach,mdot_kg_s,velocity_m_s,p_pa,T_k
    settled.json   the settled-state summary the gate re-derives from

the sonic observable matches the solver's detector (crates/nufor-core/
src/settle.rs sonic_station_mass_flow): the first column where the
mass-weighted flux mach crosses one, interpolated between the straddling
columns. annuli are pi*(r_out^2 - r_in^2) over the grid's radial nodes;
solid cells come from the case polygon. the station velocity is the
mass-flux-weighted mean axial velocity, the same convention the
chamber-throat record uses (cases/chamber-throat/chamber_fields.py
station_state), so the thrust post reads it the same way.

usage:
    python3 extract.py <run-dir> [case.toml]

the run dir is the directory the cli wrote (the settled vtk, the vtk-*.vtk
numbered fields and snapshots.csv of a per-step march).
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

    def coord(name):
        m = re.search(name + r"\s+(\d+)\s+double\s*\n((?:[-\d.eE+]+\s*)+)", txt)
        return [float(x) for x in m.group(2).split()]

    return fields, coord("X_COORDINATES"), coord("Y_COORDINATES")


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


def column_states(fields, xs, ys, mask, nxc, nyc):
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


def main():
    if len(sys.argv) < 2:
        print(__doc__)
        return 2
    run_dir = sys.argv[1]
    case_path = (
        sys.argv[2]
        if len(sys.argv) > 2
        else os.path.join(os.path.dirname(os.path.abspath(__file__)), "case.toml")
    )
    out_dir = os.path.join(os.path.dirname(os.path.abspath(case_path)), "receipts")
    verts, sections = parse_case(case_path)
    mesh = sections["mesh"]
    name = sections["metadata"]["name"]

    # per-step history from the numbered fields + their index
    index_path = os.path.join(run_dir, "snapshots.csv")
    history = []
    with open(index_path) as handle:
        for row in csv.DictReader(handle):
            step = int(row["step"])
            fields, xs, ys = parse_vtk(os.path.join(run_dir, row["vtk"]))
            xc = [(xs[i] + xs[i + 1]) / 2 for i in range(len(xs) - 1)]
            yc = [(ys[j] + ys[j + 1]) / 2 for j in range(len(ys) - 1)]
            mask = solid_mask(verts, xc, yc)
            states = column_states(fields, xs, ys, mask, len(xc), len(yc))
            sonic = sonic_crossing(states)
            history.append(
                {
                    "step": step,
                    "t": row["t"],
                    "sonic_mdot_kg_s": (
                        f"{sonic['mdot']:.9e}" if sonic else ""
                    ),
                }
            )
    with open(os.path.join(out_dir, "history.csv"), "w", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=["step", "t", "sonic_mdot_kg_s"],
            lineterminator="\n",
        )
        writer.writeheader()
        writer.writerows(history)

    # settled profile + state from the final snapshot
    fields, xs, ys = parse_vtk(os.path.join(run_dir, f"{name}.vtk"))
    xc = [(xs[i] + xs[i + 1]) / 2 for i in range(len(xs) - 1)]
    yc = [(ys[j] + ys[j + 1]) / 2 for j in range(len(ys) - 1)]
    mask = solid_mask(verts, xc, yc)
    states = column_states(fields, xs, ys, mask, len(xc), len(yc))
    with open(os.path.join(out_dir, "profile.csv"), "w", newline="") as handle:
        writer = csv.writer(handle, lineterminator="\n")
        writer.writerow(
            [
                "col",
                "x_m",
                "area_m2",
                "flux_mach",
                "mdot_kg_s",
                "velocity_m_s",
                "p_pa",
                "T_k",
            ]
        )
        for c, s in enumerate(states):
            if s is None:
                continue
            writer.writerow(
                [
                    c,
                    f"{xc[c]:.9e}",
                    f"{s['area']:.9e}",
                    f"{s['flux_mach']:.9e}",
                    f"{s['mdot']:.9e}",
                    f"{s['velocity']:.9e}",
                    f"{s['p']:.9e}",
                    f"{s['T']:.9e}",
                ]
            )

    sonic = sonic_crossing(states)
    if sonic is None:
        print("no sonic crossing in the settled field", file=sys.stderr)
        return 1
    p_max = max(fields["pressure"])
    settled = {
        "case": name,
        "steps": history[-1]["step"] if history else None,
        "sonic_col": sonic["col"],
        "sonic_x_m": xc[sonic["col"] - 1]
        + sonic["frac"] * (xc[sonic["col"]] - xc[sonic["col"] - 1]),
        "sonic_mdot_kg_s": sonic["mdot"],
        "sonic_area_m2": sonic["area"],
        "chamber_flux_mach": next(
            s["flux_mach"] for s in states[:6] if s is not None
        ),
        "exit_flux_mach": next(
            s["flux_mach"] for s in reversed(states) if s is not None
        ),
        "p_max_pa": p_max,
        "chamber_p_pa": float(sections["initial_condition"]["p0"]),
        "reservoir_p_pa": float(sections["boundaries.inflow_state"]["p"]),
        "back_p_pa": float(sections["boundaries.outflow_state"]["p"]),
        "injector_area_m2": float(sections["boundaries"]["injector_area"]),
        "wall_temperature_k": float(sections["physics"]["wall_temperature"]),
        "wall_emissivity": float(sections["physics"]["wall_emissivity"]),
        "wall_film_coefficient": float(sections["physics"]["wall_film_coefficient"]),
        "settle_keys": {
            "enabled": sections["time"]["settle_enabled"] == "true",
            "warmup_steps": int(sections["time"]["settle_warmup_steps"]),
            "window": int(sections["time"]["settle_window"]),
            "slope_tolerance": float(sections["time"]["settle_slope_tolerance"]),
            "decision": sections["time"]["settle_decision"] == "true",
        },
    }
    with open(os.path.join(out_dir, "settled.json"), "w") as handle:
        json.dump(settled, handle, indent=2)
        handle.write("\n")
    print(json.dumps(settled, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())