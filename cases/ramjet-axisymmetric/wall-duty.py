#!/usr/bin/env python3
"""wall heat-flux post for the ramjet-axisymmetric flowpath.

reads the case keys and the wall contour, posts the wall heat-flux budget.
this case is inviscid euler_axi with adiabatic slip walls: no wall_temperature,
no viscosity (mu), both walls "slip_wall". an adiabatic wall passes no heat by
definition, so q_wall = 0 W/m^2 on every wetted face — structural, not a
missing measurement. the wetted length is reported for context.

usage:
    python3 wall-duty.py          # reads case.toml + contour.csv,
                                  # writes receipts/wall-flux.json
"""
import csv
import json
import math
import os
import re

HERE = os.path.dirname(os.path.abspath(__file__))


def wetted_length(contour_path):
    """merional contour length of the flowpath wall, from r(x)."""
    if not os.path.exists(contour_path):
        return None
    pts = [(float(r["x_m"]), float(r["r_m"])) for r in csv.DictReader(open(contour_path))]
    length = 0.0
    for (x0, r0), (x1, r1) in zip(pts, pts[1:]):
        length += math.hypot(x1 - x0, r1 - r0)
    return length


def compute_record(case_text, contour_path):
    walls = re.findall(r'^(?:bottom|top)\s*=\s*"(\w+)"', case_text, re.M)
    has_wall_t = re.search(r"^wall_temperature\s*=", case_text, re.M) is not None
    has_mu = re.search(r"^mu\s*=", case_text, re.M) is not None
    adiabatic = (not has_wall_t) and (not has_mu) and all(w == "slip_wall" for w in walls)
    q_wall = 0.0 if adiabatic else None  # None = a real wall to measure
    wl = wetted_length(contour_path)
    return {
        "tag": "ramjet-axisymmetric-wall-flux",
        "walls": walls,
        "adiabatic_slip": adiabatic,
        "wall_temperature_set": has_wall_t,
        "viscosity_set": has_mu,
        "q_wall_w_m2": q_wall,
        "heat_leak_w": 0.0 if adiabatic else None,
        "wetted_contour_length_m": wl,
        "note": "adiabatic slip walls pass no heat; the inviscid case has no "
                "conduction and no wall temperature, so the zero is structural. "
                "a real ramjet wall duty needs a viscous cooled-wall case "
                "(engine-wall-bracket pattern), out of scope for this receipt",
    }


def main():
    case_path = os.path.join(HERE, "case.toml")
    contour = os.path.join(HERE, "contour.csv")
    record = compute_record(open(case_path).read(), contour)
    out = os.path.join(HERE, "receipts", "wall-flux.json")
    os.makedirs(os.path.dirname(out), exist_ok=True)
    with open(out, "w") as handle:
        json.dump(record, handle, indent=2)
        handle.write("\n")
    print(json.dumps(record, indent=2))
    if not record["adiabatic_slip"]:
        raise SystemExit(
            "wall-duty post: the case declares a non-adiabatic wall; "
            "q_wall is not zero and this post does not cover it"
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
