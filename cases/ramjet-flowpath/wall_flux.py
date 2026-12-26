#!/usr/bin/env python3
"""wall heat-flux post for the ramjet flowpath.

reads the case's wall keys and posts the flowpath's wall heat-flux budget.
the honest result for THIS case is zero, and the zero is structural, not a
missing measurement:

- the flowpath is inviscid euler_axi with adiabatic slip walls: case.toml
  carries no wall_temperature and no viscosity (mu), and both spanwise walls
  are "slip_wall". an adiabatic wall passes no heat by definition, so
  q_wall = 0 W/m^2 on every wetted face. there is no conduction term (no
  viscosity) and no radiation/film term (no wall temperature, no film
  injection) to post.
- the wetted wall is the flowpath body (the inlet + core + nozzle contour of
  mesh_gen.py), rasterized on the staircase grid; its length is reported for
  context, but the flux through it is zero because the wall is adiabatic.

this is the same "the solver's own row" honesty the ramjet-duct wall post
uses, adapted to the flowpath body: a real ramjet wall would run hot and carry
a real duty, which needs a viscous + cooled-wall case (the engine-wall-bracket
pattern); this inviscid receipt models adiabatic slip walls, so the post is
the zero budget and its structural reason.

usage:
    python3 wall_flux.py          # reads case.toml + contour.csv,
                                  # writes receipts/wall-flux.json
"""
import csv
import json
import math
import os
import re

HERE = os.path.dirname(os.path.abspath(__file__))


def wetted_length(contour_path):
    """the merional contour length of the flowpath wall, from r(x)."""
    if not os.path.exists(contour_path):
        return None
    pts = [(float(r["x_m"]), float(r["r_m"])) for r in csv.DictReader(open(contour_path))]
    length = 0.0
    for (x0, r0), (x1, r1) in zip(pts, pts[1:]):
        length += math.hypot(x1 - x0, r1 - r0)
    return length


def compute_record(case_text, contour_path):
    """the posted wall-flux record, built from the case text and the contour.
    gates.py imports this and compares against the committed wall-flux.json,
    so the re-derivation runs the producer's own arithmetic."""
    walls = re.findall(r'^(?:bottom|top)\s*=\s*"(\w+)"', case_text, re.M)
    has_wall_t = re.search(r"^wall_temperature\s*=", case_text, re.M) is not None
    has_mu = re.search(r"^mu\s*=", case_text, re.M) is not None
    adiabatic = (not has_wall_t) and (not has_mu) and all(w == "slip_wall" for w in walls)
    q_wall = 0.0 if adiabatic else None  # None = the case has a real wall to measure
    wl = wetted_length(contour_path)
    return {
        "tag": "ramjet-flowpath-wall-flux",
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
    adiabatic = record["adiabatic_slip"]
    out = os.path.join(HERE, "receipts", "wall-flux.json")
    with open(out, "w") as handle:
        json.dump(record, handle, indent=2)
        handle.write("\n")
    print(json.dumps(record, indent=2))
    if not adiabatic:
        raise SystemExit("wall-flux post: the case declares a non-adiabatic wall; "
                         "q_wall is not zero and this post does not cover it")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
