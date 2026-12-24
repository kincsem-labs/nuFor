#!/usr/bin/env python3
"""wall heat-flux post for the ramjet duct.

reads the case's wall keys and the settled profile and posts the duct's
wall heat-flux budget. the honest result for THIS duct is zero, and the
zero is the physics, not a missing measurement:

- the duct is inviscid euler_2d with adiabatic slip walls: case.toml
  carries no wall_temperature and no viscosity (mu), and both spanwise
  walls are "slip_wall". an adiabatic wall passes no heat by
  definition, so q_wall = 0 W/m^2 on every wetted face. there is no
  conduction term (no viscosity) and no radiation/film term (no wall
  temperature, no film injection) to post.
- the zero is corroborated independently by the energy ledger: the
  stagnation enthalpy of the settled gas equals the unburned inlet's to
  2.8e-5 relative (receipts/profile.csv col 0 vs receipts/inlet-probe).
  if heat were crossing the wall, the ledger would not close — the
  combustion heat stays in the gas, which is exactly why the duct heats
  to 2166 K instead of draining cold (the red anchor's 1.32x formation
  leak).

this is the same "the solver's own row" honesty the engine-integrated-
legs wall-duty post uses, adapted: that case marches a viscous axisymmetric
nozzle with cooled walls and posts a nonzero duty series; this duct has no
wall to pay duty, so the post is the zero budget plus its corroboration.

usage:
    python3 wall_flux.py          # reads receipts/ + case.toml,
                                  # writes receipts/wall-flux.json
"""
import csv
import json
import os
import re

HERE = os.path.dirname(os.path.abspath(__file__))
LEDGER_REL_TOL = 1e-3  # the ledger must close this tight for the zero to stand


def wall_keys(case_path):
    """the wall treatment the case declares: adiabatic slip or not."""
    text = open(case_path).read()
    walls = re.findall(r'^(?:bottom|top)\s*=\s*"(\w+)"', text, re.M)
    has_wall_t = re.search(r"^wall_temperature\s*=", text, re.M) is not None
    has_mu = re.search(r"^mu\s*=", text, re.M) is not None
    return walls, has_wall_t, has_mu


def ledger(rows, inlet):
    """the stagnation-enthalpy ledger: inlet vs settled col 0."""
    h0_in = float(inlet["h0_j_per_kg"])
    h0_out = float(rows[0]["h0_j_per_kg"])
    rel = abs(h0_out - h0_in) / abs(h0_in)
    return h0_in, h0_out, rel


def main():
    case_path = os.path.join(HERE, "case.toml")
    profile = os.path.join(HERE, "receipts", "profile.csv")
    inlet_path = os.path.join(HERE, "receipts", "inlet-probe.json")
    rows = [{k: float(v) for k, v in r.items()} for r in csv.DictReader(open(profile))]
    inlet = json.load(open(inlet_path))

    walls, has_wall_t, has_mu = wall_keys(case_path)
    adiabatic = (not has_wall_t) and (not has_mu) and all(w == "slip_wall" for w in walls)
    q_wall = 0.0 if adiabatic else None  # None = the case has a real wall to measure

    h0_in, h0_out, rel = ledger(rows, inlet)
    corroborated = rel < LEDGER_REL_TOL

    record = {
        "tag": "ramjet-duct-wall-flux",
        "walls": walls,
        "adiabatic_slip": adiabatic,
        "wall_temperature_set": has_wall_t,
        "viscosity_set": has_mu,
        "q_wall_w_m2": q_wall,
        "heat_leak_w": 0.0 if adiabatic else None,
        "h0_inlet_j_per_kg": h0_in,
        "h0_settled_col0_j_per_kg": h0_out,
        "ledger_rel_closure": rel,
        "ledger_rel_tolerance": LEDGER_REL_TOL,
        "ledger_corroborates_zero": corroborated,
        "note": "adiabatic slip walls pass no heat; the closing ledger "
                "(independent of the wall keys) confirms no lateral loss, so "
                "the combustion heat stays in the gas and the duct heats",
    }
    out = os.path.join(HERE, "receipts", "wall-flux.json")
    with open(out, "w") as handle:
        json.dump(record, handle, indent=2)
        handle.write("\n")
    print(json.dumps(record, indent=2))
    if not (adiabatic and corroborated):
        raise SystemExit("wall-flux post: the zero budget is not corroborated")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())