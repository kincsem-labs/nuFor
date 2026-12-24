#!/usr/bin/env python3
"""marched thrust post for the legged integrated engine case.

reads the settled column profile the extract wrote (receipts/profile.csv)
and the case's ambient outflow pressure, and posts the vacuum-style thrust
at the exit plane, referenced to the chamber pressure and the throat area
as the thrust coefficient, and to gravity as the specific impulse. this is
the same convention cases/chamber-throat/thrust.py uses, so the two cases'
thrust numbers are comparable.

the exit plane is the last profiled column; the throat is the minimum-area
column; the chamber pressure is the area-weighted mean over the chamber
stations. the mass flow is the exit column's own sonic-station reading.

usage:
    python3 thrust.py            # reads receipts/, writes receipts/thrust.json
"""
import csv
import json
import os
import re

G0 = 9.80665
HERE = os.path.dirname(os.path.abspath(__file__))


def ambient_pa(case_path):
    text = open(case_path).read()
    m = re.search(r"outflow_state.*?p\s*=\s*([\d.eE+-]+)", text, re.S)
    if m is None:
        raise SystemExit("case.toml carries no [boundaries.outflow_state] p")
    return float(m.group(1))


def main():
    profile = os.path.join(HERE, "receipts", "profile.csv")
    case_path = os.path.join(HERE, "case.toml")
    rows = [{k: float(v) for k, v in r.items()} for r in csv.DictReader(open(profile))]
    throat = min(rows, key=lambda r: r["area_m2"])
    exitp = rows[-1]
    chamber = [r for r in rows if r["x_m"] <= 0.075]
    chamber_p = sum(r["p_pa"] * r["area_m2"] for r in chamber) / sum(
        r["area_m2"] for r in chamber
    )
    chamber_mdot = sum(r["mdot_kg_s"] for r in chamber) / len(chamber)

    pa = ambient_pa(case_path)
    mdot = exitp["mdot_kg_s"]
    ve = exitp["velocity_m_s"]
    pe = exitp["p_pa"]
    ae = exitp["area_m2"]
    at = throat["area_m2"]

    thrust = mdot * ve + (pe - pa) * ae
    cf = thrust / (chamber_p * at)
    isp = thrust / (mdot * G0)

    record = {
        "tag": "engine-integrated-legs-thrust",
        "chamber_p0_pa": chamber_p,
        "throat_area_m2": at,
        "throat_col": int(throat["col"]),
        "throat_x_m": throat["x_m"],
        "exit_area_m2": ae,
        "exit_col": int(exitp["col"]),
        "exit_p_pa": pe,
        "ambient_p_pa": pa,
        "exit_velocity_m_s": ve,
        "mass_flow_exit_kg_s": mdot,
        "mass_flow_chamber_kg_s": chamber_mdot,
        "thrust_n": thrust,
        "thrust_coefficient": cf,
        "specific_impulse_s": isp,
    }
    out = os.path.join(HERE, "receipts", "thrust.json")
    with open(out, "w") as handle:
        json.dump(record, handle, indent=2)
        handle.write("\n")
    print(json.dumps(record, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
