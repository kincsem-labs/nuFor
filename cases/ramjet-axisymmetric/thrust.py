#!/usr/bin/env python3
"""marched thrust post for the ramjet-axisymmetric flowpath.

reads the settled station profile the extract wrote (receipts/profile.csv or
receipts/profile-cold.csv) and the case's freestream inlet state, and posts the
flowpath's thrust. momentum-plus-pressure convention at the exit plane:

- F_gross = mdot * ve + (pe - pa) * ae   (exit momentum + pressure thrust)
- ram     = mdot * u_in                   (inlet momentum flux, ram drag)
- F_net   = F_gross - ram
- pa is the flight ambient (case.toml [boundaries.inflow_state].p); the case
  carries no [boundaries.outflow_state], so pa is the flight condition, not a
  prescribed back-pressure.
- Isp = F_net / (mdot_fuel * g0) on the fuel mass flow (air-breathing
  convention). The cold leg has no fuel (mdot_fuel = 0), so its Isp is reported
  as null; the cold leg's thrust is a pure momentum statement, not an engine
  performance figure.

the honest sign of F_net is whatever the march says. the flowpath baseline
(+288.934 N) and the duct ladder (#60/#62) frame the expectation, but the gate
re-derives every field bit-exactly and does NOT assert a sign (asserting one
would be tuning the target).

usage:
    python3 thrust.py            # reacting leg -> receipts/thrust.json
    python3 thrust.py cold       # cold leg -> receipts/thrust-cold.json
"""
import csv
import json
import math
import os
import sys
import tomllib

HERE = os.path.dirname(os.path.abspath(__file__))
G0 = 9.80665  # m/s^2, standard gravity


def read_case(case_path):
    with open(case_path, "rb") as handle:
        return tomllib.load(handle)


def inlet_state(case):
    inflow = case["boundaries"]["inflow_state"]
    return float(inflow["rho"]), float(inflow["u"]), float(inflow["p"])


def h2_fill(case):
    inj = case["physics"].get("injection", {})
    total = sum(float(v) for v in inj.values())
    return float(inj.get("H2", 0.0)) / total if total > 0 else 0.0


def compute_record(rows, rho_in, u_in, pa, y_h2, reacting=True):
    """the posted record, built from the profile rows and the inlet state.
    gates.py imports this and compares against the committed thrust.json, so
    the re-derivation runs the producer's own arithmetic."""
    exitp = rows[-1]
    enters = rows[0]

    ve = exitp["u_m_s"]
    pe = exitp["p_pa"]
    ae = exitp["area_m2"]
    mdot = exitp["mdot_kg_s"]
    mdot_in = enters["mdot_kg_s"]

    gross = mdot * ve + (pe - pa) * ae
    ram = mdot * u_in
    net = gross - ram
    mdot_fuel = mdot * y_h2 if reacting else 0.0
    isp = (net / (mdot_fuel * G0)) if mdot_fuel > 0 else None
    cont = abs(mdot - mdot_in) / mdot if mdot > 0 else float("inf")

    record = {
        "tag": "ramjet-axisymmetric-thrust-reacting" if reacting
        else "ramjet-axisymmetric-thrust-cold",
        "convention": "momentum-plus-pressure thrust at the exit plane; ambient = "
                      "flight freestream static p; Isp on the H2 fuel mass flow "
                      "(air-breathing) — null on the cold leg (no fuel)",
        "inlet_rho_kg_m3": rho_in,
        "inlet_u_m_s": u_in,
        "ambient_p_pa": pa,
        "exit_rho_check": None,
        "exit_u_m_s": ve,
        "exit_p_pa": pe,
        "exit_area_m2": ae,
        "exit_col": int(exitp["col"]),
        "exit_flux_mach": exitp["flux_mach"],
        "exit_T_k": exitp["T_k"],
        "h2_mass_fraction": y_h2 if reacting else 0.0,
        "mass_flow_kg_s": mdot,
        "mass_flow_inlet_check_kg_s": mdot_in,
        "continuity_rel_error": cont,
        "gross_thrust_n": gross,
        "ram_drag_n": ram,
        "net_thrust_n": net,
        "fuel_mass_flow_kg_s": mdot_fuel,
        "specific_impulse_s": isp,
        "net_sign": "positive" if net > 0 else ("negative" if net < 0 else "zero"),
        "reacting": reacting,
        "note": "the honest march decides the sign; the flowpath baseline "
                "(+288.934 N) and the duct ladder (#60/#62) frame the expectation, "
                "not a target",
    }
    return record


def main():
    leg = "cold" if len(sys.argv) > 1 and sys.argv[1] == "cold" else "reacting"
    case_path = os.path.join(HERE, "case-cold.toml" if leg == "cold" else "case.toml")
    profile = os.path.join(HERE, "receipts", "profile-cold.csv" if leg == "cold" else "profile.csv")
    out = os.path.join(HERE, "receipts", "thrust-cold.json" if leg == "cold" else "thrust.json")

    case = read_case(case_path)
    rows = [{k: float(v) for k, v in r.items()} for r in csv.DictReader(open(profile))]
    rho_in, u_in, pa = inlet_state(case)
    y_h2 = h2_fill(case)
    reacting = "injection" in case["physics"]
    record = compute_record(rows, rho_in, u_in, pa, y_h2, reacting=reacting)

    os.makedirs(os.path.dirname(out), exist_ok=True)
    with open(out, "w") as handle:
        json.dump(record, handle, indent=2)
        handle.write("\n")
    print(json.dumps(record, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
