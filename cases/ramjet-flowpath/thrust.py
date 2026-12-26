#!/usr/bin/env python3
"""marched thrust post for the ramjet flowpath.

reads the settled station profile the extract wrote (receipts/profile.csv)
and the case's freestream inlet state, and posts the flowpath's thrust.
this is the chamber-throat momentum-plus-pressure convention at the exit
plane, adapted to an air-breathing flowpath with a nozzle (see PROVENANCE.md):

- the flowpath is an axisymmetric inlet + heated core + converging-diverging
  nozzle. the exit plane carries a throat and an exit area, so the pressure
  thrust term (pe - pa)*ae IS evaluable, unlike the bare ramjet-duct.
- the ambient pa is the FLIGHT ambient: the freestream static pressure the
  engine ingests (case.toml [boundaries.inflow_state].p). the case carries no
  [boundaries.outflow_state] (the exit runs supersonic_outflow), so pa is the
  flight condition, not a prescribed back-pressure; that distinction is stated
  in the record.
- mass flow is the area-integrated rho*u at the exit plane (profile mdot);
  continuity holds the same mdot at the inlet (reported as a check).
- gross thrust is the exit momentum flux plus the pressure thrust:
      F_gross = mdot * ve + (pe - pa) * ae
- ram drag is the inlet momentum flux, mdot * u_in (u_in the freestream).
- net thrust is gross minus ram: F_net = F_gross - ram.
- specific impulse is on the FUEL (H2) mass flow, the air-breathing
  convention: Isp = F_net / (mdot_fuel * g0), with mdot_fuel the H2 mass
  fraction of the fill times the captured mdot. (the chamber-throat Isp uses
  total flow; an air-breather's Isp is per fuel, and that is what is posted.)

the honest sign of F_net is whatever the march says. the feasibility doc
(#58) expects positive net thrust once the nozzle expands; if the march says
otherwise, that is the receipt. the gate re-derives every field bit-exactly
and does NOT assert a sign (asserting one would be tuning the target).

usage:
    python3 thrust.py            # reads receipts/, writes receipts/thrust.json
"""
import csv
import json
import os
import tomllib

HERE = os.path.dirname(os.path.abspath(__file__))
G0 = 9.80665  # m/s^2, standard gravity


def inlet_state(case_path):
    """the freestream the flowpath ingests: rho, u, p (flight ambient)."""
    with open(case_path, "rb") as handle:
        case = tomllib.load(handle)
    inflow = case["boundaries"]["inflow_state"]
    return float(inflow["rho"]), float(inflow["u"]), float(inflow["p"])


def h2_fill(case_path):
    """the H2 mass fraction of the fill (the fuel)."""
    with open(case_path, "rb") as handle:
        case = tomllib.load(handle)
    inj = case["physics"].get("injection", {})
    total = sum(float(v) for v in inj.values())
    return float(inj.get("H2", 0.0)) / total if total > 0 else 0.0


def compute_record(rows, rho_in, u_in, pa, y_h2):
    """the posted record, built from the profile rows and the inlet state.
    gates.py imports this and compares against the committed thrust.json,
    so the re-derivation runs the producer's own arithmetic."""
    exitp = rows[-1]
    enters = rows[0]

    ve = exitp["u_m_s"]
    pe = exitp["p_pa"]
    ae = exitp["area_m2"]
    mdot = exitp["mdot_kg_s"]
    mdot_in = enters["mdot_kg_s"]

    gross = mdot * ve + (pe - pa) * ae        # exit momentum + pressure thrust
    ram = mdot * u_in                          # inlet momentum flux (ram drag)
    net = gross - ram
    mdot_fuel = mdot * y_h2
    isp = net / (mdot_fuel * G0) if mdot_fuel > 0 else float("nan")
    cont = abs(mdot - mdot_in) / mdot if mdot > 0 else float("inf")

    record = {
        "tag": "ramjet-flowpath-thrust",
        "convention": "momentum-plus-pressure thrust at the exit plane; ambient = flight "
                      "freestream static p; Isp on the H2 fuel mass flow (air-breathing)",
        "inlet_rho_kg_m3": rho_in,
        "inlet_u_m_s": u_in,
        "ambient_p_pa": pa,
        "exit_rho_check": None,
        "exit_u_m_s": ve,
        "exit_p_pa": pe,
        "exit_area_m2": ae,
        "exit_col": int(exitp["col"]),
        "h2_mass_fraction": y_h2,
        "mass_flow_kg_s": mdot,
        "mass_flow_inlet_check_kg_s": mdot_in,
        "continuity_rel_error": cont,
        "gross_thrust_n": gross,
        "ram_drag_n": ram,
        "net_thrust_n": net,
        "fuel_mass_flow_kg_s": mdot_fuel,
        "specific_impulse_s": isp,
        "net_sign": "positive" if net > 0 else ("negative" if net < 0 else "zero"),
        "note": "the honest march decides the sign; the doc (#58) expects positive net "
                "thrust once the nozzle expands, a bare duct (#60/#62) is net drag",
    }
    return record


def main():
    profile = os.path.join(HERE, "receipts", "profile.csv")
    case_path = os.path.join(HERE, "case.toml")
    rows = [{k: float(v) for k, v in r.items()} for r in csv.DictReader(open(profile))]
    rho_in, u_in, pa = inlet_state(case_path)
    y_h2 = h2_fill(case_path)
    record = compute_record(rows, rho_in, u_in, pa, y_h2)
    out = os.path.join(HERE, "receipts", "thrust.json")
    with open(out, "w") as handle:
        json.dump(record, handle, indent=2)
        handle.write("\n")
    print(json.dumps(record, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
