#!/usr/bin/env python3
"""marched thrust post for the ramjet duct.

reads the settled column profile the extract wrote (receipts/profile.csv)
and the case's freestream inlet state, and posts the duct's momentum
thrust. this is the same momentum-flux convention chamber-throat and
engine-integrated-legs use for the gross-thrust term, adapted to what
THIS duct physically supports (see PROVENANCE.md section 5):

- the duct is a constant-area planar duct with a supersonic inflow and a
  supersonic outflow. there is NO throat and NO ambient back-pressure
  (case.toml carries no [boundaries.outflow_state]), so the nozzle thrust
  coefficient Cf (thrust against a throat area) and a pressure-thrust term
  (pe - pa)*ae are NOT evaluable here. the post is the momentum thrust.
- mass flow is the freestream capture, mdot = rho_in * u_in * A, with A the
  duct cross-section (height y1-y0 times unit depth). continuity holds the
  same mdot at the exit (rho_e * u_e ~ rho_in * u_in).
- gross thrust is the exit momentum flux, mdot * ve. ram drag is the inlet
  momentum flux, mdot * vin. net momentum thrust is their difference,
  mdot * (ve - vin).
the honest result for a BARE constant-area duct is a NEGATIVE net thrust:
heating a supersonic flow in constant area decelerates it toward mach 1
(Rayleigh flow), so ve < vin and the duct carries net momentum DRAG. a real
ramjet recovers thrust in a nozzle/diffuser, which is out of scope for this
duct receipt. the post reports gross, ram and net with that sign stated.

thrust coefficient Cf and specific impulse are NOT posted: Cf needs a throat
area and Isp needs an ambient reference, and this case carries neither (no
throat, no [boundaries.outflow_state]). posting them would invent geometry
the duct does not have.

usage:
    python3 thrust.py            # reads receipts/, writes receipts/thrust.json
"""
import csv
import json
import os
import tomllib

HERE = os.path.dirname(os.path.abspath(__file__))


def inlet_state(case_path):
    """the freestream inlet the duct ingests: rho, u, and the duct height."""
    with open(case_path, "rb") as handle:
        case = tomllib.load(handle)
    inflow = case["boundaries"]["inflow_state"]
    mesh = case["mesh"]
    height = mesh["y1"] - mesh["y0"]
    return float(inflow["rho"]), float(inflow["u"]), height


def main():
    profile = os.path.join(HERE, "receipts", "profile.csv")
    case_path = os.path.join(HERE, "case.toml")
    rows = [{k: float(v) for k, v in r.items()} for r in csv.DictReader(open(profile))]
    exitp = rows[-1]

    rho_in, u_in, height = inlet_state(case_path)
    area = height * 1.0  # planar duct, unit depth

    ve = exitp["u_m_s"]
    rho_e = exitp["rho_kg_m3"]

    mdot = rho_in * u_in * area          # freestream capture, kg/s
    mdot_exit = rho_e * ve * area        # exit momentum flux check, kg/s
    gross = mdot * ve                    # exit momentum flux, N
    ram = mdot * u_in                    # inlet momentum flux (ram drag), N
    net = gross - ram                    # net momentum thrust, N (negative: Rayleigh)

    record = {
        "tag": "ramjet-duct-thrust",
        "convention": "momentum thrust; no throat/ambient so no Cf or pressure-thrust term",
        "duct_height_m": height,
        "flow_area_m2": area,
        "inlet_rho_kg_m3": rho_in,
        "inlet_u_m_s": u_in,
        "exit_rho_kg_m3": rho_e,
        "exit_u_m_s": ve,
        "exit_col": int(exitp["col"]),
        "mass_flow_kg_s": mdot,
        "mass_flow_exit_check_kg_s": mdot_exit,
        "continuity_rel_error": abs(mdot_exit - mdot) / mdot,
        "gross_thrust_n": gross,
        "ram_drag_n": ram,
        "net_thrust_n": net,
        "note": "net negative: constant-area heating decelerates supersonic flow (Rayleigh); "
                "a bare duct carries net drag, thrust needs a nozzle (out of scope)",
    }
    out = os.path.join(HERE, "receipts", "thrust.json")
    with open(out, "w") as handle:
        json.dump(record, handle, indent=2)
        handle.write("\n")
    print(json.dumps(record, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())