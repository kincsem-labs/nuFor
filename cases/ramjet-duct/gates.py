#!/usr/bin/env python3
"""the ramjet-duct gate (post-fix: the heated state).

this case was the red anchor for the planar-lane inflow-ghost
energy-coupling defect (PROVENANCE.md section 4): the species ghost
injected unburned fill while the energy ghost evaluated the closure at
the edge cell's burned composition, so the duct cold-burned at 1218 K
and the energy ledger leaked 1.32x the product formation enthalpy. the
defect is fixed (the SupersonicInflow + Combustion energy-ghost arm now
evaluates the closure at the inflow FILL, the reservoir-lane pattern),
and this gate re-derives the HEATED state from the re-marched receipts:
the duct settles at 2166 K with a positive internal energy and a ledger
that closes to 2.8e-5 relative. the gate also re-derives the two rung-2
posts (thrust, wall heat flux) bit-exactly and proves its own checks
bite by running tampered copies through the same predicates.

the red->green transition is the point of the gate: the cold-burn
signature (T 1215..1225 K, negative e_int, a 1.375e6 J/kg leak) is
exactly what the negative controls reconstruct, and each must fail the
corresponding heated-state predicate. a duct that drained cold would
fail this gate.

checks on the committed receipts:
- profile integrity: 120 columns, planar (v == 0), x ascending.
- the supersonic inflow survives: mach uniform and > 1 (the heated duct
  runs mach ~2.10; Rayleigh heating decelerates it from the 2.761 design).
- the h0 identity holds per row: e_int + p/rho + u^2/2 == h0.
- the composition is reacted: y_H2 < 1e-3, y_H2O >= 0.9x the stoichiometric
  product of the fill (dissociation-aware: at 2166 K some H2O dissociates
  to OH/O/H), and y_OH > 0 (radicals: a flame signature, absent in the
  cold burn).
- e_int is positive everywhere: a sensible-heat-dominated heated state
  (the cold burn's e_int was negative, formation-dominated).
- the heated signature: T within 2100..2250 K across the duct. the cold
  burn sat at 1215..1225 K; the heat landed.
- the energy ledger closes: inlet h0 vs settled col-0 h0 within 1e-3
  relative. the cold duct leaked 1.375e6 J/kg (1.32x formation); the
  heated duct conserves stagnation enthalpy (adiabatic walls, no work).
- the heat landed where the chemistry says: the implied cv (formation
  enthalpy over the temperature rise) sits in 700..1600 J/kg/K, the
  range of a hot burned H2/air mixture (the measured ~1038). the cold-
  mixture cv assumption (600..800) that gave the red anchor's 2506..2942 K
  flame bound is NOT what a 2166 K burned gas carries.
- the run log records the 8000-step heated march (t_max_k 2166).
- the thrust post re-derives bit-exactly from the committed profile:
  mdot, gross/ram/net momentum thrust. the net is honestly NEGATIVE
  (Rayleigh: constant-area heating decelerates supersonic flow, so
  ve < vin and a bare duct carries net drag); Cf and Isp are not posted
  (no throat, no ambient).
- the wall-flux post re-derives bit-exactly: adiabatic slip walls (no
  wall_temperature, no viscosity) give q_wall = 0, and the closing
  ledger corroborates it independently.

negative controls (each must fail its predicate on the tampered copy):
- the temperature column replaced by the cold-burn 1218 K signature.
- e_int flipped negative (the red burned-state signature).
- the settled col-0 h0 dropped by the red leak (1.375e6 J/kg): the
  ledger-closure check must bite (the red defect, reconstructed).
- the last ten profile rows removed.
- the exit velocity tampered: the thrust re-derivation must mismatch.
- a wall temperature set in the case text: the adiabatic wall predicate
  must fail.

usage:
    python3 gates.py
"""
import copy
import csv
import json
import os
import re
import sys
import tomllib

HERE = os.path.dirname(os.path.abspath(__file__))
RECEIPTS = os.path.join(HERE, "receipts")
PROFILE = os.path.join(RECEIPTS, "profile.csv")
RUNLOG = os.path.join(RECEIPTS, "run-log.csv")
INLET = os.path.join(RECEIPTS, "inlet-probe.json")
THRUST = os.path.join(RECEIPTS, "thrust.json")
WALLFLUX = os.path.join(RECEIPTS, "wall-flux.json")
CASE = os.path.join(HERE, "case.toml")

M_H2 = 2.016e-3        # kg/mol
M_H2O = 18.015e-3      # kg/mol
DHF_H2O = -1.342e7     # J/kg of H2O, gas-phase formation (NASA-7)
T_HEAT_BAND = (2100.0, 2250.0)   # the heated duct; the cold burn was 1215..1225
LEDGER_REL_TOL = 1e-3            # stagnation enthalpy must close this tight
CV_RANGE = (700.0, 1600.0)       # a hot burned H2/air mixture's cv, J/kg/K
Y_H2_MAX = 1e-3                  # mostly reacted (dissociation-aware)
Y_H2O_FRAC = 0.9                 # >= 0.9x stoichiometric (dissociation-aware)
MACH_SPREAD_TOL = 5e-3           # the heated duct carries a small axial gradient


def fail(msg):
    print("FAIL " + msg)
    sys.exit(1)


def read_profile():
    if not os.path.exists(PROFILE):
        fail("no receipts/profile.csv")
    with open(PROFILE) as f:
        return list(csv.DictReader(f))


def read_runlog():
    if not os.path.exists(RUNLOG):
        fail("no receipts/run-log.csv")
    with open(RUNLOG) as f:
        return list(csv.DictReader(f))


def read_inlet():
    if not os.path.exists(INLET):
        fail("no receipts/inlet-probe.json")
    with open(INLET) as f:
        return json.load(f)


def read_thrust():
    if not os.path.exists(THRUST):
        fail("no receipts/thrust.json: run thrust.py")
    with open(THRUST) as f:
        return json.load(f)


def read_wallflux():
    if not os.path.exists(WALLFLUX):
        fail("no receipts/wall-flux.json: run wall_flux.py")
    with open(WALLFLUX) as f:
        return json.load(f)


def case_fill_h2():
    with open(CASE) as f:
        text = f.read()
    m = re.search(r"^H2\s*=\s*([0-9.eE+-]+)", text, re.M)
    if m is None:
        fail("case.toml carries no [physics.injection] H2 mass fraction")
        raise SystemExit(1)
    return float(m.group(1))


def col(rows, key):
    return [float(r[key]) for r in rows]


# --- predicates: pure functions of the data, so the negative controls
# --- run the same code paths on tampered copies.

def check_integrity(rows):
    if len(rows) != 120:
        return False, f"{len(rows)} rows, expected 120"
    xs = col(rows, "x_m")
    if any(b <= a for a, b in zip(xs, xs[1:])):
        return False, "x not ascending"
    if max(abs(v) for v in col(rows, "v_m_s")) != 0.0:
        return False, "nonzero v: not planar"
    return True, "120 columns, planar, x ascending"


def check_mach(rows):
    ms = col(rows, "mach")
    spread = max(ms) - min(ms)
    if spread > MACH_SPREAD_TOL or min(ms) <= 1.0:
        return False, f"mach spread {spread:.2e}, min {min(ms):.3f}"
    return True, f"mach uniform at {ms[0]:.3f}, supersonic"


def check_h0_identity(rows):
    worst = 0.0
    for r in rows:
        e = float(r["e_int_j_per_kg"])
        rec = e + float(r["p_pa"]) / float(r["rho_kg_m3"]) \
            + 0.5 * float(r["u_m_s"]) ** 2
        h0 = float(r["h0_j_per_kg"])
        worst = max(worst, abs(rec - h0) / abs(h0))
    if worst > 1e-6:
        return False, f"h0 identity worst rel error {worst:.2e}"
    return True, f"h0 identity exact (worst {worst:.1e})"


def check_reacted(rows, y_h2o_stoich):
    y_h2 = max(col(rows, "y_H2"))
    y_h2o = col(rows, "y_H2O")[0]
    y_oh = col(rows, "y_OH")[0]
    if y_h2 > Y_H2_MAX:
        return False, f"y_H2 max {y_h2:.2e} exceeds {Y_H2_MAX:.0e}: not reacted"
    if y_h2o < Y_H2O_FRAC * y_h2o_stoich:
        return False, (f"y_H2O {y_h2o:.4f} below {Y_H2O_FRAC}x stoichiometric "
                       f"{y_h2o_stoich:.4f}")
    if y_oh <= 0.0:
        return False, "no OH radicals: not a flame"
    return True, (f"y_H2 {y_h2:.1e}, y_H2O {y_h2o:.4f} (>= {Y_H2O_FRAC}x stoich "
                  f"{y_h2o_stoich:.4f}, dissociation-aware), y_OH {y_oh:.1e} radicals")


def check_e_int_positive(rows):
    e = col(rows, "e_int_j_per_kg")
    if any(v <= 0 for v in e):
        return False, "e_int non-positive somewhere: not a heated state"
    return True, f"e_int positive everywhere ({min(e):.0f}..{max(e):.0f} J/kg)"


def check_heated(rows):
    ts = col(rows, "T_k")
    lo, hi = min(ts), max(ts)
    if not (T_HEAT_BAND[0] <= lo and hi <= T_HEAT_BAND[1]):
        return False, f"T {lo:.1f}..{hi:.1f} K outside {T_HEAT_BAND}"
    return True, f"T {lo:.1f}..{hi:.1f} K: heated, the heat landed"


def check_ledger_closes(rows, inlet):
    h0_in = float(inlet["h0_j_per_kg"])
    h0_out = float(rows[0]["h0_j_per_kg"])
    rel = abs(h0_out - h0_in) / abs(h0_in)
    if rel > LEDGER_REL_TOL:
        return False, f"ledger rel closure {rel:.2e} exceeds {LEDGER_REL_TOL:.0e}"
    return True, f"ledger closes to {rel:.2e} relative (the cold duct leaked 1.32x formation)"


def check_heat_landed(rows, inlet):
    """the formation enthalpy over the temperature rise gives a cv a hot
    burned mixture actually carries: the heat landed where chemistry says."""
    y_h2o = float(rows[0]["y_H2O"])
    formation = abs(y_h2o * DHF_H2O)
    t_in = float(inlet["t_k"])
    t_set = float(rows[0]["T_k"])
    dt = t_set - t_in
    if dt <= 0:
        return False, f"no temperature rise: {t_set:.0f} vs inlet {t_in:.0f} K"
    cv = formation / dt
    if not (CV_RANGE[0] <= cv <= CV_RANGE[1]):
        return False, f"implied cv {cv:.0f} J/kg/K outside {CV_RANGE}"
    return True, f"implied cv {cv:.0f} J/kg/K in {CV_RANGE} (hot burned mixture)"


def check_runlog(rows):
    last = rows[-1]
    if last["steps"] != "8000":
        return False, f"last run-log step {last['steps']}, expected 8000"
    if last["t_max_k"] != "2166":
        return False, f"last run-log t_max_k {last['t_max_k']}, not the heated signature"
    return True, f"8000-step heated march recorded, t_max_k {last['t_max_k']}"


def check_thrust_post(rows):
    """recompute the thrust post from the committed profile + case alone."""
    posted = read_thrust()
    with open(CASE, "rb") as handle:
        case = tomllib.load(handle)
    rho_in = float(case["boundaries"]["inflow_state"]["rho"])
    u_in = float(case["boundaries"]["inflow_state"]["u"])
    height = case["mesh"]["y1"] - case["mesh"]["y0"]
    area = height * 1.0
    exitp = rows[-1]
    ve = float(exitp["u_m_s"])
    rho_e = float(exitp["rho_kg_m3"])
    mdot = rho_in * u_in * area
    mdot_exit = rho_e * ve * area
    gross = mdot * ve
    ram = mdot * u_in
    net = gross - ram
    cont = abs(mdot_exit - mdot) / mdot
    fields = {
        "duct_height_m": height, "flow_area_m2": area,
        "inlet_rho_kg_m3": rho_in, "inlet_u_m_s": u_in,
        "exit_rho_kg_m3": rho_e, "exit_u_m_s": ve, "exit_col": int(exitp["col"]),
        "mass_flow_kg_s": mdot, "mass_flow_exit_check_kg_s": mdot_exit,
        "continuity_rel_error": cont, "gross_thrust_n": gross,
        "ram_drag_n": ram, "net_thrust_n": net,
    }
    bad = [k for k, v in fields.items() if posted[k] != v]
    if bad:
        return False, f"thrust re-derivation mismatch on {bad}"
    if net >= 0:
        return False, f"net thrust {net:.1f} N not negative: a bare duct must carry drag"
    return True, (f"F {gross:.0f} N gross, {ram:.0f} N ram, {net:.1f} N net "
                  f"(negative: Rayleigh drag); every field re-derived exactly")


def check_wall_flux_post(case_txt, rows, inlet):
    """recompute the wall-flux post from the case keys + ledger alone."""
    posted = read_wallflux()
    walls = re.findall(r'^(?:bottom|top)\s*=\s*"(\w+)"', case_txt, re.M)
    has_wall_t = re.search(r"^wall_temperature\s*=", case_txt, re.M) is not None
    has_mu = re.search(r"^mu\s*=", case_txt, re.M) is not None
    adiabatic = (not has_wall_t) and (not has_mu) and all(w == "slip_wall" for w in walls)
    q_wall = 0.0 if adiabatic else None
    heat_leak = 0.0 if adiabatic else None
    h0_in = float(inlet["h0_j_per_kg"])
    h0_out = float(rows[0]["h0_j_per_kg"])
    rel = abs(h0_out - h0_in) / abs(h0_in)
    corroborated = rel < LEDGER_REL_TOL
    fields = {
        "walls": walls, "adiabatic_slip": adiabatic,
        "wall_temperature_set": has_wall_t, "viscosity_set": has_mu,
        "q_wall_w_m2": q_wall, "heat_leak_w": heat_leak,
        "h0_inlet_j_per_kg": h0_in, "h0_settled_col0_j_per_kg": h0_out,
        "ledger_rel_closure": rel, "ledger_rel_tolerance": LEDGER_REL_TOL,
        "ledger_corroborates_zero": corroborated,
    }
    bad = [k for k, v in fields.items() if posted[k] != v]
    if bad:
        return False, f"wall-flux re-derivation mismatch on {bad}"
    if not (adiabatic and corroborated):
        return False, "the zero wall-flux budget is not corroborated"
    return True, (f"q_wall {q_wall} W/m^2 (adiabatic slip); ledger closes to "
                  f"{rel:.2e}, corroborating no lateral loss")


def main():
    rows = read_profile()
    runlog = read_runlog()
    inlet = read_inlet()
    with open(CASE) as f:
        case_txt = f.read()
    y_h2_fill = case_fill_h2()
    y_h2o_stoich = (y_h2_fill / M_H2) * M_H2O

    checks = [
        ("profile integrity", lambda: check_integrity(rows)),
        ("supersonic inflow survives", lambda: check_mach(rows)),
        ("h0 identity", lambda: check_h0_identity(rows)),
        ("reacted composition", lambda: check_reacted(rows, y_h2o_stoich)),
        ("e_int positive everywhere", lambda: check_e_int_positive(rows)),
        ("heated signature", lambda: check_heated(rows)),
        ("energy ledger closes", lambda: check_ledger_closes(rows, inlet)),
        ("heat landed (implied cv)", lambda: check_heat_landed(rows, inlet)),
        ("run log records the heated march", lambda: check_runlog(runlog)),
        ("thrust post re-derives bit-exactly", lambda: check_thrust_post(rows)),
        ("wall-flux post re-derives bit-exactly",
         lambda: check_wall_flux_post(case_txt, rows, inlet)),
    ]

    failures = 0
    for name, fn in checks:
        ok, detail = fn()
        print(("PASS " if ok else "FAIL ") + f"{name}: {detail}")
        if not ok:
            failures += 1

    # informational: the red->green transition this gate proves.
    t = col(rows, "T_k")
    e = col(rows, "e_int_j_per_kg")
    h0_in = float(inlet["h0_j_per_kg"])
    rel = abs(float(rows[0]["h0_j_per_kg"]) - h0_in) / abs(h0_in)
    print(f"red anchor: T 1218 K, e_int -3.27e5, leak 1.375e6 J/kg (1.32x formation)")
    print(f"green:      T {min(t):.0f}..{max(t):.0f} K, e_int {min(e):+.0f}, "
          f"ledger closes {rel:.1e} relative")

    # --- negative controls: tampered copies through the same predicates.
    controls = []

    def c_cold_t():
        clone = copy.deepcopy(rows)
        for r in clone:
            r["T_k"] = "1218.5"
        return check_heated(clone)
    controls.append(("cold-burn T column fails the heated check", c_cold_t))

    def c_neg_eint():
        clone = copy.deepcopy(rows)
        for r in clone:
            r["e_int_j_per_kg"] = str(-abs(float(r["e_int_j_per_kg"])) - 7e5)
        return check_e_int_positive(clone)
    controls.append(("negative e_int (red burned-state) fails the heated check",
                     c_neg_eint))

    def c_red_leak():
        clone = copy.deepcopy(rows)
        h0 = float(clone[0]["h0_j_per_kg"]) - 1.375e6
        clone[0]["h0_j_per_kg"] = repr(h0)
        return check_ledger_closes(clone, inlet)
    controls.append(("the red leak (settled h0 dropped 1.375e6) fails the ledger check",
                     c_red_leak))

    def c_trunc():
        clone = copy.deepcopy(rows)
        del clone[-10:]
        return check_integrity(clone)
    controls.append(("truncated profile fails the integrity check", c_trunc))

    def c_thrust():
        clone = copy.deepcopy(rows)
        clone[-1]["u_m_s"] = repr(float(clone[-1]["u_m_s"]) + 1.0)
        return check_thrust_post(clone)
    controls.append(("tampered exit velocity fails the thrust re-derivation",
                     c_thrust))

    def c_wall():
        bad = case_txt.replace("[physics]", "[physics]\nwall_temperature = 300.0", 1)
        return check_wall_flux_post(bad, rows, inlet)
    controls.append(("a set wall temperature fails the adiabatic predicate",
                     c_wall))

    for name, fn in controls:
        ok, detail = fn()
        if ok:
            print(f"FAIL control {name}: predicate PASSED on tampered data")
            failures += 1
        else:
            print(f"PASS control {name}: bites ({detail})")

    if failures:
        print(f"{failures} failure(s)")
        sys.exit(1)
    print(f"ramjet-duct gate: PASS ({len(checks)} checks, "
          f"{len(controls)} negative controls bite)")
    sys.exit(0)


if __name__ == "__main__":
    main()