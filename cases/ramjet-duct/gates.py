#!/usr/bin/env python3
"""the ramjet-duct gate.

this case is a research receipt for the planar-lane inflow-ghost
energy-coupling defect (PROVENANCE.md): a supersonic-inflow reacting
duct marches without reaching flame temperature, because the species
ghost injects unburned fill while the energy ghost evaluates the
closure at the edge cell's burned composition. the gate re-derives the
cold-burn verdict and the energy-accounting leak from the committed
receipts, and proves its own checks bite by running tampered copies
through the same predicates.

checks on the committed receipts:
- profile integrity: 120 columns, planar (v == 0), x ascending.
- the supersonic inflow survives: mach uniform at 2.761 and > 1.
- the h0 identity holds per row: e_int + p/rho + u^2/2 == h0.
- the composition is fully reacted: y_H2 < 1e-5, y_H2O within 0.5% of
  the stoichiometric product of the case's own fill.
- e_int is negative everywhere: a formation-dominated burned state.
- the cold-burn signature: T within 1215..1225 K across the duct.
- the energy leak: inlet-probe h0 minus the settled col-0 h0 exceeds
  0.9 MJ/kg and at least 0.9x the formation enthalpy of the product.
- the run log's last row records the 8000-step march.
- the expected flame temperature (formation enthalpy over a 600..800
  J/kg/K mixture cv) exceeds 2400 K: the heat would have shown up had
  the ghost carried it.

negative controls (each must fail its predicate on the tampered copy):
- the temperature column replaced by a flame-like 2600 K.
- the inlet-probe h0 collapsed onto the settled col-0 h0 (a healthy
  duct whose heat landed: no leak, so the leak check must not fire).
- e_int flipped positive.
- the last ten profile rows removed.

usage:
    python3 gates.py
"""
import csv
import json
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
RECEIPTS = os.path.join(HERE, "receipts")
PROFILE = os.path.join(RECEIPTS, "profile.csv")
RUNLOG = os.path.join(RECEIPTS, "run-log.csv")
INLET = os.path.join(RECEIPTS, "inlet-probe.json")
CASE = os.path.join(HERE, "case.toml")

M_H2 = 2.016e-3        # kg/mol
M_H2O = 18.015e-3      # kg/mol
DHF_H2O = -1.342e7     # J/kg of H2O, gas-phase formation (NASA-7)
MACH_NOMINAL = 2.761
T_BAND = (1215.0, 1225.0)
FLAME_T_FLOOR = 2400.0
CV_RANGE = (600.0, 800.0)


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
    if spread > 1e-3 or min(ms) <= 1.0:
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


def check_burned(rows, y_h2o_stoich):
    y_h2 = max(col(rows, "y_H2"))
    y_h2o = col(rows, "y_H2O")[0]
    if y_h2 > 1e-5:
        return False, f"y_H2 max {y_h2:.2e} exceeds 1e-5: not fully reacted"
    rel = abs(y_h2o - y_h2o_stoich) / y_h2o_stoich
    if rel > 0.005:
        return False, f"y_H2O {y_h2o:.4f} off stoichiometric {y_h2o_stoich:.4f} by {rel:.2e}"
    return True, f"y_H2 {y_h2:.1e}, y_H2O {y_h2o:.4f} == stoichiometric {y_h2o_stoich:.4f}"


def check_e_int_negative(rows):
    e = col(rows, "e_int_j_per_kg")
    if any(v >= 0 for v in e):
        return False, "e_int non-negative somewhere: not a burned state"
    return True, f"e_int negative everywhere ({min(e):.0f}..{max(e):.0f} J/kg)"


def check_cold_burn(rows):
    ts = col(rows, "T_k")
    lo, hi = min(ts), max(ts)
    if not (T_BAND[0] <= lo and hi <= T_BAND[1]):
        return False, f"T {lo:.1f}..{hi:.1f} K outside {T_BAND}"
    return True, f"T {lo:.1f}..{hi:.1f} K: cold burn, no flame"


def check_energy_leak(rows, inlet):
    h0_probe = float(inlet["h0_j_per_kg"])
    h0_col0 = float(rows[0]["h0_j_per_kg"])
    leak = h0_probe - h0_col0
    y_h2o = col(rows, "y_H2O")[0]
    formation = abs(y_h2o * DHF_H2O)
    if leak < 0.9e6:
        return False, f"leak {leak:.3e} J/kg below 0.9 MJ/kg"
    if leak < 0.9 * formation:
        return False, f"leak {leak:.3e} below 0.9x formation {formation:.3e}"
    return True, f"leak {leak:.3e} J/kg = {leak / formation:.2f}x formation enthalpy {formation:.3e}"


def check_runlog(rows):
    last = rows[-1]
    if last["steps"] != "8000":
        return False, f"last run-log step {last['steps']}, expected 8000"
    if last["t_max_k"] not in ("1219", "1220"):
        return False, f"last run-log t_max_k {last['t_max_k']}, not the cold signature"
    return True, f"8000-step march recorded, t_max_k {last['t_max_k']}"


def check_flame_would_show(rows, inlet):
    """the formation enthalpy over a plausible mixture cv gives a flame
    temperature far above the measured one: had the ghost carried the
    heat, the receipts would show it."""
    y_h2o = col(rows, "y_H2O")[0]
    formation = abs(y_h2o * DHF_H2O)
    t_in = float(inlet["t_k"])
    ests = [t_in + formation / cv for cv in CV_RANGE]
    if min(ests) <= FLAME_T_FLOOR:
        return False, f"expected flame T {min(ests):.0f}..{max(ests):.0f} K not above {FLAME_T_FLOOR:.0f}"
    return True, f"expected flame T {min(ests):.0f}..{max(ests):.0f} K vs measured 1218 K"


def main():
    rows = read_profile()
    runlog = read_runlog()
    inlet = read_inlet()
    y_h2_fill = case_fill_h2()
    y_h2o_stoich = (y_h2_fill / M_H2) * M_H2O

    checks = [
        ("profile integrity", lambda r: check_integrity(r), rows),
        ("supersonic inflow survives", lambda r: check_mach(r), rows),
        ("h0 identity", lambda r: check_h0_identity(r), rows),
        ("fully reacted composition",
         lambda r: check_burned(r, y_h2o_stoich), rows),
        ("e_int negative everywhere", lambda r: check_e_int_negative(r), rows),
        ("cold-burn signature", lambda r: check_cold_burn(r), rows),
        ("energy leak", lambda r: check_energy_leak(r, inlet), rows),
        ("run log records the march", check_runlog, runlog),
        ("flame temperature would have shown",
         lambda r: check_flame_would_show(r, inlet), rows),
    ]

    failures = 0
    for name, pred, data in checks:
        ok, detail = pred(data)
        print(("PASS " if ok else "FAIL ") + f"{name}: {detail}")
        if not ok:
            failures += 1

    # --- negative controls: tampered copies through the same predicates.
    import copy

    def tamper(fn):
        clone = copy.deepcopy(rows)
        fn(clone)
        return clone

    def set_t_column(clone):
        for r in clone:
            r["T_k"] = "2600.0"

    def flip_e_int(clone):
        for r in clone:
            r["e_int_j_per_kg"] = str(abs(float(r["e_int_j_per_kg"])) + 7e5)

    def drop_rows(clone):
        del clone[-10:]

    controls = [
        ("flame-like T column fails the cold-burn check",
         tamper(set_t_column), check_cold_burn),
        ("collapsed inlet h0 (no leak) fails the leak check",
         None, None),
        ("positive e_int fails the burned-state check",
         tamper(flip_e_int), check_e_int_negative),
        ("truncated profile fails the integrity check",
         tamper(drop_rows), check_integrity),
    ]

    # the no-leak control needs its own tampered inlet record: collapse
    # the probe h0 onto the settled col-0 h0 so the leak vanishes. a
    # lower-bound check must not fire when the leak is absent.
    infl_bad = dict(inlet)
    infl_bad["h0_j_per_kg"] = float(rows[0]["h0_j_per_kg"])

    for name, data, pred in controls:
        if pred is None:
            ok, detail = check_energy_leak(rows, infl_bad)
        else:
            ok, detail = pred(data)
        if ok:
            print(f"FAIL control {name}: predicate PASSED on tampered data")
            failures += 1
        else:
            print(f"PASS control {name}: bites ({detail})")

    if failures:
        print(f"{failures} failure(s)")
        sys.exit(1)
    print("ramjet-duct gate: PASS (9 checks, 4 negative controls bite)")
    sys.exit(0)


if __name__ == "__main__":
    main()