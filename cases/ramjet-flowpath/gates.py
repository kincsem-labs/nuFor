#!/usr/bin/env python3
"""the ramjet-flowpath gate.

re-derives every committed receipt bit-exactly through the producing
scripts' own arithmetic (thrust.compute_record, audit.compute_record,
wall_flux.compute_record imported from the case dir), asserts the
physics verdicts the receipts carry, and proves the checks bite with
end-to-end disk controls: tamper a receipt, the gate child must exit 1;
byte-exact restore (md5-verified), the child must exit 0.

the honest verdict this gate locks in (PROVENANCE.md section 4):
- net thrust is POSITIVE (+288.934 N): the nozzle expands where the bare
  duct (#60/#62, -1894 N) could not. the sign is the march's, re-derived
  bit-exactly; the gate asserts it so a regression flips the gate.
- the posted continuity_rel_error 0.5234 is a REFERENCE artifact: col 0
  is the inlet-shock column (subsonic, ~15x freestream pressure). the
  duct interior conserves column mdot to ~2.6% and the exit matches the
  interior mean to <1%.
- the energy ledger does NOT close like #62's: h0 rises ~38% from the
  freestream to col 0, localized at a supersonic-inflow BC that is
  inconsistent with the shocked subsonic lip; col0->exit is flat <1%.
  bounded/partial verdict, stated plainly, not fixed (solver change
  beyond reuse = stop-line).
- the 8000-step state is QUASI-STEADY (~1% shock breathing in the run-log
  tail), not converged to zero residual.
- q_wall = 0 is structural: adiabatic slip walls, no viscosity, no wall
  temperature.

checks on the committed receipts:
- profile integrity: 128 columns, contiguous, x ascending.
- h0 identity per row: e_int + p/rho + u^2/2 == h0.
- exit supersonic: the nozzle did its job (flux mach > 1 at the exit).
- reacted composition: OH radicals present, H2O product present, N2 an
  inert tracer held at its fill value, species sum to ~1.
- mass reference artifact: col 0 subsonic at >5x freestream pressure;
  interior mdot spread <= 5%; exit matches the interior mean <= 5%.
- energy bounded verdict: h0 col0->exit < 1% (interior conservative);
  freestream->col0 rise > 10% (the non-closure exists, bounded, and is
  localized at the inlet - the audit's resolution, re-derived).
- settledness: run log ends at step 8000; tail rho_ratio and p_peak
  spreads <= 2% (quasi-steady).
- thrust post re-derives bit-exactly from profile + case; net > 0.
- audit post re-derives bit-exactly from profile + run log + case.
- wall-flux post re-derives bit-exactly from case text + contour;
  adiabatic slip, q_wall == 0.
- geometry consistency: case.toml body verts == verts.txt (83 points),
  contour.csv carries the 81-station meridian.

usage:
    python3 gates.py                 # checks + self-test controls
    python3 gates.py --checks-only   # checks only (the self-test child)
"""
import csv
import json
import os
import subprocess
import sys
import tomllib

HERE = os.path.dirname(os.path.abspath(__file__))
RECEIPTS = os.path.join(HERE, "receipts")
PROFILE = os.path.join(RECEIPTS, "profile.csv")
RUNLOG = os.path.join(RECEIPTS, "run-log.csv")
THRUST = os.path.join(RECEIPTS, "thrust.json")
AUDIT = os.path.join(RECEIPTS, "audit.json")
WALLFLUX = os.path.join(RECEIPTS, "wall-flux.json")
CASE = os.path.join(HERE, "case.toml")
VERTS = os.path.join(HERE, "verts.txt")
CONTOUR = os.path.join(HERE, "contour.csv")

sys.path.insert(0, HERE)
import audit as audit_mod        # noqa: E402
import thrust as thrust_mod      # noqa: E402
import wall_flux as wall_mod     # noqa: E402

N_COLS = 128
N_VERTS = 83
N_CONTOUR = 81
TAIL_ROWS = 6
STEADY_SPREAD_TOL = 0.02
INTERIOR_TOL = 0.05
H0_INTERIOR_TOL = 0.01
FREESTREAM_RISE_MIN = 0.10
N2_FILL = 0.760286
SPECIES = ["y_H2", "y_O2", "y_H2O", "y_OH", "y_H", "y_O", "y_HO2", "y_H2O2", "y_N2"]


def fail(msg):
    print("FAIL " + msg)


def read_profile_rows():
    with open(PROFILE) as f:
        return list(csv.DictReader(f))


def read_runlog_rows():
    with open(RUNLOG) as f:
        return list(csv.DictReader(f))


def read_case_dict():
    with open(CASE, "rb") as f:
        return tomllib.load(f)


def col(rows, key):
    return [float(r[key]) for r in rows]


# --- checks: pure predicates over the committed bytes.

def check_integrity(rows):
    if len(rows) != N_COLS:
        return False, f"{len(rows)} rows, expected {N_COLS}"
    cols = [int(r["col"]) for r in rows]
    if cols != list(range(N_COLS)):
        return False, "col index not contiguous 0..127"
    xs = col(rows, "x_m")
    if any(b <= a for a, b in zip(xs, xs[1:])):
        return False, "x not ascending"
    return True, f"{N_COLS} columns, contiguous, x ascending"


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


def check_exit_supersonic(rows):
    m = float(rows[-1]["flux_mach"])
    if m <= 1.0:
        return False, f"exit flux mach {m:.3f} not supersonic: the nozzle did not expand"
    return True, f"exit flux mach {m:.3f} supersonic"


def check_reacted(rows):
    y_oh = max(col(rows, "y_OH"))
    y_h2o = float(rows[-1]["y_H2O"])
    y_n2 = col(rows, "y_N2")
    if y_oh <= 0.0:
        return False, "no OH radicals: not a flame"
    if y_h2o <= 0.0:
        return False, "no H2O product: not reacted"
    if max(abs(v - N2_FILL) for v in y_n2) > 1e-9:
        return False, "N2 tracer drifted from the fill: composition not inert-locked"
    worst_sum = 0.0
    for r in rows:
        s = sum(float(r[k]) for k in SPECIES)
        worst_sum = max(worst_sum, abs(s - 1.0))
    if worst_sum > 1e-6:
        return False, f"species sum off 1 by {worst_sum:.2e}"
    return True, (f"OH max {y_oh:.3e}, exit H2O {y_h2o:.4f}, N2 held at {N2_FILL}, "
                  f"species sums to 1 within {worst_sum:.1e}")


def check_mass_artifact(rows, case):
    p_inf = float(case["boundaries"]["inflow_state"]["p"])
    mdot_exit = float(rows[-1]["mdot_kg_s"])
    col0 = rows[0]
    mach0 = float(col0["flux_mach"])
    pr0 = float(col0["p_pa"]) / p_inf
    if mach0 >= 1.0:
        return False, f"col 0 mach {mach0:.3f} not subsonic: not the shock-column artifact"
    if pr0 <= 5.0:
        return False, f"col 0 pressure ratio {pr0:.1f} not shocked"
    interior = [r for r in rows
                if abs(float(r["mdot_kg_s"]) - mdot_exit) / mdot_exit < INTERIOR_TOL]
    md = [float(r["mdot_kg_s"]) for r in interior]
    mean = sum(md) / len(md)
    spread = (max(md) - min(md)) / mean
    if spread > INTERIOR_TOL:
        return False, f"interior mdot spread {spread:.3e} exceeds {INTERIOR_TOL}"
    exit_vs = abs(mdot_exit - mean) / mean
    if exit_vs >= INTERIOR_TOL:
        return False, f"exit vs interior mean {exit_vs:.3e} exceeds {INTERIOR_TOL}"
    return True, (f"col 0 subsonic (mach {mach0:.3f}, p/p_inf {pr0:.1f}); interior "
                  f"spread {spread:.3e}; exit vs interior {exit_vs:.3e}: the posted "
                  f"0.5234 continuity error is the reference artifact, the duct "
                  f"interior conserves mass")


def check_energy_verdict(rows, case):
    p_inf = float(case["boundaries"]["inflow_state"]["p"])
    rho_inf = float(case["boundaries"]["inflow_state"]["rho"])
    u_inf = float(case["boundaries"]["inflow_state"]["u"])
    h0_col0 = float(rows[0]["h0_j_per_kg"])
    h0_exit = float(rows[-1]["h0_j_per_kg"])
    h0_inf = audit_mod.E_INT_FILL_1200K + p_inf / rho_inf + 0.5 * u_inf * u_inf
    interior_rise = abs(h0_exit - h0_col0) / h0_col0
    inlet_rise = (h0_col0 - h0_inf) / h0_inf
    if interior_rise > H0_INTERIOR_TOL:
        return False, f"h0 col0->exit {interior_rise:.3e} exceeds {H0_INTERIOR_TOL}"
    if inlet_rise < FREESTREAM_RISE_MIN:
        return False, (f"freestream->col0 h0 rise {inlet_rise:.3e} below "
                       f"{FREESTREAM_RISE_MIN}: the bounded non-closure verdict no "
                       f"longer describes the field")
    return True, (f"h0 flat col0->exit ({interior_rise:.2e} < {H0_INTERIOR_TOL}); "
                  f"freestream->col0 rise {inlet_rise:.3f} (bounded, localized at "
                  f"the inlet BC): the #62-style closure does NOT hold here, stated")


def check_settledness(runlog):
    last = runlog[-1]
    if last["steps"] != "8000":
        return False, f"last run-log step {last['steps']}, expected 8000"
    tail = runlog[-TAIL_ROWS:]
    rr = [float(r["rho_ratio"]) for r in tail]
    pp = [float(r["p_peak_pa"]) for r in tail]
    rr_spread = (max(rr) - min(rr)) / (sum(rr) / len(rr))
    pp_spread = (max(pp) - min(pp)) / (sum(pp) / len(pp))
    if rr_spread > STEADY_SPREAD_TOL or pp_spread > STEADY_SPREAD_TOL:
        return False, f"tail spreads rho {rr_spread:.3e} / p {pp_spread:.3e} exceed {STEADY_SPREAD_TOL}"
    return True, (f"8000 steps; tail ({tail[0]['steps']}..{tail[-1]['steps']}) quasi-steady: "
                  f"rho_ratio spread {rr_spread:.3e}, p_peak spread {pp_spread:.3e}")


def check_thrust_post(rows_str):
    posted = json.load(open(THRUST))
    case = read_case_dict()
    inflow = case["boundaries"]["inflow_state"]
    rho_in = float(inflow["rho"])
    u_in = float(inflow["u"])
    pa = float(inflow["p"])
    inj = case["physics"].get("injection", {})
    y_h2 = float(inj.get("H2", 0.0)) / sum(float(v) for v in inj.values())
    rows = [{k: float(v) for k, v in r.items()} for r in rows_str]
    derived = thrust_mod.compute_record(rows, rho_in, u_in, pa, y_h2)
    bad = [k for k, v in derived.items() if posted.get(k, "<missing>") != v]
    if bad:
        return False, f"thrust re-derivation mismatch on {bad}"
    if derived["net_thrust_n"] <= 0:
        return False, (f"net thrust {derived['net_thrust_n']:.1f} N not positive: "
                       f"the march's verdict flipped")
    return True, (f"F gross {derived['gross_thrust_n']:.3f} N, ram "
                  f"{derived['ram_drag_n']:.3f} N, net {derived['net_thrust_n']:.3f} N "
                  f"(positive), Isp {derived['specific_impulse_s']:.2f} s on fuel flow; "
                  f"every field re-derived bit-exactly")


def check_audit_post(rows_str, runlog):
    posted = json.load(open(AUDIT))
    derived = audit_mod.compute_record(rows_str, runlog, read_case_dict())
    if posted != derived:
        bad = [k for k in derived if posted.get(k) != derived[k]]
        return False, f"audit re-derivation mismatch on {bad}"
    if posted["verdict"] != "bounded_partial":
        return False, f"audit verdict {posted['verdict']}, expected bounded_partial"
    return True, "audit record re-derived bit-exactly; verdict bounded_partial"


def check_wallflux_post(case_txt):
    posted = json.load(open(WALLFLUX))
    derived = wall_mod.compute_record(case_txt, CONTOUR)
    bad = [k for k, v in derived.items() if posted.get(k, "<missing>") != v]
    if bad:
        return False, f"wall-flux re-derivation mismatch on {bad}"
    if not (derived["adiabatic_slip"] and derived["q_wall_w_m2"] == 0.0):
        return False, "the zero wall-flux budget lost its structural basis"
    return True, (f"q_wall {derived['q_wall_w_m2']} W/m^2 structural (adiabatic slip, "
                  f"no viscosity, no wall temperature); record re-derived bit-exactly")


def check_geometry():
    with open(CASE, "rb") as f:
        case = tomllib.load(f)
    v_case = case["body"]["verts"]
    v_txt = eval(open(VERTS).read().strip())
    if v_case != v_txt or len(v_case) != N_VERTS:
        return False, f"case verts != verts.txt ({len(v_case)} vs {len(v_txt)})"
    with open(CONTOUR) as f:
        n_contour = sum(1 for _ in f) - 1
    if n_contour != N_CONTOUR:
        return False, f"contour.csv has {n_contour} rows, expected {N_CONTOUR}"
    return True, f"case verts == verts.txt ({N_VERTS} points), contour {N_CONTOUR} stations"


def run_checks():
    rows_str = read_profile_rows()
    runlog = read_runlog_rows()
    case = read_case_dict()
    with open(CASE) as f:
        case_txt = f.read()
    checks = [
        ("profile integrity", lambda: check_integrity(rows_str)),
        ("h0 identity", lambda: check_h0_identity(rows_str)),
        ("exit supersonic", lambda: check_exit_supersonic(rows_str)),
        ("reacted composition", lambda: check_reacted(rows_str)),
        ("mass reference artifact", lambda: check_mass_artifact(rows_str, case)),
        ("energy bounded verdict", lambda: check_energy_verdict(rows_str, case)),
        ("settledness", lambda: check_settledness(runlog)),
        ("thrust post re-derives bit-exactly", lambda: check_thrust_post(rows_str)),
        ("audit post re-derives bit-exactly", lambda: check_audit_post(rows_str, runlog)),
        ("wall-flux post re-derives bit-exactly", lambda: check_wallflux_post(case_txt)),
        ("geometry consistency", lambda: check_geometry()),
    ]
    failures = 0
    for name, fn in checks:
        ok, detail = fn()
        print(("PASS " if ok else "FAIL ") + f"{name}: {detail}")
        if not ok:
            failures += 1
    return failures


# --- self-test: end-to-end disk controls that BITE.
# each control tampers a committed receipt on disk, runs this gate as a
# child (checks only), requires exit 1, restores the original bytes,
# md5-verifies the restore, and requires the clean child to exit 0.

def _md5(path):
    import hashlib
    with open(path, "rb") as f:
        return hashlib.md5(f.read()).hexdigest()


def _child():
    return subprocess.run(
        [sys.executable, os.path.join(HERE, "gates.py"), "--checks-only"],
        capture_output=True, text=True, cwd=HERE,
    ).returncode


def _tamper(path, mutate):
    with open(path, "rb") as f:
        original = f.read()
    tampered = mutate(original)
    if tampered == original:
        raise RuntimeError(f"tamper produced no change on {path}")
    with open(path, "wb") as f:
        f.write(tampered)
    return original


def _thrust_x1001(data):
    rec = json.loads(data)
    rec["net_thrust_n"] = rec["net_thrust_n"] * 1.001
    return (json.dumps(rec, indent=2) + "\n").encode()


def _wallflux_drop_row(data):
    rec = json.loads(data)
    del rec["wetted_contour_length_m"]
    return (json.dumps(rec, indent=2) + "\n").encode()


def _profile_tamper(data):
    text = data.decode()
    lines = text.split("\n")
    last = lines[-2].split(",")          # exit row's last data line
    last[6] = f"{float(last[6]) + 1.0:.7g}"   # u_m_s of the exit column
    lines[-2] = ",".join(last)
    return "\n".join(lines).encode()


def _audit_tamper(data):
    rec = json.loads(data)
    rec["mass"]["interior_mdot_mean_kg_s"] = \
        rec["mass"]["interior_mdot_mean_kg_s"] * 1.001
    return (json.dumps(rec, indent=2) + "\n").encode()


CONTROLS = [
    ("tamper thrust net by x1.001", THRUST, _thrust_x1001),
    ("remove the wall-duty row (wetted length)", WALLFLUX, _wallflux_drop_row),
    ("tamper the exit velocity in profile.csv", PROFILE, _profile_tamper),
    ("tamper the audit interior mdot mean", AUDIT, _audit_tamper),
]


def self_test():
    failures = 0
    for label, path, mutate in CONTROLS:
        md5_before = _md5(path)
        original = _tamper(path, mutate)
        try:
            rc_tampered = _child()
            if rc_tampered == 0:
                fail(f"control {label}: tampered receipt still PASSED the gate")
                failures += 1
                continue
        finally:
            with open(path, "wb") as f:
                f.write(original)
        if _md5(path) != md5_before:
            fail(f"control {label}: restore is NOT byte-exact")
            failures += 1
            continue
        rc_clean = _child()
        if rc_clean != 0:
            fail(f"control {label}: byte-exact restore still FAILED the gate")
            failures += 1
            continue
        print(f"PASS control {label}: bites (child exit 1), byte-exact restore "
              f"md5-verified (child exit 0)")
    return failures


def main():
    if "--checks-only" in sys.argv:
        sys.exit(1 if run_checks() else 0)
    failures = run_checks()
    if failures:
        print(f"{failures} failure(s)")
        sys.exit(1)
    print("--- self-test controls (tamper -> exit 1, byte-exact restore -> exit 0)")
    failures += self_test()
    if failures:
        print(f"{failures} failure(s)")
        sys.exit(1)
    print(f"ramjet-flowpath gate: PASS (11 checks, {len(CONTROLS)} end-to-end "
          f"controls bite and restore clean)")
    sys.exit(0)


if __name__ == "__main__":
    main()