#!/usr/bin/env python3
"""derive the high-Re band comparison from the distilled march receipts.

reads data/<arm>/sim_*.csv (distilled from the archived bridge marches by
scripts/distill_march.py) and, READ-ONLY, the frozen receipts of the
neighboring uplus-validation case (baseline-mu profiles and grid, needed
for the feasibility envelope), then writes tables/*.csv (or --outdir).
pure stdlib, offline, deterministic: fixed float format, fixed row order,
byte-identical reruns.

OUTCOME OF THIS CASE (honest partial, see PROVENANCE.md): no bridge arm
reached an admissible settled state. The commissioned comparison therefore
has NO valid sim-vs-Smith cf cells, and none are invented here. What ships
instead:

1. band_comparison.csv - one row per (attempted factor, station) carrying
   the attempt's measured terminal state at its last banked dump (t, cf,
   corrected-trapezoid Re_theta, max u / U_inf, band score, alternation),
   the admissibility verdict under the #37 overshoot clause, and the
   Smith-column status. cf_sim is reported as MEASURED-THEN-VOID: the
   number exists in the receipt but rides an inadmissible column, so the
   rel_err cell stays empty; a void column never earns an error percent.
   in_band_corrected is asserted from the geometry of the attempt alone
   (factor and station), never from a dead column's thickness.

2. crossing_envelope.csv - the mu-factor window in which a station COULD
   cross into the staged Smith span [4601, 13189], derived from the frozen
   baseline corrected thicknesses (trapezoid rule replicated from
   ../uplus-cf-diagnosis/scripts/derive_cf_diagnosis.py, whose #37
   certification is the authority for the corrected basis; cited, not
   imported) under the turbulent thickness-scaling bracket
   Re_theta(S) ~= Re_theta(1) * S^-p, p in {0.8, 0.857} (theta ~ nu^(2/7)..
   nu^(3/7) family). The measured dead points bound the window from below.

3. runs_inventory.csv - the pilot/march CPU ledger: factor, kind, steps,
   wall seconds, core-hours, terminal state. Budget accounting lives here
   in machine-readable form beside the prose in PROVENANCE.md.

admissibility follows the #37 overshoot clause: max(u) <= 1.02 U_inf. the
theta<0 marker is NOT used as a discriminator (#37 finding f:
scheme-dependent on oscillating columns).

Smith reference handling, per the case brief: source-provided Cf headers
parsed verbatim from the frozen .UMN files (Clauser chart k=0.41 C=5.2 per
the sibling provenance note); linear interpolation in Re_theta between
bracketing files; NO extrapolation outside [4601, 13189]; the 4980/4981
near-coincident ports both stay in the table.
"""

import argparse
import csv
import math
import os

HERE = os.path.dirname(os.path.abspath(__file__))
CASE = os.path.dirname(HERE)
DATA = os.path.join(CASE, "data")
TABLES = os.path.join(CASE, "tables")
SIBLING_DATA = os.path.normpath(os.path.join(CASE, "..", "uplus-validation", "data"))
SMITH_DIR = SIBLING_DATA

# ---------------------------------------------------------------- constants
MU_BASE = 4.8e-7  # canonical study fluid (sa_uplus_probe.rs MU_BASE)
RHO = 1.0
UINF = 0.2
X_LE = -0.2  # virtual leading edge of the seeded blasius inflow (unchanged)
UMAX_VALID = 1.02  # #37 admissibility clause
SPAN_LO, SPAN_HI = 4601.0, 13189.0  # staged Smith span, from the headers
P_BRACKET = (0.8, 0.857)  # turbulent thickness-scaling bracket for S^-p
ATTEMPTS = ("on-010", "on-025")  # distilled arm dirs (both filtered arms)


def fmt(x):
    return f"{x:.9e}"


def read_csv(name, directory):
    with open(os.path.join(directory, name), newline="") as f:
        return list(csv.DictReader(f))


# ------------------------------------------------------- quadrature (cited)
def theta_published(col, ys):
    """verbatim replica of cases/uplus-validation/analyze.py
    integrate_thicknesses (right-endpoint-only sum; certified -52..-54%
    low by #37). returns (dstar, theta)."""
    yy = [0.0] + list(ys)
    uu = [0.0] + list(col)
    dstar = 0.0
    theta = 0.0
    for i in range(len(yy) - 1):
        dy = yy[i + 1] - yy[i]
        f = uu[i + 1] / UINF
        dstar += 0.5 * (1.0 - f) * dy
        theta += 0.5 * f * (1.0 - f) * dy
    return dstar, theta


def theta_trapezoid(col, ys, nu):
    """true trapezoid with the wall point prepended (endpoint mean); the
    documented method the published rule claims to implement."""
    yy = [0.0] + list(ys)
    uu = [0.0] + list(col)
    dstar = 0.0
    theta = 0.0
    for i in range(len(yy) - 1):
        dy = yy[i + 1] - yy[i]
        fa = uu[i] / UINF
        fb = uu[i + 1] / UINF
        dstar += 0.5 * ((1.0 - fa) + (1.0 - fb)) * dy
        theta += 0.5 * (fa * (1.0 - fa) + fb * (1.0 - fb)) * dy
    return dstar, theta


# ------------------------------------------------------------ smith parsing
def parse_smith_header(path):
    """one frozen .UMN survey file -> (re_theta, cf_source), verbatim."""
    re_theta = cf_src = None
    with open(path) as f:
        for line in f:
            if line.startswith("Retheta"):
                re_theta = float(line.split("=", 1)[1])
            elif line.startswith("Cf"):
                cf_src = float(line.split("=", 1)[1])
            if re_theta is not None and cf_src is not None:
                break
    if re_theta is None or cf_src is None:
        raise ValueError(f"{path}: missing header fields")
    return re_theta, cf_src


def smith_table():
    """all staged smith files -> sorted [(re_theta, cf, filename)]."""
    rows = []
    for name in sorted(os.listdir(SMITH_DIR)):
        if not name.startswith("smith_") or not name.endswith(".UMN"):
            continue
        re_theta, cf = parse_smith_header(os.path.join(SMITH_DIR, name))
        rows.append((re_theta, cf, name))
    rows.sort(key=lambda r: r[0])
    return rows


# ------------------------------------------------------------------ derive
def baseline_corrected_thetas():
    """corrected-trapezoid theta per station from the FROZEN baseline-mu
    filtered-arm receipts (read-only sibling), plus their Re_theta at the
    canonical fluid. anchors for the feasibility envelope AND for the
    in-band prediction of each attempted factor: a void column's own
    thickness never earns a band statement."""
    grid = read_csv("grid_wallnormals.csv", SIBLING_DATA)
    ys = [float(r["y_center"]) for r in grid]
    profiles = read_csv("sim_profiles_t6.csv", SIBLING_DATA)
    prof = {}
    for r in profiles:
        if r["arm"] != "on":
            continue
        prof.setdefault(float(r["x"]), []).append((int(r["j"]), float(r["u"])))
    out = []
    nu0 = MU_BASE / RHO
    for x in sorted(prof):
        pts = sorted(prof[x])
        col = [u for _, u in pts]
        _ds, th = theta_trapezoid(col, ys, nu0)
        out.append(
            {
                "x": fmt(x),
                "theta_corrected": fmt(th),
                "re_theta_corrected": fmt(RHO * UINF * th / nu0),
            }
        )
    return out


def predicted_retheta_range(re0_baseline, fac):
    """(lo, hi) predicted corrected Re_theta at factor fac under the
    turbulent thickness-scaling bracket Re_theta ~ Re_theta(1) * S^-p."""
    return tuple(re0_baseline * fac**-p for p in P_BRACKET)


def derive():
    table_sm = smith_table()
    base = baseline_corrected_thetas()

    # ---- band_comparison: measured-then-void rows per attempt/station ----
    rows = []
    for arm in ATTEMPTS:
        fac = {"on-010": 0.10, "on-025": 0.25}[arm]
        nu = MU_BASE * fac / RHO
        stations = read_csv("sim_stations_final.csv", os.path.join(DATA, arm))
        summ = read_csv("sim_dumps_summary.csv", os.path.join(DATA, arm))
        grid = read_csv("grid_wallnormals.csv", os.path.join(DATA, arm))
        ys = [float(r["y_center"]) for r in grid]
        profiles = read_csv("sim_profiles_final.csv", os.path.join(DATA, arm))
        prof = {}
        for r in profiles:
            prof.setdefault(float(r["x"]), []).append((int(r["j"]), float(r["u"])))
        # worst admissibility breach across ALL banked dumps of this attempt
        worst_umax = 0.0
        worst_at = ""
        for r in summ:
            v = float(r["umax_over_uinf"])
            if v > worst_umax:
                worst_umax = v
                worst_at = r["t"]
        base_by_x = {b["x"]: float(b["re_theta_corrected"]) for b in base}
        for st in stations:
            x = float(st["x"])
            xs_key = fmt(x)
            # first-cell y+ in this attempt's own wall units (the brief's
            # soft ceiling is ~7). reported only when u_star survived off
            # the solver floor (1e-15); a collapsed field has no meaningful
            # wall units, so the cell stays blank rather than lie.
            u_star = float(st["u_star"])
            viable_u = u_star > 1e-14
            yplus_first = ys[0] * u_star / nu if viable_u else None
            col = [u for _, u in sorted(prof[x])]
            _ds_p, th_p = theta_published(col, ys)
            _ds_t, th_t = theta_trapezoid(col, ys, nu)
            re_p = RHO * UINF * th_p / nu
            re_t = RHO * UINF * th_t / nu
            umax = max(col) / UINF
            f_edge = col[-1] / UINF
            admissible = int(umax <= UMAX_VALID and float(st["cf"]) > 0.0)
            last_t = float(st["t"])
            # in-band prediction rides the FROZEN baseline corrected
            # Re_theta scaled by S^-p over the turbulent bracket; a void
            # column's own thickness never earns a band statement.
            re0 = base_by_x.get(xs_key)
            if re0 is None:
                pred_lo = pred_hi = float("nan")
                pred_in = ""
            else:
                p_hi, p_lo = predicted_retheta_range(re0, fac)
                pred_lo, pred_hi = min(p_hi, p_lo), max(p_hi, p_lo)
                pred_in = int(SPAN_LO <= pred_lo and pred_hi <= SPAN_HI)
            rows.append(
                {
                    "attempt": arm,
                    "mu_factor": fmt(fac),
                    "x": fmt(x),
                    "t_last_dump": fmt(last_t),
                    "steps_note": "see runs_inventory.csv",
                    "cf_sim_measured_then_void": fmt(float(st["cf"])),
                    "band_score_void": fmt(float(st["u_score_band"])),
                    "alternation_void": fmt(float(st["u_alternation"])),
                    "re_theta_published_void": fmt(re_p),
                    "re_theta_corrected_trapz_void": fmt(re_t),
                    "max_u_over_uinf_void": fmt(umax),
                    "f_edge_void": fmt(f_edge),
                    "yplus_first_cell": fmt(yplus_first) if yplus_first is not None else "",
                    "yplus_le_7_flag": (
                        int(yplus_first <= 7.0) if yplus_first is not None else ""
                    ),
                    "admissible": admissible,
                    "worst_umax_all_dumps": fmt(worst_umax),
                    "worst_umax_t": fmt(float(worst_at)) if worst_at else "",
                    "pred_retheta_bracket": (
                        f"{pred_lo:.1f}-{pred_hi:.1f}" if re0 is not None else ""
                    ),
                    "pred_in_band": pred_in,
                    "smith_cf_interp": "",
                    "rel_err_pct": "",
                    "status": "void: inadmissible column, no error percent earned",
                }
            )

    # ---- crossing_envelope: factor window per station ----
    env_rows = []
    for b in base:
        re0 = float(b["re_theta_corrected"])
        for p in P_BRACKET:
            s_req = (re0 / SPAN_LO) ** (1.0 / p)
            env_rows.append(
                {
                    "x": b["x"],
                    "re_theta_baseline_corrected": b["re_theta_corrected"],
                    "scaling_p": fmt(p),
                    "mu_factor_needed_for_span_low": fmt(s_req),
                    "below_measured_dead_0_25": int(s_req < 0.25),
                    "note": "window bounded below by measured saturation at 0.25",
                }
            )

    # ---- runs_inventory: CPU ledger (numbers transcribed from the run
    # archives' own telemetry: T0/T1 epochs, ps TIME at kill, ckpt headers;
    # sources listed per row) ----
    inv = [
        # kind, factor, threads, steps, wall_s, core_h, terminal, source
        # core_hours column: MEASURED ps-TIME basis where the archive kept
        # a kill-time reading (arms), else wall*threads/3600 upper bound
        # (benches/pilots, labelled EST in source text).
        ("bench", 1.0, 4, 3000, 27.92, None, "clean (rate probe)", "stdout BENCH line; core_h EST upper bound"),
        ("bench", 0.25, 4, 3000, 31.85, None, "clean (rate probe)", "stdout BENCH line; core_h EST upper bound"),
        ("bench", 0.16, 4, 3000, 36.16, None, "clean (rate probe)", "stdout BENCH line; core_h EST upper bound"),
        ("bench", 0.14, 4, 3000, 30.82, None, "clean (rate probe)", "stdout BENCH line; core_h EST upper bound"),
        ("pilot-march", 0.25, 4, 4452, 57.0, None, "clean to t=0.05 (dt calibration)", "pilot-a-025 T0/T1; core_h EST upper bound"),
        ("pilot-bench-50k", 0.10, 4, 50000, 481.25, None, "clean (rate probe)", "pilot-b-010 stdout BENCH line; core_h EST upper bound"),
        ("arm-on-010", 0.10, 4, 177871, 1725.0, 45.87, "DIVERGED: cf<0 all stations, u_star floored 1e-15 at t=1.0; umax/U 3.47-4.70 at t=0.5", "ckpt header + ps TIME 45:52 at kill + T0 epoch + probe.jsonl"),
        ("arm-on-025", 0.25, 4, 93758, 1068.0, 29.58, "PARITY-SATURATED: band 0.536 at t=0.5 (umax/U 1.287 inadmissible), 1.03 at t=1.0 despite UP_PFILT=even_odd", "ckpt header + ps TIME 29:35 at kill + T0 epoch + probe.jsonl"),
    ]
    inv_rows = []
    for kind, fac, thr, steps, wall_s, cpu_min, terminal, src in inv:
        core_h = cpu_min / 60.0 if cpu_min is not None else wall_s * thr / 3600.0
        inv_rows.append(
            {
                "run": kind,
                "mu_factor": fmt(fac),
                "threads": thr,
                "steps": steps,
                "wall_s": fmt(wall_s),
                "core_hours": fmt(core_h),
                "terminal_state": terminal,
                "source": src,
            }
        )

    ref_rows = [
        {"re_theta": fmt(rt), "cf_source": fmt(cf), "file": name} for rt, cf, name in table_sm
    ]
    return rows, env_rows, inv_rows, ref_rows


def write_tables(payload, outdir):
    os.makedirs(outdir, exist_ok=True)
    names = (
        "band_comparison.csv",
        "crossing_envelope.csv",
        "runs_inventory.csv",
        "smith_ref_table.csv",
    )
    for name, data in zip(names, payload):
        path = os.path.join(outdir, name)
        with open(path, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(data[0].keys()), lineterminator="\n")
            w.writeheader()
            w.writerows(data)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--outdir", default=TABLES)
    args = ap.parse_args()
    rows, env_rows, inv_rows, ref_rows = derive()
    write_tables((rows, env_rows, inv_rows, ref_rows), args.outdir)
    print(
        f"band_comparison {len(rows)} void rows, envelope {len(env_rows)}, "
        f"inventory {len(inv_rows)}, smith refs {len(ref_rows)}"
    )


if __name__ == "__main__":
    main()