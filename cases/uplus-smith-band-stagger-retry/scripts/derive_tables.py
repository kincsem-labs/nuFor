#!/usr/bin/env python3
"""derive the stagger-retry tables from the frozen march receipts.

reads data/<arm>/sim_*.csv (distilled from the archived march directories
by scripts/distill_march.py) and writes tables/*.csv (or --outdir). pure
stdlib, offline, deterministic: fixed float format, fixed row order,
byte-identical reruns. gates.py reruns this and compares bytes.

OUTCOME OF THIS CASE (honest partial, see PROVENANCE.md): the staggered
even_odd production sampler passed its engineering gates (bit-exact off,
canonical case held) but FAILED PHYSICS: both killed factors reproduced
the #38 failure family faster, so no arm reached an admissible settled
state. band_comparison.csv therefore carries measured-then-VOID rows in
the sibling uplus-smith-band's column conventions: every numeric cell of
an inadmissible column exists in the receipt but rides a void verdict;
zero rel_err percents and zero smith interpolations may appear without a
new admissible march. the admissibility rule is embedded: admissible iff
max(u) <= 1.02 U_inf AND cf > 0 at the last banked dump (#37 clause);
the theta<0 marker is NOT a discriminator (#37 finding f).

Quadrature replicas (published-rule right-endpoint sum and corrected
trapezoid) are copied verbatim from ../uplus-smith-band/scripts/
derive_band_comparison.py, whose certification chain (#37) is the
authority for the corrected basis. the crossing-envelope sliver window
is NOT recomputed here: the frozen sibling table
../uplus-smith-band/tables/crossing_envelope.csv remains the authority.

runs_inventory.csv is the CPU ledger: wall_s * threads / 3600 UPPER
BOUNDS flagged EST, because the supervised children exited before ps
could sample their TIME. no row is presented as measured cpu time.
"""

import argparse
import csv
import os

HERE = os.path.dirname(os.path.abspath(__file__))
CASE = os.path.dirname(HERE)
DATA = os.path.join(CASE, "data")
TABLES = os.path.join(CASE, "tables")

MU_BASE = 4.8e-7  # canonical study fluid (sa_uplus_probe.rs MU_BASE)
RHO = 1.0
UINF = 0.2
UMAX_VALID = 1.02  # #37 admissibility clause
ARM_FACTORS = (("stag-025", 0.25), ("stag-010", 0.10))  # frozen row order


def fmt(x):
    return f"{x:.9e}"


def read_csv(name, directory):
    with open(os.path.join(directory, name), newline="") as f:
        return list(csv.DictReader(f))


# ------------------------------------------------------- quadrature (cited)
# verbatim replicas of ../uplus-smith-band/scripts/derive_band_comparison.py
def theta_published(col, ys):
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


# ------------------------------------------------------------------ derive
def band_rows():
    rows = []
    for arm, fac in ARM_FACTORS:
        d = os.path.join(DATA, arm)
        nu = MU_BASE * fac / RHO
        stations = read_csv("sim_stations_final.csv", d)
        summ = read_csv("sim_dumps_summary.csv", d)
        ys = [float(r["y_center"]) for r in read_csv("grid_wallnormals.csv", d)]
        prof = {}
        for r in read_csv("sim_profiles_final.csv", d):
            prof.setdefault(float(r["x"]), []).append((int(r["j"]), float(r["u"])))
        worst_umax = 0.0
        worst_at = ""
        for r in summ:
            v = float(r["umax_over_uinf"])
            if v > worst_umax:
                worst_umax = v
                worst_at = r["t"]
        for st in stations:
            x = float(st["x"])
            u_star = float(st["u_star"])
            viable_u = u_star > 1e-14
            yplus = ys[0] * u_star / nu if viable_u else None
            col = [u for _, u in sorted(prof[x])]
            _ds_p, th_p = theta_published(col, ys)
            _ds_t, th_t = theta_trapezoid(col, ys, nu)
            re_p = RHO * UINF * th_p / nu
            re_t = RHO * UINF * th_t / nu
            umax = max(col) / UINF
            f_edge = col[-1] / UINF
            admissible = int(umax <= UMAX_VALID and float(st["cf"]) > 0.0)
            rows.append(
                {
                    "attempt": arm,
                    "mu_factor": fmt(fac),
                    "x": fmt(x),
                    "t_last_dump": fmt(float(st["t"])),
                    "steps_note": "see runs_inventory.csv",
                    "cf_sim_measured_then_void": fmt(float(st["cf"])),
                    "band_score_void": fmt(float(st["u_score_band"])),
                    "alternation_void": fmt(float(st["u_alternation"])),
                    "re_theta_published_void": fmt(re_p),
                    "re_theta_corrected_trapz_void": fmt(re_t),
                    "max_u_over_uinf_void": fmt(umax),
                    "f_edge_void": fmt(f_edge),
                    "yplus_first_cell": fmt(yplus) if yplus is not None else "",
                    "yplus_le_7_flag": (int(yplus <= 7.0) if yplus is not None else ""),
                    "admissible": admissible,
                    "worst_umax_all_dumps": fmt(worst_umax),
                    "worst_umax_t": fmt(float(worst_at)) if worst_at else "",
                    "smith_cf_interp": "",
                    "rel_err_pct": "",
                    "status": (
                        "void: inadmissible column, no error percent earned"
                        if not admissible
                        else "ERROR: admissible cell found"
                    ),
                }
            )
    return rows


# --------------------------------------------------------------------------
# archive facts, transcribed 2026-12-19 from the march-archive receipts of
# each arm (STATUS.txt, T0/T1 epochs, command.txt, march/ckpt.bin header).
# step counts read from the ckpt header (magic UPPRKPT1, u64 at offset 24).
# arm, mu_factor, production_filter, threads, steps, wall_s, terminal_state, source
ARCHIVE = [
    (
        "bitexact-pre",
        1.0,
        "(unset)",
        4,
        44520,
        644,
        "completed t=0.5 rc=0; output byte-identical to bitexact-post",
        "archive bitexact-pre STATUS; pre-change binary md5 "
        "6f61c66df088f54ec447f7aa9fd728f7; ckpt steps=44520",
    ),
    (
        "bitexact-post",
        1.0,
        "(unset)",
        4,
        44520,
        642,
        "completed t=0.5 rc=0; output byte-identical to bitexact-pre",
        "archive bitexact-post STATUS; post-change binary md5 "
        "f805948d8cb807fd98f63276efb8ca94; cmp receipts PROVENANCE.md",
    ),
    (
        "reg-off",
        1.0,
        "(unset)",
        4,
        89028,
        801,
        "completed t=1.000001 rc=0; cf_ratio_mid 1.761999 reproduces the "
        "frozen #30 t=1.00 table value 1.762",
        "archive reg-off STATUS rc=0; probe md5 "
        "cf8cdb7327ca4bcd5379cb0caf063379; ckpt steps=89028",
    ),
    (
        "reg-evenodd",
        1.0,
        "even_odd",
        4,
        89029,
        1034,
        "completed t=1.000011 rc=0; cf_ratio_mid 1.771247 (+0.5% vs reg-off), "
        "mid band 0.0183, alternation 0.50, worst umax/U 1.0001; the "
        "whole-field even_odd reference leg of the regression pair",
        "archive reg-evenodd STATUS rc=0; probe md5 "
        "b2535d5e81e00d9bca96c240bc551894; ckpt steps=89029",
    ),
    (
        "reg-stag",
        1.0,
        "even_odd_stagger",
        4,
        89028,
        830,
        "completed t=1.000002 rc=0; cf_ratio_mid 1.755012 (-0.4% vs "
        "reg-off), mid band 0.0186, alternation 0.50, worst umax/U 1.0001",
        "archive reg-stag STATUS rc=0; probe md5 "
        "7d4032bbf5d697a6d427c1c22dab41af; ckpt steps=89028",
    ),
    (
        "stag-025",
        0.25,
        "even_odd_stagger",
        4,
        46169,
        440,
        "KILLED k3-overshoot-growth t=0.500006 umax/Uinf=1.837920; parity "
        "lock intact: band 0.9832-0.9921, alternation 1.00 all stations",
        "archive surv-025 STATUS KILLED + command.txt; ckpt steps=46169",
    ),
    (
        "stag-010",
        0.10,
        "even_odd_stagger",
        4,
        23828,
        873,
        "KILLED k3-overshoot-growth t=0.500001 umax/Uinf=8.657035; upstream "
        "station already diverged (cf=-3.873356e-3, u_star floored 1e-15)",
        "archive surv-010 STATUS KILLED + command.txt; ckpt steps=23828, "
        "final telemetry t=0.500001",
    ),
]

CORE_BUDGET_H = 8.0


def inv_rows():
    rows = []
    for arm, fac, pfil, thr, steps, wall, state, src in ARCHIVE:
        core = round(wall * thr / 3600.0, 3)
        rows.append(
            {
                "run": arm,
                "mu_factor": fmt(fac),
                "production_filter": pfil,
                "threads": thr,
                "steps_at_terminal": str(steps),
                "wall_s": str(wall),
                "core_hours_EST_upper_bound": core,
                "terminal_state": state,
                "source": src,
            }
        )
    return rows


def write_table(name, rows, outdir=None):
    outdir = outdir or TABLES
    os.makedirs(outdir, exist_ok=True)
    with open(os.path.join(outdir, name), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--outdir", default=None, help="override the tables directory")
    args = ap.parse_args()
    band = band_rows()
    inv = inv_rows()
    write_table("band_comparison.csv", band, args.outdir)
    write_table("runs_inventory.csv", inv, args.outdir)
    total = sum(float(r["core_hours_EST_upper_bound"]) for r in inv)
    print(
        f"band_comparison {len(band)} void rows "
        f"({sum(int(r['admissible']) for r in band)} admissible); "
        f"runs_inventory {len(inv)} rows, total {total:.2f} core-h EST "
        f"upper bound (budget {CORE_BUDGET_H})"
    )


if __name__ == "__main__":
    main()