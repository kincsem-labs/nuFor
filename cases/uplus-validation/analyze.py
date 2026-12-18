#!/usr/bin/env python3
"""derive every published number of the u+ cross-check from the frozen receipts.

reads data/*.csv (frozen sim-side receipts distilled from the archived
march dumps plus the staged ERCOFTAC T3A summary table) and the staged
low-Re DNS references data/ref_jaxa_zpgtbl*.dat + data/ref_kth_li_*.txt,
applies the analytic friction-line formulas with their coefficients cited
inline, and writes the derived tables to tables/ (or --outdir). pure
stdlib, offline, deterministic: the same inputs always produce
byte-identical outputs (fixed float formatting, fixed row order).

the sim-side quantities mirror the conventions of the probe that produced
the receipts (crates/nufor-core/examples/sa_uplus_probe.rs):

- freestream U = 0.2, mu = 4.8e-7, rho = 1.0 (perfect-gas-free constant
  property setup of the accepted plate scenario).
- the boundary layer is seeded from a blasius profile whose virtual
  leading edge sits at x_le = -0.2 (BlasiusProfile::new(U, nu, -0.2) in
  the probe), so every reynolds number here counts from that virtual
  edge: re_x = U * (x - x_le) / nu. counting from the domain origin
  instead would shrink re_x by ~2x at the first station and change no
  coverage conclusion (the referenced bands miss the envelope either
  way), but the virtual edge is the layer's own history and the honest
  origin.
- delta* and theta are trapezoid integrals of the banked wall-normal
  u columns with the no-slip wall point (y=0, u=0) prepended, integrated
  to the top banked cell center.
- cf_local is the solver's own reporting route: the quadratic-consistent
  two-point wall derivative times 2*mu/(rho*u_inf^2). the receipts carry
  it per station; this script does not recompute it, so both arms use
  the identical estimator by construction.
"""

import argparse
import csv
import math
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data")

# ---------------------------------------------------------------- constants
MU = 4.8e-7
RHO = 1.0
UINF = 0.2
X_LE = -0.2  # virtual leading edge of the seeded blasius inflow (see module docstring)
NU = MU / RHO

# analytic friction lines. each carries its classical source and validity
# note; at the sim envelope (re_x 1.8e5 .. 5.3e5) the turbulent lines are
# all EXTRAPOLATED below their classical ranges and are used as reference
# lines, never as validated targets.
#
# ittc-57: cf = 0.075 / (log10(re_x) - 2)^2.
#   source: ITTC 1957 proceedings, the smooth flat plate friction line
#   recommended for ship resistance. typically applied at re_x >= ~3e7;
#   extrapolated here by ~2 decades downward.
ITT_C0, ITT_SHIFT = 0.075, 2.0


def cf_ittc57(re_x):
    return ITT_C0 / (math.log10(re_x) - ITT_SHIFT) ** 2


# schoenhauer / prandtl-schlichting line: cf = 0.455 / (log10(re_x))^2.58.
#   source: schoenhauer's synthesis as presented in schlichting's
#   boundary-layer theory. typically quoted for re_x above ~5e6;
#   extrapolated here.
SCH_A, SCH_P = 0.455, 2.58


def cf_schlichting(re_x):
    return SCH_A / (math.log10(re_x) ** SCH_P)


# prandtl one-seventh-power law: cf = 0.074 * re_x^(-1/5).
#   source: prandtl-schlichting family, classically quoted for
#   5e5 < re_x < 1e7. the probe's own sanity ratio uses the variant
#   coefficient 0.0592; the classical 0.074 is the one cited here.
PL_C, PL_P = 0.074, -0.2


def cf_powerlaw(re_x):
    return PL_C * re_x**PL_P


# blasius laminar line: cf = 0.664 / sqrt(re_x), i.e. 2*f''(0) with
# f''(0) = 0.3320573 (the same shooting value the repo's blasius table
# integrates). exact for the incompressible laminar layer; used here as
# the regime discriminator, not as a turbulent target.
BLAS_C = 0.6641146724303926  # 2 * 0.3320573362151963


def cf_blasius(re_x):
    return BLAS_C / math.sqrt(re_x)


# log-law anchor for the inner-layer diagnostic: u+ = (1/kappa) ln(y+) + B
# with kappa ~ 0.40-0.41 and B ~ 4.5-5.0. lineage: klebanoff's composite
# profile as carried through NACA TR-1247 (the luque/smith-smits era
# calibration). diagnostic only: the fit is reported per station, never
# gated, because the y+ window holds few cells at these reynolds numbers.
LOG_WINDOW = (30.0, 300.0)

# profile-validity thresholds for the coverage table. a banked column is
# physically admissible when its maximum stays within 2% of the
# freestream (a supersonic-outflow top boundary should not push interior
# velocities past U by more than roundoff-plus-shock-leakage), its
# momentum thickness is positive, and its shape factor is positive.
UMAX_VALID = 1.02

STATIONS = (0.23625, 0.59625, 1.08375)  # banked station x positions, ascending

# analytic cross-check line: cf = 0.024 * re_theta^(-1/4). source: Schlatter
# et al., "Turbulent boundary layers up to Re_theta=2500 studied through
# simulation and experiment", Phys. Fluids 21, 051702 (2009), which reports
# this correlation (credited there to Kays & Crawford 1993) fitting its DNS
# through Re_theta 2500. the sim band (Re_theta 303-821) sits INSIDE that fit
# range, unlike the re_x lines above. cited, not staged as data.
SCHL_C, SCHL_P = 0.024, -0.25


def cf_schlatter_fit(re_theta):
    return SCHL_C * re_theta**SCHL_P


# ------------------------------------------------- staged low-Re DNS refs
def parse_jaxa(path):
    """parse one JAXA ZPG database stats file -> (re_theta, cf_source).

    layout (verified on all four staged files 2026-12-18): %-comment header
    carrying 'Re_\\theta = <int>' and source-provided 'C_f = <float>', then a
    mean-statistics block whose columns are named by its '%  yplus ...' line
    (300/600/900: yplus umean+ uu+ ww+ k+; 1000: yplus umean+ k+ uu+ ww+),
    then a narrower fluctuation-correlation block (yplus vv+ uv+ [tau+]).
    only the header values are consumed here; the profile blocks exist so
    the file is auditable against its own citation. cf comes from the source,
    never re-derived: PROVENANCE.md records both honest routes and their
    agreement (<3%).
    """
    with open(path) as f:
        lines = f.read().splitlines()
    head = "\n".join(lines[:14])
    m_cf = _JAXA_CF.search(head)
    m_re = _JAXA_RE.search(head)
    if not m_cf or not m_re:
        raise ValueError(f"{path}: no C_f / Re_theta header")
    return float(m_re.group(1)), float(m_cf.group(1))


_JAXA_CF = re.compile(r"C_f\s*=\s*([-+0-9.eE]+)")
_JAXA_RE = re.compile(r"Re_\\theta\s*=\s*(\d+)")


def parse_kth_mean(path):
    """parse one KTH Li et al. 2009 mean-statistics file -> (re_theta, cf).

    layout: two-line citation, then an 'Integral quantities:' block with
    'Re_{\\theta} =' and 'c_f =' keys, then a fixed-width profile table
    (header row names the columns). same prefer-source rule as JAXA; the
    edge-asymptote cross-check there agrees to <0.01% (PROVENANCE.md).
    """
    with open(path) as f:
        txt = f.read()
    m_re = _KTH_RE.search(txt)
    m_cf = _KTH_CF.search(txt)
    if not m_re or not m_cf:
        raise ValueError(f"{path}: no Re_theta / c_f integral block")
    return float(m_re.group(1)), float(m_cf.group(1))


_KTH_RE = re.compile(r"Re_\{\\theta\}\s*=\s*([\d.]+)")
_KTH_CF = re.compile(r"c_f\s*=\s*([\d.Ee+-]+)")


def jaxa_cf_interp(refs, re_theta):
    """JAXA cf at re_theta by LINEAR interpolation in re_theta across the
    four staged files (cf falls monotonically over 300..1000 here, so linear
    is the documented method); None when outside the staged range - no
    extrapolation against a frozen reference."""
    pts = sorted((r[0], r[1]) for r in refs)
    if re_theta < pts[0][0] or re_theta > pts[-1][0]:
        return None
    for (r0, c0), (r1, c1) in zip(pts, pts[1:]):
        if r0 <= re_theta <= r1:
            return c0 + (re_theta - r0) / (r1 - r0) * (c1 - c0)
    return None  # unreachable given the bounds check above


# ---------------------------------------------------------------- helpers
def fmt(x):
    """fixed-format float so repeated runs are byte-identical."""
    return f"{x:.9e}"


def read_csv(name):
    with open(os.path.join(DATA, name), newline="") as f:
        return list(csv.DictReader(f))


def integrate_thicknesses(ys, us):
    """delta* and theta by trapezoid with the wall point prepended."""
    yy = [0.0] + list(ys)
    uu = [0.0] + list(us)
    dstar = 0.0
    theta = 0.0
    for i in range(len(yy) - 1):
        dy = yy[i + 1] - yy[i]
        f = uu[i + 1] / UINF
        dstar += 0.5 * (1.0 - f) * dy
        theta += 0.5 * f * (1.0 - f) * dy
    return dstar, theta


def loglaw_fit(ys, us, u_star):
    """least-squares u+ = (1/kappa) ln(y+) + B over the window rows.

    returns (kappa_app, b_app, npts). kappa_app is 1/slope and can come
    out negative or wild when the window holds no coherent log region;
    that is itself the diagnostic signal, not an error.
    """
    pts = []
    for y, u in zip(ys, us):
        yp = y * u_star / NU
        if LOG_WINDOW[0] <= yp <= LOG_WINDOW[1]:
            pts.append((math.log(yp), u / u_star))
    n = len(pts)
    if n < 3:
        return float("nan"), float("nan"), n
    sx = sum(p[0] for p in pts)
    sy = sum(p[1] for p in pts)
    sxx = sum(p[0] * p[0] for p in pts)
    sxy = sum(p[0] * p[1] for p in pts)
    denom = n * sxx - sx * sx
    if denom == 0.0:
        return float("nan"), float("nan"), n
    slope = (n * sxy - sx * sy) / denom
    inter = (sy - slope * sx) / n
    inv = 1.0 / slope if slope != 0.0 else float("nan")
    return inv, inter, n


# ---------------------------------------------------------------- derivation
def derive():
    grid = read_csv("grid_wallnormals.csv")
    ys = [float(r["y_center"]) for r in grid]

    stations = read_csv("sim_stations_t6.csv")
    profiles = read_csv("sim_profiles_t6.csv")
    prof_by_arm_station = {}
    for r in profiles:
        key = (r["arm"], r["x"])
        prof_by_arm_station.setdefault(key, []).append((int(r["j"]), float(r["u"])))
    for key in prof_by_arm_station:
        prof_by_arm_station[key].sort()

    series = read_csv("sim_cf_series.csv")
    t3a = read_csv("ref_t3a.csv")

    # ---- coverage envelope, one row per arm/station ----
    env_rows = []
    for arm in ("off", "on"):
        for st in stations:
            if st["arm"] != arm:
                continue
            x = float(st["x"])
            col = [u for _, u in prof_by_arm_station[(arm, st["x"])]]
            dstar, theta = integrate_thicknesses(ys, col)
            re_x = UINF * (x - X_LE) / NU
            re_th = RHO * UINF * theta / NU
            h_shape = dstar / theta if theta != 0.0 else float("nan")
            umax = max(col) / UINF
            valid = int(umax <= UMAX_VALID and theta > 0.0 and h_shape > 0.0)
            nlog = sum(
                1 for y in ys if LOG_WINDOW[0] <= y * float(st["u_star"]) / NU <= LOG_WINDOW[1]
            )
            env_rows.append(
                {
                    "arm": arm,
                    "x": fmt(x),
                    "re_x": fmt(re_x),
                    "theta": fmt(theta),
                    "delta_star": fmt(dstar),
                    "h_shape": fmt(h_shape),
                    "re_theta": fmt(re_th),
                    "max_u_over_uinf": fmt(umax),
                    "profile_valid": valid,
                    "n_logrows": nlog,
                }
            )

    # envelope bounds from the filtered (physically valid) arm: the band
    # the sim actually occupies for overlap testing.
    on_env = [r for r in env_rows if r["arm"] == "on"]
    re_th_lo = min(float(r["re_theta"]) for r in on_env)
    re_th_hi = max(float(r["re_theta"]) for r in on_env)

    # ---- comparison table at t=6: both arms vs the analytic lines ----
    cmp_rows = []
    cf_by_arm = {(r["arm"], round(float(r["x"]), 9)): float(r["cf"]) for r in stations}
    for x in STATIONS:
        xs = fmt(x)
        re_x = UINF * (x - X_LE) / NU
        row = {
            "x": xs,
            "re_x": fmt(re_x),
            "cf_off": fmt(cf_by_arm[("off", round(x, 9))]),
            "cf_on": fmt(cf_by_arm[("on", round(x, 9))]),
            "cf_ittc57": fmt(cf_ittc57(re_x)),
            "cf_schlichting": fmt(cf_schlichting(re_x)),
            "cf_powerlaw": fmt(cf_powerlaw(re_x)),
            "cf_blasius_laminar": fmt(cf_blasius(re_x)),
        }
        for arm in ("off", "on"):
            cf = float(row[f"cf_{arm}"])
            row[f"ratio_{arm}_ittc57"] = fmt(cf / float(row["cf_ittc57"]))
            row[f"ratio_{arm}_blasius"] = fmt(cf / float(row["cf_blasius_laminar"]))
        cmp_rows.append(row)

    # ---- settle summary from the frozen cf series (t >= 3.0 window) ----
    ser = {}
    for r in series:
        ser.setdefault((r["arm"], round(float(r["x"]), 9)), []).append((float(r["t"]), float(r["cf"])))
    for key in ser:
        ser[key].sort()
    settle_rows = []
    for arm in ("off", "on"):
        for x in STATIONS:
            xs = fmt(x)
            hist = ser[(arm, round(x, 9))]
            win = [(t, cf) for t, cf in hist if t >= 3.0]
            tail = [(t, cf) for t, cf in win if t >= 4.5]
            diffs = [win[i + 1][1] - win[i][1] for i in range(len(win) - 1)]
            nz = [d for d in diffs if d != 0.0]
            flips = sum(
                1 for i in range(1, len(nz)) if (nz[i] > 0) != (nz[i - 1] > 0)
            )
            drift = (tail[-1][1] - tail[0][1]) / tail[0][1] * 100.0 if len(tail) >= 2 else float("nan")
            settle_rows.append(
                {
                    "arm": arm,
                    "x": xs,
                    "n_points": len(win),
                    "cf_first": fmt(win[0][1]),
                    "cf_last": fmt(win[-1][1]),
                    "drift_pct_t4.5_to_6": fmt(drift),
                    "n_signflips_t3_to_6": flips,
                    "spread_pct_peak_to_trough": fmt(
                        (max(c for _, c in win) - min(c for _, c in win))
                        / (sum(c for _, c in win) / len(win))
                        * 100.0
                    ),
                }
            )

    # ---- t3a overlap test: which staged stations fall inside the sim band,
    # and are they even in the right flow regime? ----
    t3a_rows = []
    for r in t3a:
        re_th = float(r["re_theta"])
        re_x = float(r["rex"])
        in_band = int(re_th_lo <= re_th <= re_th_hi)
        t3a_rows.append(
            {
                "run": r["run"],
                "x_mm": r["x_mm"],
                "rex": r["rex"],
                "cf": r["cf"],
                "h": r["h"],
                "re_theta": r["re_theta"],
                "in_sim_retheta_band": in_band,
                "cf_over_blasius_at_rex": fmt(float(r["cf"]) / cf_blasius(re_x)),
            }
        )

    # ---- log-law diagnostic (never gated) ----
    ll_rows = []
    for arm in ("off", "on"):
        for st in stations:
            if st["arm"] != arm:
                continue
            col = [u for _, u in prof_by_arm_station[(arm, st["x"])]]
            kappa, b, npts = loglaw_fit(ys, col, float(st["u_star"]))
            ll_rows.append(
                {
                    "arm": arm,
                    "x": fmt(float(st["x"])),
                    "kappa_app": fmt(kappa),
                    "b_app": fmt(b),
                    "npts_window": npts,
                }
            )

    # ---- in-band comparison against the staged low-Re DNS references ----
    # matching key: the FILTERED arm's re_theta at each station. it is the
    # only arm whose banked profiles pass admissibility at all three
    # stations (the unfiltered arm's own re_theta is meaningless downstream,
    # theta < 0), and both arms' cf are reported against the reference at
    # that key so one row per station stays comparable. the off arm's own
    # re_theta rides along as re_theta_off for transparency.
    jaxa_files = (
        "ref_jaxa_zpgtbl300.dat",
        "ref_jaxa_zpgtbl600.dat",
        "ref_jaxa_zpgtbl900.dat",
        "ref_jaxa_zpgtbl1000.dat",
    )
    jaxa_refs = [parse_jaxa(os.path.join(DATA, fn)) for fn in jaxa_files]
    kth_files = ("ref_kth_li_re670_mean.txt", "ref_kth_li_re800_mean.txt")
    kth_refs = [(fn,) + parse_kth_mean(os.path.join(DATA, fn)) for fn in kth_files]

    reth_on = {r["x"]: float(r["re_theta"]) for r in env_rows if r["arm"] == "on"}
    reth_off = {r["x"]: float(r["re_theta"]) for r in env_rows if r["arm"] == "off"}
    cmp_by_x = {r["x"]: r for r in cmp_rows}

    inband_rows = []
    for x in STATIONS:
        xs = fmt(x)
        rt = reth_on[xs]
        cf_jaxa = jaxa_cf_interp(jaxa_refs, rt)
        cf_s = cf_schlatter_fit(rt)
        cf_off = float(cmp_by_x[xs]["cf_off"])
        cf_on = float(cmp_by_x[xs]["cf_on"])
        inband_rows.append(
            {
                "x": xs,
                "re_theta": fmt(rt),
                "re_theta_off": fmt(reth_off[xs]),
                "cf_off": fmt(cf_off),
                "cf_on": fmt(cf_on),
                "cf_jaxa": fmt(cf_jaxa),
                "rel_err_off_jaxa_pct": fmt((cf_off - cf_jaxa) / cf_jaxa * 100.0),
                "rel_err_on_jaxa_pct": fmt((cf_on - cf_jaxa) / cf_jaxa * 100.0),
                "cf_schlatter": fmt(cf_s),
                "rel_err_off_schl_pct": fmt((cf_off - cf_s) / cf_s * 100.0),
                "rel_err_on_schl_pct": fmt((cf_on - cf_s) / cf_s * 100.0),
            }
        )

    # summary: every staged reference file against the Schlatter line at its
    # own re_theta, and (KTH only) against the JAXA interpolation at that
    # re_theta - the two independent low-Re datasets checking each other.
    summary_rows = []
    for (rn, cf), fn in zip(jaxa_refs, jaxa_files):
        cs = cf_schlatter_fit(rn)
        summary_rows.append(
            {
                "ref_file": fn,
                "re_theta": fmt(rn),
                "cf_source": fmt(cf),
                "cf_schlatter": fmt(cs),
                "rel_err_vs_schl_pct": fmt((cf - cs) / cs * 100.0),
                "cf_jaxa_interp": "",
                "rel_err_vs_jaxa_interp_pct": "",
            }
        )
    for fn, rn, cf in kth_refs:
        cs = cf_schlatter_fit(rn)
        cj = jaxa_cf_interp(jaxa_refs, rn)
        summary_rows.append(
            {
                "ref_file": fn,
                "re_theta": fmt(rn),
                "cf_source": fmt(cf),
                "cf_schlatter": fmt(cs),
                "rel_err_vs_schl_pct": fmt((cf - cs) / cs * 100.0),
                "cf_jaxa_interp": fmt(cj),
                "rel_err_vs_jaxa_interp_pct": fmt((cf - cj) / cj * 100.0),
            }
        )

    return {
        "coverage_envelope": ("coverage_envelope.csv", env_rows),
        "comparison_t6": ("comparison_t6.csv", cmp_rows),
        "settle_summary": ("settle_summary.csv", settle_rows),
        "t3a_overlap": ("t3a_overlap.csv", t3a_rows),
        "loglaw_diagnostics": ("loglaw_diagnostics.csv", ll_rows),
        "inband_comparison": ("inband_comparison.csv", inband_rows),
        "inband_summary": ("inband_summary.csv", summary_rows),
    }


TABLE_ORDER = (
    "coverage_envelope",
    "comparison_t6",
    "settle_summary",
    "t3a_overlap",
    "loglaw_diagnostics",
    "inband_comparison",
    "inband_summary",
)


def write_tables(tables, outdir):
    os.makedirs(outdir, exist_ok=True)
    for key in TABLE_ORDER:
        fname, rows = tables[key]
        path = os.path.join(outdir, fname)
        with open(path, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0].keys()), lineterminator="\n")
            w.writeheader()
            w.writerows(rows)


def report(tables):
    def dump(key, title):
        fname, rows = tables[key]
        print(f"== {title} ({fname})")
        cols = list(rows[0].keys())
        print("  " + ",".join(cols))
        for r in rows:
            print("  " + ",".join(str(r[c]) for c in cols))
        print()

    dump("coverage_envelope", "coverage envelope at t=6")
    dump("comparison_t6", "skin friction vs analytic lines at t=6")
    dump("settle_summary", "late-march settle behavior (series window t>=3.0)")
    dump("t3a_overlap", "staged T3A stations vs the sim re_theta band")
    dump("loglaw_diagnostics", "inner-layer log-law fit (diagnostic, not gated)")
    dump("inband_comparison", "sim cf vs staged low-Re DNS at matched re_theta")
    dump("inband_summary", "staged reference files vs Schlatter line and each other")

    on_env = [r for r in tables["coverage_envelope"][1] if r["arm"] == "on"]
    lo = min(float(r["re_theta"]) for r in on_env)
    hi = max(float(r["re_theta"]) for r in on_env)
    in_band = [r for r in tables["t3a_overlap"][1] if int(r["in_sim_retheta_band"]) == 1]
    print(
        f"coverage statement: the sim occupies re_theta {lo:.1f}..{hi:.1f} "
        f"(filtered arm). {len(in_band)} of {len(tables['t3a_overlap'][1])} staged T3A "
        "stations fall inside that band; their shape factors decide whether they are "
        "comparable at all (see gates.py and PROVENANCE.md)."
    )


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--write", metavar="DIR", help="write the derived tables here")
    ap.add_argument("--quiet", action="store_true", help="suppress the stdout report")
    args = ap.parse_args()
    tables = derive()
    if args.write:
        write_tables(tables, args.write)
        if not args.quiet:
            print(f"wrote {len(TABLE_ORDER)} tables to {args.write}")
    if not args.quiet or not args.write:
        report(tables)
    return 0


if __name__ == "__main__":
    sys.exit(main())