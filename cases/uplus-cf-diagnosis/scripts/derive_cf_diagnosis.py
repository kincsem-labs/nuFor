#!/usr/bin/env python3
"""diagnose the absolute-cf gap: corrected thickness quadrature, extraction
cross-check, self-consistency, wall resolution, admissibility, layer structure.

reads the frozen uplus-validation receipts (data/*.csv, incl. the staged
in-band DNS refs merged with PR #36) and re-derives every quantity with
certified quadrature. pure stdlib, offline, deterministic: fixed float
format, fixed row order, byte-identical reruns.

what this script fixes relative to the published uplus-validation tables:

- cases/uplus-validation/analyze.py documents integrate_thicknesses as
  "delta* and theta by trapezoid with the wall point prepended" but the
  implemented loop sums 0.5*g(y_right)*dy per interval: the left-endpoint
  term is missing, so the result is roughly half the true integral on the
  strongly clustered near-wall grid (certified against analytic profiles
  with closed-form integrals in table quadrature_certification.csv:
  -54.3% / -51.9% on two test shapes). every theta / delta* / re_theta /
  momentum-integral quantity published from that routine inherits the
  bias. the shape factor H = delta*/theta survives it (common factor
  cancels); absolute thicknesses do not.

- three quadrature rules are carried side by side per station:
  published (the routine above, replicated verbatim), true trapezoid
  (endpoint mean, the documented method), and monotone cubic Hermite
  (Fritsch-Carlson tangents, 24x subdivision; certified <0.4% on the
  analytic tests). the Hermite column is the reference value here.

- von Karman momentum integral for an incompressible zero-pressure-gradient
  steady layer: cf/2 = dtheta/dx. dtheta/dx from a quadratic through the
  three unevenly spaced stations, evaluated at each station. the frozen
  and corrected routes are compared against the solver's two-point wall
  derivative (the cf reporting route, replicated to 1e-7 here).

- admissibility follows the overshoot clause (max u <= 1.02 U_inf) as the
  primary rule. the published theta<0 marker is reported per scheme but
  NOT used as a discriminator: on an oscillating column its sign flips
  between quadrature schemes (see tables/admissibility.csv), which makes
  it scheme-dependent and therefore inadmissible as evidence.

writes tables/*.csv next to this script's parent dir (or --outdir).
"""

import argparse
import bisect
import csv
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
CASE = os.path.dirname(HERE)
DATA = os.path.normpath(os.path.join(CASE, "..", "uplus-validation", "data"))
TABLES = os.path.join(CASE, "tables")

# ------------------------------------------------------------- setup consts
MU = 4.8e-7
RHO = 1.0
UINF = 0.2
X_LE = -0.2  # virtual leading edge of the seeded blasius inflow
NU = MU / RHO
STATIONS = (0.23625, 0.59625, 1.08375)
ARMS = ("off", "on")
UMAX_VALID = 1.02  # same admissibility threshold the published envelope uses
SCHL_C, SCHL_P = 0.024, -0.25  # Schlatter et al. 2009, Phys. Fluids 21, 051702
HERMITE_SUBDIV = 24


def fmt(x):
    return f"{x:.9e}"


def read_csv(name):
    with open(os.path.join(DATA, name), newline="") as f:
        return list(csv.DictReader(f))


# ------------------------------------------------------- quadrature rules
def theta_published(col, ys):
    """verbatim replica of cases/uplus-validation/analyze.py
    integrate_thicknesses (the routine whose docstring says trapezoid but
    which sums the right-endpoint term only). returns (dstar, theta)."""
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


def _quad_rules(yy, uu):
    """true trapezoid + hermite on a padded (wall-first) grid."""
    ds_tp = th_tp = 0.0
    for i in range(len(yy) - 1):
        dy = yy[i + 1] - yy[i]
        fa = uu[i]
        fb = uu[i + 1]
        ga = 1.0 - fa
        gb = 1.0 - fb
        ds_tp += 0.5 * (ga + gb) * dy
        th_tp += 0.5 * (fa * ga + fb * gb) * dy
    ms = _pchip_slopes(yy, uu)
    n_sub = (len(yy) - 1) * HERMITE_SUBDIV
    dy = (yy[-1] - yy[0]) / n_sub
    ds_h = th_h = 0.0
    pf = _hermite_eval(yy, uu, ms, yy[0])
    for k in range(1, n_sub + 1):
        y = yy[0] + k * dy
        f = _hermite_eval(yy, uu, ms, y)
        ds_h += 0.5 * ((1.0 - pf) + (1.0 - f)) * dy
        th_h += 0.5 * (pf * (1.0 - pf) + f * (1.0 - f)) * dy
        pf = f
    return (ds_tp, th_tp), (ds_h, th_h)


def _pchip_slopes(xs, ys):
    """Fritsch-Carlson monotone cubic tangents."""
    n = len(xs)
    h = [xs[i + 1] - xs[i] for i in range(n - 1)]
    d = [(ys[i + 1] - ys[i]) / h[i] for i in range(n - 1)]
    m = [0.0] * n
    for i in range(1, n - 1):
        if d[i - 1] * d[i] <= 0.0:
            m[i] = 0.0
        else:
            w1 = 2.0 * h[i] + h[i - 1]
            w2 = h[i] + 2.0 * h[i - 1]
            m[i] = (w1 + w2) / (w1 / d[i - 1] + w2 / d[i])
    m[0] = ((2.0 * h[0] + h[1]) * d[0] - h[0] * d[1]) / (h[0] + h[1])
    m[-1] = d[-1]
    return m


def _hermite_eval(xs, ys, ms, x):
    if x <= xs[0]:
        return ys[0]
    if x >= xs[-1]:
        return ys[-1]
    i = max(0, min(bisect.bisect_right(xs, x) - 1, len(xs) - 2))
    hh = xs[i + 1] - xs[i]
    t = (x - xs[i]) / hh
    h00 = 2.0 * t**3 - 3.0 * t**2 + 1.0
    h10 = t**3 - 2.0 * t**2 + t
    h01 = -2.0 * t**3 + 3.0 * t**2
    h11 = t**3 - t**2
    return h00 * ys[i] + h10 * hh * ms[i] + h01 * ys[i + 1] + h11 * hh * ms[i + 1]


def wall_du_replica(col, ys):
    """replica of sa_uplus_probe.rs wall_du: quadratic-consistent two-point
    wall derivative from the wall plane and the first two cell centers."""
    yw = 0.0  # faces_y[0]; grid_wallnormals y_center[0] - dy[0]/2 == 0.0
    y0, y1 = ys[0], ys[1]
    u0, u1 = col[0], col[1]
    w0 = (yw - y1) / ((y0 - yw) * (y0 - y1))
    w1 = (yw - y0) / ((y1 - yw) * (y1 - y0))
    return u0 * w0 + u1 * w1


def cf_of_du(du):
    return 2.0 * MU * du / (RHO * UINF * UINF)


def lagrange_deriv_at_wall(points):
    """exact derivative at the wall plane (y=0) of the polynomial through
    (y, u) pairs; used for the stencil-width audit against the solver's
    two-point route."""
    n = len(points)
    d = 0.0
    for i in range(n):
        xi, ui = points[i]
        s = 0.0
        for k in range(n):
            if k == i:
                continue
            prod = 1.0 / (points[i][0] - points[k][0])
            for m in range(n):
                if m != i and m != k:
                    prod *= (0.0 - points[m][0]) / (points[i][0] - points[m][0])
            s += prod
        d += ui * s
    return d


def quad_derivative(xs, ts, xi):
    """derivative of the quadratic through (xs, ts) at xi (uneven 3-pt)."""
    (x0, x1, x2), (t0, t1, t2) = xs, ts
    d0 = (2.0 * xi - x1 - x2) / ((x0 - x1) * (x0 - x2))
    d1 = (2.0 * xi - x0 - x2) / ((x1 - x0) * (x1 - x2))
    d2 = (2.0 * xi - x0 - x1) / ((x2 - x0) * (x2 - x1))
    return t0 * d0 + t1 * d1 + t2 * d2


# ------------------------------------------------------------ ref parsing
def parse_jaxa(path):
    """JAXA ZPG stats file -> (re_theta, cf_source, [(yplus, umean_plus)]).

    header regexes mirror cases/uplus-validation/analyze.py (verified on
    all four staged files). the mean block is located by its '%  yplus ...
    umean+' header line and stops at the next '%' comment; the 1000 file
    reorders columns, so the column named umean+ is selected by name.
    """
    with open(path) as f:
        lines = f.read().splitlines()
    head = "\n".join(lines[:14])
    re_theta = cf_src = None
    cols = None
    prof = []
    in_prof = False
    for line in lines:
        s = line.strip()
        if s.startswith("%"):
            if "yplus" in s and "umean" in s:
                names = s.lstrip("%").split()
                cols = {n: i for i, n in enumerate(names)}
                in_prof = True
            elif in_prof:
                break
            continue
        if not s or s.startswith("("):
            continue
        if in_prof:
            parts = s.split()
            if len(parts) >= len(cols):
                try:
                    prof.append(
                        (float(parts[cols["yplus"]]), float(parts[cols["umean+"]]))
                    )
                except (ValueError, KeyError):
                    continue
    for line in lines[:14]:
        if line.startswith("Re_"):
            re_theta = float(line.split("=")[1])
        if line.startswith("C_f"):
            cf_src = float(line.split("=")[1])
    if re_theta is None or cf_src is None or not prof:
        raise ValueError(f"{path}: missing header or profile block")
    return re_theta, cf_src, prof


def parse_kth(path):
    """KTH Li et al. 2009 mean file -> dict of the integral-quantity block."""
    want = {
        "Re_{\\theta}": "re_theta",
        "Re_{\\delta^*}": "re_dstar",
        "H_{12}": "h12",
        "c_f": "cf",
        "\\delta_{99}": "delta99",
    }
    out = {}
    with open(path) as f:
        txt = f.read()
    import re as _re

    for lit, key in want.items():
        m = _re.search(_re.escape(lit) + r"\s*=\s*([\d.Ee+-]+)", txt)
        if m:
            out[key] = float(m.group(1))
    if "re_theta" not in out or "cf" not in out:
        raise ValueError(f"{path}: missing integral block")
    return out


def parse_kth_profile(path):
    """KTH Li et al. 2009 mean file -> [(y_plus, u_plus)] profile rows.

    data rows start after the column-header line carrying '<u>+'; each row
    is eight floats (y, y+, <u>+, urms+, vrms+, wrms+, <u'v'>+, prms+).
    """
    rows = []
    with open(path) as f:
        lines = f.read().splitlines()
    seen_header = False
    for line in lines:
        s = line.strip()
        if not s:
            continue
        if not seen_header:
            if "<u>+" in s:
                seen_header = True
            continue
        parts = s.split()
        try:
            vals = [float(p) for p in parts[:3]]
        except ValueError:
            continue
        rows.append((vals[1], vals[2]))
    if not rows:
        raise ValueError(f"{path}: no profile rows")
    return rows


def jaxa_profile_h(prof):
    """shape factor of a JAXA mean profile, integrated in inner units.

    phi = u+/ue with ue the median of the top decile (the edge asymptote);
    integrate dstar+ = int(1-phi) dy+, theta+ = int phi(1-phi) dy+ with the
    wall point prepended, up to the last row sustaining phi >= 0.999
    (scanning down from the top so outer noise cannot truncate the layer).
    trapezoid in plus units; the plus-unit grid is coarse enough that the
    rule error is small (validated against the KTH provided H: see gates).
    """
    ups = [u for _, u in prof]
    top = sorted(ups)[-len(ups) // 10 :]
    ue = top[len(top) // 2]
    phi = [u / ue for u in ups]
    ylt = [y for y, _ in prof]
    ie = len(prof) - 1
    while ie > 0 and phi[ie] < 0.999:
        ie -= 1
    yy = [0.0] + ylt[: ie + 1]
    pp = [0.0] + phi[: ie + 1]
    ds = th = 0.0
    for i in range(len(yy) - 1):
        dy = yy[i + 1] - yy[i]
        ds += 0.5 * ((1.0 - pp[i]) + (1.0 - pp[i + 1])) * dy
        th += 0.5 * (pp[i] * (1.0 - pp[i]) + pp[i + 1] * (1.0 - pp[i + 1])) * dy
    return ds / th, ue


def lin_interp(pts, x):
    """(value, in_span) by linear interpolation over (key, value) pairs.

    outside the span the nearest end value clamps in and in_span flags it,
    so no table cell ever carries an extrapolated reference silently.
    """
    sp = sorted(pts, key=lambda p: p[0])
    ks = [p[0] for p in sp]
    if x < ks[0]:
        return sp[0][1], False
    if x > ks[-1]:
        return sp[-1][1], False
    for i in range(len(sp) - 1):
        if ks[i] <= x <= ks[i + 1]:
            (k0, v0), (k1, v1) = sp[i], sp[i + 1]
            t = (x - k0) / (k1 - k0)
            return v0 + t * (v1 - v0), True
    return sp[-1][1], False  # unreachable given the bounds checks above


# ------------------------------------------------------- u* decomposition
LOG_WINDOW = (30.0, 300.0)  # same window the published diagnostics use
KAPPA, B_LOG = 0.41, 5.0  # canonical log-layer constants
FIT_TOL = 1e-12
FIT_MAX_ITERS = 60


def logfit_u_star(col, ys, seed):
    """least-squares log-layer amplitude in PHYSICAL units, fixed-point form.

    fits u = u*[(1/k) ln(y u*/nu) + B] over the window y u*/nu in
    LOG_WINDOW, with the window membership evaluated at the CURRENT iterate
    (so the point set is refreshed each pass) and the amplitude solved in
    closed form: u* <- sum(u_i g_i) / sum(g_i^2), g_i = (1/k)ln(y_i u*/nu)+B.
    iterated from `seed` to fixed point. unlike a bracketed golden section
    this has no endpoints to lock onto; certification on planted ground
    truth lives in table ustar_estimator_certification.csv.

    returns (u_star, rms_residual, npts_window).
    """
    u = float(seed)
    rms = float("nan")
    npts = 0
    for _ in range(FIT_MAX_ITERS):
        pts = [
            (y, uu) for y, uu in zip(ys, col) if LOG_WINDOW[0] <= y * u / NU <= LOG_WINDOW[1]
        ]
        npts = len(pts)
        if npts < 3:
            return float("nan"), float("nan"), npts
        num = den = 0.0
        for y, uu in pts:
            g = (1.0 / KAPPA) * math.log(y * u / NU) + B_LOG
            num += uu * g
            den += g * g
        u_new = num / den
        if den <= 0.0:
            return float("nan"), float("nan"), npts
        if abs(u_new - u) <= FIT_TOL * u:
            u = u_new
            break
        u = u_new
    ss = 0.0
    for y, uu in zip(ys, col):
        if LOG_WINDOW[0] <= y * u / NU <= LOG_WINDOW[1]:
            pred = u * ((1.0 / KAPPA) * math.log(y * u / NU) + B_LOG)
            ss += (pred - uu) ** 2
    rms = math.sqrt(ss / npts) if npts else float("nan")
    return u, rms, npts


def log_line_fit(pts_plus):
    """least-squares straight line u+ = m ln(y+) + b over the fit window.

    calibration check on staged references: a canonical log layer gives
    m = 1/kappa and b = B exactly; deviations say how much freedom the
    wall-shear estimator has when it is applied to a profile family.
    """
    win = [(yp, up) for yp, up in pts_plus if LOG_WINDOW[0] <= yp <= LOG_WINDOW[1]]
    n = len(win)
    if n < 3:
        return float("nan"), float("nan"), float("nan"), n
    sx = sy = sxx = sxy = 0.0
    for yp, up in win:
        lx = math.log(yp)
        sx += lx
        sy += up
        sxx += lx * lx
        sxy += lx * up
    den = n * sxx - sx * sx
    if den == 0.0:
        return float("nan"), float("nan"), float("nan"), n
    m = (n * sxy - sx * sy) / den
    b = (sy - m * sx) / n
    ss = sum((m * math.log(yp) + b - up) ** 2 for yp, up in win)
    return m, b, math.sqrt(ss / n), n


LAYER_TARGETS = (15.0, 30.0, 60.0, 100.0, 200.0, 300.0)


def synthetic_log_cert():
    """certify the logfit estimator on planted ground truth.

    plants the canonical log law on the sim's own y ladder at three u*
    values spanning the sim range, each tried from three seeds bracketing
    the truth (0.5x / 1.0x / 1.7x). the estimator must return the planted
    u* to solver tolerance from every seed; worst-case relative error over
    the whole matrix is the certified quantity.
    """
    ys_c, _, _ = load_inputs()
    rows = []
    for u_true in (4.7e-3, 6.6e-3, 9.5e-3):
        plant = [
            u_true * ((1.0 / KAPPA) * math.log(y * u_true / NU) + B_LOG) for y in ys_c
        ]
        for mult in (0.5, 1.0, 1.7):
            u_fit, rms, npts = logfit_u_star(plant, ys_c, u_true * mult)
            rows.append(
                {
                    "ustar_true": fmt(u_true),
                    "seed_multiplier": fmt(mult),
                    "ustar_fit": fmt(u_fit),
                    "rel_err_pct": fmt((u_fit / u_true - 1.0) * 100.0),
                    "rms_over_ustar": fmt(rms / u_true),
                    "npts_window": npts,
                }
            )
    return rows


# ------------------------------------------------------------ equilibrium
def equilibrium_state(x):
    """closed-form equilibrium trend of the Schlatter fit.

    taking cf = 0.024 Re_theta^(-1/4) as the equilibrium closure, von
    Karman dtheta/dx = cf/2 integrates analytically: with s = U theta / nu,
    s^(5/4) = 0.015 (U/nu) (x - X_LE). returns (theta_eq, dtheta_dx_eq).
    (an earlier RK4 prototype from a 1e-4 seed carried a ~3% startup
    artifact at the first station because the rhs diverges as theta -> 0;
    the closed form removes the stepper entirely.)
    """
    s = (0.015 * (UINF / NU) * (x - X_LE)) ** 0.8
    theta_eq = s * NU / UINF
    dtdx = 0.5 * SCHL_C * s**SCHL_P
    return theta_eq, dtdx


# ------------------------------------------------------------------ derive
def num(p, key):
    """typed accessor for the heterogeneous per-station mapping."""
    v = p[key]
    if isinstance(v, bool):
        raise TypeError(f"{key}: bool in numeric slot")
    if isinstance(v, (int, float)):
        return float(v)
    raise TypeError(f"{key}: not numeric ({type(v).__name__})")


def lst(p, key):
    v = p[key]
    if isinstance(v, list):
        return v
    raise TypeError(f"{key}: not a list ({type(v).__name__})")


def load_inputs():
    grid = read_csv("grid_wallnormals.csv")
    ys = [float(r["y_center"]) for r in grid]
    sts = read_csv("sim_stations_t6.csv")
    prof_rows = read_csv("sim_profiles_t6.csv")
    profs = {}
    for r in prof_rows:
        profs.setdefault((r["arm"], float(r["x"])), []).append((int(r["j"]), float(r["u"])))
    for key in profs:
        profs[key].sort()
    st_by = {(r["arm"], float(r["x"])): r for r in sts}
    return ys, profs, st_by


def derive():
    ys, profs, st_by = load_inputs()

    jaxa_files = [
        ("ref_jaxa_zpgtbl300.dat", 300.0),
        ("ref_jaxa_zpgtbl600.dat", 600.0),
        ("ref_jaxa_zpgtbl900.dat", 900.0),
        ("ref_jaxa_zpgtbl1000.dat", 1000.0),
    ]
    jaxa = {}
    jaxa_prof = {}
    for fname, _ in jaxa_files:
        rt, cf, prof = parse_jaxa(os.path.join(DATA, fname))
        h, ue = jaxa_profile_h(prof)
        jaxa[rt] = {"cf": cf, "h": h, "ue": ue}
        jaxa_prof[rt] = prof
    kth = {}
    kth_prof = {}
    for fname in ("ref_kth_li_re670_mean.txt", "ref_kth_li_re800_mean.txt"):
        d = parse_kth(os.path.join(DATA, fname))
        kth[d["re_theta"]] = d
        kth_prof[d["re_theta"]] = parse_kth_profile(os.path.join(DATA, fname))
    jaxa_pts = sorted(jaxa.keys())
    kth_pts = sorted(kth.keys())

    # ---- per-station quantities -------------------------------------
    per = {}
    for arm in ARMS:
        for x in STATIONS:
            col = [u for _, u in profs[(arm, x)]]
            st = st_by[(arm, x)]
            yy = [0.0] + ys
            uu = [0.0] + [u / UINF for u in col]
            ds_pub, th_pub = theta_published(col, ys)
            (ds_tp, th_tp), (ds_h, th_h) = _quad_rules(yy, uu)
            du = wall_du_replica(col, ys)
            cf_grad = cf_of_du(du)
            re_th_pub = RHO * UINF * th_pub / NU
            re_th_h = RHO * UINF * th_h / NU
            h_shape = ds_h / th_h if th_h != 0.0 else float("nan")
            umax = max(col) / UINF
            per[(arm, x)] = {
                "col": col,
                "cf_grad": cf_grad,
                "ds_pub": ds_pub,
                "th_pub": th_pub,
                "ds_tp": ds_tp,
                "th_tp": th_tp,
                "ds_h": ds_h,
                "th_h": th_h,
                "re_th_pub": re_th_pub,
                "re_th_h": re_th_h,
                "h_shape": h_shape,
                "umax": umax,
                "u_star_rec": float(st["u_star"]),
                "cf_rec": float(st["cf"]),
            }

    # ---- table: extraction cross-check ------------------------------
    # the stencil-width columns audit the two-point wall derivative against
    # wider polynomial reconstructions through the same frozen column:
    # 3pt = wall + first two centers, 4pt = wall + first three centers.
    ext_rows = []
    for arm in ARMS:
        ths_pub = [per[(arm, x)]["th_pub"] for x in STATIONS]
        ths_tp = [per[(arm, x)]["th_tp"] for x in STATIONS]
        ths_h = [per[(arm, x)]["th_h"] for x in STATIONS]
        for i, x in enumerate(STATIONS):
            p = per[(arm, x)]
            col = p["col"]
            ci_pub = 2.0 * quad_derivative(STATIONS, ths_pub, x)
            ci_tp = 2.0 * quad_derivative(STATIONS, ths_tp, x)
            ci_h = 2.0 * quad_derivative(STATIONS, ths_h, x)
            du3 = lagrange_deriv_at_wall([(0.0, 0.0), (ys[0], col[0]), (ys[1], col[1])])
            du4 = lagrange_deriv_at_wall(
                [(0.0, 0.0), (ys[0], col[0]), (ys[1], col[1]), (ys[2], col[2])]
            )
            cf3 = cf_of_du(du3)
            cf4 = cf_of_du(du4)
            ext_rows.append(
                {
                    "arm": arm,
                    "x": fmt(x),
                    "cf_gradient": fmt(p["cf_grad"]),
                    "cf_receipt": fmt(p["cf_rec"]),
                    "cf_stencil3_ratio": fmt(cf3 / p["cf_grad"]),
                    "cf_stencil4_ratio": fmt(cf4 / p["cf_grad"]),
                    "theta_published": fmt(p["th_pub"]),
                    "theta_true_trap": fmt(p["th_tp"]),
                    "theta_hermite": fmt(p["th_h"]),
                    "cf_integral_published": fmt(ci_pub),
                    "cf_integral_true_trap": fmt(ci_tp),
                    "cf_integral_hermite": fmt(ci_h),
                    "ratio_grad_over_int_hermite": fmt(p["cf_grad"] / ci_h) if ci_h != 0.0 else "",
                    "re_theta_published": fmt(p["re_th_pub"]),
                    "re_theta_hermite": fmt(p["re_th_h"]),
                }
            )

    # ---- table: self-consistency vs the Schlatter fit ---------------
    sc_rows = []
    for arm in ARMS:
        for x in STATIONS:
            p = per[(arm, x)]
            fit_pub = SCHL_C * p["re_th_pub"] ** SCHL_P if p["re_th_pub"] > 0 else float("nan")
            fit_h = SCHL_C * p["re_th_h"] ** SCHL_P if p["re_th_h"] > 0 else float("nan")
            th_eq, dtdx_eq = equilibrium_state(x)
            sc_rows.append(
                {
                    "arm": arm,
                    "x": fmt(x),
                    "re_theta_published": fmt(p["re_th_pub"]),
                    "resid_fit_at_published_pct": fmt((p["cf_grad"] / fit_pub - 1.0) * 100.0)
                    if fit_pub == fit_pub
                    else "",
                    "re_theta_hermite": fmt(p["re_th_h"]),
                    "resid_fit_at_hermite_pct": fmt((p["cf_grad"] / fit_h - 1.0) * 100.0)
                    if fit_h == fit_h
                    else "",
                    "theta_equilibrium": fmt(th_eq),
                    "theta_ratio_to_equilibrium_hermite": fmt(p["th_h"] / th_eq),
                    "dtheta_dx_equilibrium": fmt(dtdx_eq),
                    "cf_equilibrium_prediction": fmt(2.0 * dtdx_eq),
                    "resid_vs_equilibrium_pct": fmt((p["cf_grad"] / (2.0 * dtdx_eq) - 1.0) * 100.0),
                }
            )

    # ---- table: wall resolution --------------------------------------
    wr_rows = []
    for arm in ARMS:
        for x in STATIONS:
            p = per[(arm, x)]
            col = p["col"]
            us = p["u_star_rec"]
            # (kept for continuity of the wall-resolution columns below)
            yp0 = ys[0] * us / NU
            yp1 = ys[1] * us / NU
            up0 = col[0] / us
            up1 = col[1] / us
            d1 = [col[j + 1] - col[j] for j in range(5)]
            d2 = [col[j + 1] - 2.0 * col[j] + col[j - 1] for j in range(1, 5)]
            alt = max(abs(v) for v in d2) / (2.0 * max(abs(v) for v in d1))
            wr_rows.append(
                {
                    "arm": arm,
                    "x": fmt(x),
                    "yplus_first_cell": fmt(yp0),
                    "uplus_first_cell": fmt(up0),
                    "first_cell_linearity_dev_pct": fmt((up0 / yp0 - 1.0) * 100.0),
                    "yplus_second_cell": fmt(yp1),
                    "uplus_second_cell": fmt(up1),
                    "second_cell_linearity_dev_pct": fmt((up1 / yp1 - 1.0) * 100.0),
                    "nearwall_alternation_amp": fmt(alt),
                }
            )

    # ---- table: admissibility ----------------------------------------
    ad_rows = []
    for arm in ARMS:
        for x in STATIONS:
            p = per[(arm, x)]
            over = p["umax"] > UMAX_VALID
            sign_pub = "neg" if p["th_pub"] < 0 else ("zero" if p["th_pub"] == 0 else "pos")
            sign_tp = "neg" if p["th_tp"] < 0 else ("zero" if p["th_tp"] == 0 else "pos")
            sign_h = "neg" if p["th_h"] < 0 else ("zero" if p["th_h"] == 0 else "pos")
            verdict = "INADMISSIBLE" if over else "admissible"
            ad_rows.append(
                {
                    "arm": arm,
                    "x": fmt(x),
                    "max_u_over_uinf": fmt(p["umax"]),
                    "theta_sign_published": sign_pub,
                    "theta_sign_true_trap": sign_tp,
                    "theta_sign_hermite": sign_h,
                    "verdict_overshoot_rule": verdict,
                }
            )

    # ---- table: layer structure vs refs -------------------------------
    st_rows = []
    for arm in ARMS:
        for x in STATIONS:
            p = per[(arm, x)]
            rt = p["re_th_h"]
            hj, in_j = lin_interp([(k, jaxa[k]["h"]) for k in jaxa_pts], rt) if rt > 0 else (float("nan"), False)
            hk, in_k = (
                lin_interp([(k, kth[k]["h12"]) for k in kth_pts], rt) if rt > 0 else (float("nan"), False)
            )
            cfj, _ = lin_interp([(k, jaxa[k]["cf"]) for k in jaxa_pts], rt) if rt > 0 else (float("nan"), False)
            dstar_ref = hj * rt * NU / UINF if rt > 0 else float("nan")
            st_rows.append(
                {
                    "arm": arm,
                    "x": fmt(x),
                    "re_theta_hermite": fmt(rt),
                    "h_shape_hermite": fmt(p["h_shape"]),
                    "h_jaxa_interp": fmt(hj),
                    "h_jaxa_in_span": int(in_j),
                    "h_kth_interp": fmt(hk) if hk == hk else "",
                    "h_kth_in_span": int(in_k) if hk == hk else "",
                    "dstar_sim": fmt(p["ds_h"]),
                    "dstar_ref_at_same_theta": fmt(dstar_ref),
                    "dstar_ratio": fmt(p["ds_h"] / dstar_ref) if dstar_ref == dstar_ref and dstar_ref != 0 else "",
                    "cf_jaxa_interp": fmt(cfj) if cfj == cfj else "",
                    "cf_grad_over_jaxa_interp": fmt(p["cf_grad"] / cfj) if cfj == cfj and cfj != 0 else "",
                }
            )

    # ---- table: quadrature certification ------------------------------
    cert_rows = []

    def cert_case(name, fprof, exact_th, exact_ds, dytop):
        yy_c = [0.0] + ys
        uu_c = [0.0] + [fprof(y) for y in ys]
        # truncate where the analytic integral ends (profiles flat beyond)
        cut = len(yy_c)
        for i in range(1, len(yy_c)):
            if yy_c[i] > dytop:
                cut = i
                break
        if cut < len(yy_c):
            yy_c = yy_c[:cut] + [dytop]
            uu_c = uu_c[:cut] + [fprof(dytop)]
        ds_p, th_p = theta_published([fprof(y) * UINF for y in yy_c[1:]], yy_c[1:])
        (ds_t, th_t), (ds_hh, th_hh) = _quad_rules(yy_c, uu_c)
        cert_rows.append(
            {
                "test": name,
                "quantity": "theta",
                "exact": fmt(exact_th),
                "published_rule_rel_err_pct": fmt((th_p / exact_th - 1.0) * 100.0),
                "true_trap_rel_err_pct": fmt((th_t / exact_th - 1.0) * 100.0),
                "hermite_rel_err_pct": fmt((th_hh / exact_th - 1.0) * 100.0),
            }
        )
        cert_rows.append(
            {
                "test": name,
                "quantity": "dstar",
                "exact": fmt(exact_ds),
                "published_rule_rel_err_pct": fmt((ds_p / exact_ds - 1.0) * 100.0),
                "true_trap_rel_err_pct": fmt((ds_t / exact_ds - 1.0) * 100.0),
                "hermite_rel_err_pct": fmt((ds_hh / exact_ds - 1.0) * 100.0),
            }
        )

    # test A: one-seventh power law, delta = 0.05 (contained in the domain)
    delta_a = 0.05

    def f_pow(y):
        return (min(y, delta_a) / delta_a) ** (1.0 / 7.0) if y < delta_a else 1.0

    cert_case("power_law_1_7_delta_0.05", f_pow, 7.0 / 72.0 * delta_a, delta_a / 8.0, delta_a)

    # test B: exponential mean, a = 0.05 (contained)
    a_b = 0.05
    L = max(ys)

    def f_exp(y):
        return 1.0 - math.exp(-y / a_b)

    ds_ex_b = a_b * (1.0 - math.exp(-L / a_b))
    th_ex_b = a_b * (1.0 - math.exp(-L / a_b)) - 0.5 * a_b * (1.0 - math.exp(-2.0 * L / a_b))
    cert_case("exp_mean_a_0.05", f_exp, th_ex_b, ds_ex_b, L)

    # ---- table: u* estimator certification ---------------------------
    est_rows = synthetic_log_cert()

    # ---- table: log-layer shape of the staged references -------------
    # what the log-layer machinery may be asked of a profile family: the
    # fit window carries m = 1/kappa and b = B only where the log layer is
    # canonical. low-Re DNS layers are famously NOT perfectly canonical, so
    # this calibrates how much freedom a log-implied u* estimate has before
    # any sim row is compared against it.
    decomp_rows = []
    ref_defs = [
        ("jaxa", rt, jaxa[rt]["cf"], jaxa_prof[rt]) for rt in sorted(jaxa_prof)
    ] + [("kth", rt, kth[rt]["cf"], kth_prof[rt]) for rt in sorted(kth_prof)]
    for src, rt_src, cf_src, pts in ref_defs:
        m, b, rms, nwin = log_line_fit(pts)
        win_vals = [up for yp, up in pts if LOG_WINDOW[0] <= yp <= LOG_WINDOW[1]]
        mean_up = sum(win_vals) / len(win_vals)
        decomp_rows.append(
            {
                "source": src,
                "re_theta_source": fmt(rt_src),
                "cf_provided": fmt(cf_src),
                "logfit_slope_m": fmt(m),
                "inv_kappa_canonical": fmt(1.0 / KAPPA),
                "slope_ratio_to_canonical": fmt(m * KAPPA),
                "logfit_intercept_b": fmt(b),
                "b_canonical": fmt(B_LOG),
                "rms_over_mean_uplus": fmt(rms / mean_up),
                "npts_window": nwin,
            }
        )

    # ---- table: wall-shear route split on the sim columns ------------
    # route A = the solver's two-point wall derivative (the receipt cf);
    # route B = self-consistent log-window fit over the same frozen column
    # at the SAME canonical constants (certified above). both routes read
    # the same data; any divergence is wall-treatment structure, not noise.
    # plus the matched-y+ deficit of the sim layer against the two refs at
    # their own inner scaling, which isolates WHERE the profile differs.
    ws_rows = []
    for arm in ARMS:
        for x in STATIONS:
            p = per[(arm, x)]
            col = lst(p, "col")
            us_rec = num(p, "u_star_rec")
            cf_rec = num(p, "cf_rec")
            seed = math.sqrt(max(cf_rec, 1e-30) / 2.0)
            u_fit, rms, npts = logfit_u_star(col, ys, seed)
            cf_fit = 2.0 * RHO * u_fit**2 / (RHO * UINF * UINF)
            ws_rows.append(
                {
                    "arm": arm,
                    "x": fmt(x),
                    "ustar_wallgrad": fmt(us_rec),
                    "ustar_logfit": fmt(u_fit),
                    "ratio_logfit_over_wallgrad": fmt(u_fit / us_rec),
                    "cf_wallgrad": fmt(cf_rec),
                    "cf_logfit": fmt(cf_fit),
                    "cf_ratio_logfit_over_wallgrad": fmt(cf_fit / cf_rec),
                    "rms_residual_over_ustar": fmt(rms / u_fit),
                    "npts_window": npts,
                }
            )

    # ---- table: matched-y+ layer structure ---------------------------
    # sim u+ at targets, scaled by the receipt u*, against both refs' own
    # published profiles at their own y+. tells whether the sim log layer
    # is structurally displaced (wrong slope) or amplitude-deficient.
    lay_rows = []
    sim_ladder = {}
    for arm in ARMS:
        for x in STATIONS:
            us_rec = num(per[(arm, x)], "u_star_rec")
            col = lst(per[(arm, x)], "col")
            ups = [(y * us_rec / NU, uu / us_rec) for y, uu in zip(ys, col)]
            row = {"source": f"sim_{arm}", "x": fmt(x)}
            for t in LAYER_TARGETS:
                v, _ = lin_interp(ups, t) if any(yp >= t for yp, _ in ups) else (float("nan"), False)
                row[f"uplus_at_yplus_{int(t)}"] = fmt(v)
            lay_rows.append(row)
    for src, rt_src, cf_src, pts in ref_defs:
        row = {"source": src, "x": fmt(rt_src)}
        for t in LAYER_TARGETS:
            v, _ = lin_interp(pts, t) if any(yp >= t for yp, _ in pts) else (float("nan"), False)
            row[f"uplus_at_yplus_{int(t)}"] = fmt(v)
        lay_rows.append(row)

    # ---- JAXA H method validation against the KTH provided H ----------
    # KTH H values are source-provided; the JAXA integration is validated
    # by interpolating the JAXA H curve at the KTH re_theta and comparing.
    val_rows = []
    for rt_k in kth_pts:
        h_j, in_sp = lin_interp([(k, jaxa[k]["h"]) for k in jaxa_pts], rt_k)
        h_k = kth[rt_k]["h12"]
        val_rows.append(
            {
                "re_theta": fmt(rt_k),
                "h_kth_provided": fmt(h_k),
                "h_jaxa_integrated_interp": fmt(h_j),
                "diff_pct": fmt((h_j / h_k - 1.0) * 100.0),
                "jaxa_span_covers": int(in_sp),
            }
        )

    return {
        "extraction_crosscheck": ("extraction_crosscheck.csv", ext_rows),
        "self_consistency": ("self_consistency.csv", sc_rows),
        "wall_resolution": ("wall_resolution.csv", wr_rows),
        "admissibility": ("admissibility.csv", ad_rows),
        "structure_vs_refs": ("structure_vs_refs.csv", st_rows),
        "quadrature_certification": ("quadrature_certification.csv", cert_rows),
        "ustar_estimator_certification": ("ustar_estimator_certification.csv", est_rows),
        "loglayer_shape_refs": ("loglayer_shape_refs.csv", decomp_rows),
        "wall_shear_routes": ("wall_shear_routes.csv", ws_rows),
        "layer_structure_matched_yplus": ("layer_structure_matched_yplus.csv", lay_rows),
        "jaxa_h_validation": ("jaxa_h_validation.csv", val_rows),
    }


TABLE_ORDER = (
    "extraction_crosscheck",
    "self_consistency",
    "wall_resolution",
    "admissibility",
    "structure_vs_refs",
    "quadrature_certification",
    "ustar_estimator_certification",
    "loglayer_shape_refs",
    "wall_shear_routes",
    "layer_structure_matched_yplus",
    "jaxa_h_validation",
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
    for key in TABLE_ORDER:
        fname, rows = tables[key]
        print(f"== {fname}")
        cols = list(rows[0].keys())
        print("  " + ",".join(cols))
        for r in rows:
            print("  " + ",".join(str(r[c]) for c in cols))
        print()


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--write", metavar="DIR", help="write the tables here")
    ap.add_argument("--quiet", action="store_true")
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