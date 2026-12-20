#!/usr/bin/env python3
"""P4 engine-clustered-pilot: an analytic Rao/parabolic bell meridian.

This is the contour generator for the pilot case (cases/engine-clustered-pilot/):
it emits the dense meridian table, the 61+ vertex body polygon in the format
the chamber case.toml uses ([[x, r], ...] with the closure over the top), and
the eps/throat/exit summary print.

METHOD (citation-grade, do not invent numbers):
  Rao's optimum bell (approximate method): entrant arc R1 = 1.5 Rt (from
  theta -135 deg to -90 deg), then a 0.382 Rt arc from -90 deg to (theta_n - 90 deg),
  then a skewed parabola from the inflection point N to the exit point E,
  tangent to the throat curve and ending at wall angle theta_e.
  References:
    * NASA SP-8120, "Liquid rocket engine nozzles" (July 1976) - theta_n/theta_e
      tables vs expansion ratio at 60/70/80/90/100% bell length, page 15.
    * G.V.R. Rao, "Exhaust nozzle contour for optimum thrust", J. Propulsion
      28(6):377-382 (1958) - the optimum-thrust method the bell approximates.
    * G.V.R. Rao, "Approximation of optimum thrust nozzle contours",
      J. American Rocket Society 30(6) (1960) - the parabolic approximation.
    * NASA TR-3646 (1983) - perfect bell curves for eps 10..6100 at gamma 1.2
      (cross-check; tables here are Rao/SP-8120, not MoC).

  The first-arc radius (1.5 Rt), the second-arc radius (0.382 Rt), the
  throat angle range, and the 0.80-of-15-degree-conical length are the
  Rao/SP-8120 defaults (Newlands summary; NASA SP-8120 section 2.1.2.1).

  theta_n and theta_e come from the digitised NASA SP-8120 page-15 table
  for 80% bell length (theta table 3.535..97.6) by linear interpolation in
  log(eps). The table is committed to the pilot directory so the run is
  reproducible offline; the source is cited in PROVENANCE.md.

WHY THIS SHAPE:
  The chamber-throat case (cases/chamber-throat/case.toml) uses a hand-sampled
  110-vertex polygon with eps ~= 2.0. The clustered-grid pilot needs a contour
  the full analytic machinery can carry: a Rao optimum bell at eps = 4.0 with
  the 0.80 bell length. The committed case is kept as the bit-neutrality
  control (it is NOT modified).

USAGE:
  python3 rao_gen.py
  Prints the eps/throat/exit summary and writes the polygon verts to stdout
  as a TOML line (61+ verts + closure). No network access is needed at run time.
"""
import math
import os

# ---- committed anchors (from cases/chamber-throat/case.toml) ----
RT = 0.020605          # committed throat radius (m)
RC = 0.099995          # committed chamber radius (m)
X_T = 0.14925          # committed throat x (m)

# ---- pilot parameters ----
EPS = 4.0               # area ratio (exit/throat); Rao tables have eps >= 3.5
L_FRAC = 0.80           # bell length as a fraction of the 15-deg conical nozzle
THETA_START_DEG = -135.0  # entrant arc start angle (typical; per Rao/SP-8120)
GAMMA = 1.2             # committed case gamma; the Rao tables assume gamma-independent shape

# ---- SP-8120 theta table, 80% bell length (digitised from page 15) ----
THETA_N_EPS = [
    3.536, 4.121, 4.609, 5.186, 5.851, 6.603, 7.450, 8.407, 9.487, 10.706,
    12.082, 13.635, 15.387, 17.365, 19.598, 22.010, 29.331, 33.103, 37.360,
    42.165, 46.638, 54.016, 63.475, 74.589, 85.650, 93.114,
]
THETA_N_DEG = [
    23.0205, 24.0854, 24.7986, 25.4976, 26.1865, 26.8415, 27.4657, 28.0348,
    28.5976, 29.1036, 29.6308, 30.1417, 30.6025, 31.0794, 31.4998, 31.9728,
    32.9176, 33.3363, 33.7648, 34.1576, 34.4712, 35.0195, 35.4920, 35.9769,
    36.4260, 36.6785,
]
THETA_E_EPS = [
    3.504, 3.675, 4.128, 4.636, 5.237, 5.915, 6.680, 7.545, 8.521, 9.622,
    10.867, 12.271, 13.857, 15.648, 17.671, 19.963, 22.431, 25.443, 28.730,
    32.441, 36.633, 41.365, 46.437, 54.916, 62.007, 69.518, 78.371, 90.299,
    97.629,
]
THETA_E_DEG = [
    16.1769, 15.8572, 15.1454, 14.5075, 13.8665, 13.3306, 12.8336, 12.3754,
    12.0159, 11.6860, 11.3293, 11.0572, 10.7818, 10.5275, 10.2359, 10.0154,
    9.8393, 9.5522, 9.3448, 9.1358, 8.8912, 8.7032, 8.5693, 8.3513, 8.2143,
    8.1192, 7.9416, 7.7803, 7.7126,
]


def interp_log_eps(eps, xs, ys):
    """Linear interpolation of ys at eps (xs are monotone eps, same length)."""
    if eps <= xs[0]:
        return ys[0]
    if eps >= xs[-1]:
        return ys[-1]
    for k in range(1, len(xs)):
        if eps <= xs[k]:
            t = (math.log(eps) - math.log(xs[k - 1])) / (math.log(xs[k]) - math.log(xs[k - 1]))
            return ys[k - 1] + t * (ys[k] - ys[k - 1])
    return ys[-1]


def entrant_arc(theta_start_deg, rt):
    """Entrant arc R1 = 1.5 Rt, from theta_start to -90 deg.

    Returns (x, y) in the throat-local frame (origin at the throat),
    ascending x (tip is at x < 0, throat at x = 0).
    """
    pts = []
    for i in range(300):
        th = math.radians(theta_start_deg + (-90.0 - theta_start_deg) * (i / 299.0))
        x = 1.5 * rt * math.cos(th)
        y = 1.5 * rt * math.sin(th) + 2.5 * rt
        pts.append((x, y))
    # the arc starts low (thick chamber, high radius) and ends at the throat
    # (theta=-90 -> y=Rt). It descends in radius as x increases.
    pts.sort(key=lambda p: p[0])
    return pts


def exit_arc(theta_n_deg, rt):
    """Exit arc R1 = 0.382 Rt, from -90 deg to (theta_n - 90 deg).

    Returns (x, y) in the throat-local frame, ascending x.
    """
    pts = []
    for i in range(200):
        th = math.radians(-90.0 + (theta_n_deg) * (i / 199.0))
        x = 0.382 * rt * math.cos(th)
        y = 0.382 * rt * math.sin(th) + 1.382 * rt
        pts.append((x, y))
    pts.sort(key=lambda p: p[0])
    return pts


def parabola(nx, ny, theta_n_deg, theta_e_deg, exit_x, exit_y):
    """The skewed-parabola bell from inflection point N to exit point E.

    N = the inflection point (inflection of the exit arc); E = exit point.
    The control point Q is placed on the line through N with slope tan(theta_n),
    so the parabola is tangent to the exit arc at N. Then the exit tangent at
    E has slope tan(theta_e). The curve is a quadratic Bézier. Ascending x.
    """
    m1 = math.tan(math.radians(theta_n_deg))
    m2 = math.tan(math.radians(theta_e_deg))
    # Q = N + k*(1, m1); Q must also satisfy the exit slope:
    # (E_y - Q_y)/(E_x - Q_x) = m2
    # E_y - (N_y + k*m1) = m2 * (E_x - (N_x + k))
    # E_y - N_y - k*m1 = m2*(E_x - N_x) - m2*k
    # k*(m2 - m1) = m2*(E_x - N_x) - (E_y - N_y)
    k = (m2 * (exit_x - nx) - (exit_y - ny)) / (m2 - m1)
    qx = nx + k
    qy = ny + k * m1
    pts = []
    for i in range(200):
        t = i / 199.0
        x = (1 - t) ** 2 * nx + 2 * (1 - t) * t * qx + t * t * exit_x
        y = (1 - t) ** 2 * ny + 2 * (1 - t) * t * qy + t * t * exit_y
        pts.append((x, y))
    pts.sort(key=lambda p: p[0])
    return pts


def main():
    theta_n = interp_log_eps(EPS, THETA_N_EPS, THETA_N_DEG)
    theta_e = interp_log_eps(EPS, THETA_E_EPS, THETA_E_DEG)

    re_ = math.sqrt(EPS) * RT
    # Rao: bell length = L_frac * cone length; the 15-degree conical nozzle
    # length for this expansion ratio is (sqrt(eps)-1)*Rt/tan(15deg).
    cone_len = (math.sqrt(EPS) - 1.0) * RT / math.tan(math.radians(15.0))
    bell_len = L_FRAC * cone_len
    x_e = X_T + bell_len

    # the exit arc's end point N (in the throat-local frame):
    end = exit_arc(theta_n, RT)
    n_local = end[-1]
    n_global = (X_T + n_local[0], n_local[1])

    # the parabola starts at N and ends at E (the exit point at x_e).
    bell_local = parabola(n_local[0], n_local[1], theta_n, theta_e, bell_len, re_)
    bell_global = [(x + X_T, y) for (x, y) in bell_local]

    # the entrant arc (throat-local) from theta_start to -90:
    ent_local = entrant_arc(THETA_START_DEG, RT)
    # tip of the entrant arc (lowest radius of the throat section):
    tip_local = ent_local[0]
    tip_global = (X_T + tip_local[0], tip_local[1])

    # the converging section: from (0, RC) to (tip_global), tangent to the
    # entrant arc at the tip (slope = dy/dx of the arc at theta_start).
    slope_tip = math.tan(math.radians(THETA_START_DEG))  # dy/dx along the arc at -135
    # Note: the arc parametrization x=1.5*Rt*cos(theta), y=1.5*Rt*sin(theta)+2.5*Rt gives
    # dy/dx = -cot(theta) = -1.0 at -135. The wall descends as x increases.
    slope_tip = -math.cos(math.radians(THETA_START_DEG)) / math.sin(math.radians(THETA_START_DEG))
    # the converging section: from (0, RC) to (tip_global_x, RC_tip), with
    # slope 0 at the chamber and slope slope_tip at the tip. Use a cubic Hermite.
    RC_tip = tip_global[1]
    dx = tip_global[0]
    dy_ = RC_tip - RC
    # y(s) = RC + a2*s^2 + a3*s^3, x(s) = dx*s
    # y(1) = RC_tip => a2 + a3 = dy_
    # dy/dx at s=1: dy/ds = 2*a2 + 3*a3; dx/ds = dx; dy/dx = (2*a2+3*a3)/dx = slope_tip
    # => 2*a2 + 3*a3 = slope_tip * dx
    # => a3 = (slope_tip*dx - 2*dy_)  [since a2 = dy_ - a3 => 2(dy_-a3)+3a3 = 2*dy_+a3 = slope_tip*dx]
    a3 = slope_tip * dx - 2 * dy_
    a2 = dy_ - a3
    conv = []
    for i in range(1, 120):
        s = i / 119.0
        x = dx * s
        y = RC + a2 * s * s + a3 * s * s * s
        conv.append((x, y))

    # merge: flat chamber -> converging section -> entrant arc -> exit arc -> bell.
    meridian = []
    meridian.append((0.0, RC))
    # the converging section's last point is the entrant arc's first point;
    # keep one of them, not both.
    meridian.extend(conv[:-1])
    # entrant arc: absolute frame
    ent_global = [(x + X_T, y) for (x, y) in ent_local]
    meridian.extend(ent_global)
    # exit arc (dropping the duplicate throat point)
    exit_global = [(x + X_T, y) for (x, y) in end[1:]]
    meridian.extend(exit_global)
    # bell (dropping the duplicate inflection point N)
    meridian.extend(bell_global[1:])

    # sanity checks
    assert all(meridian[i][0] < meridian[i + 1][0] for i in range(len(meridian) - 1)), \
        "meridian must be strictly increasing in x"
    r_min_idx = min(range(len(meridian)), key=lambda i: meridian[i][1])
    r_min = meridian[r_min_idx][1]
    r_max_end = meridian[-1][1]
    assert abs(r_min - RT) < 2.0e-3, f"the throat radius check failed: {r_min}"
    assert abs(r_max_end - re_) < 2.0e-3, f"the exit radius check failed: {r_max_end}"

    # the body polygon: 65 meridian verts + closure over the top.
    n_verts = 65
    verts = []
    for k in range(n_verts):
        idx = int(round(k * (len(meridian) - 1) / (n_verts - 1)))
        verts.append(meridian[idx])
    verts[-1] = meridian[-1]
    y_top = 0.100000  # match the chamber case's domain-top convention
    verts.append((x_e, y_top))
    verts.append((0.0, y_top))

    # print the summary
    print("# Rao/parabolic bell meridian (SP-8120 tables, 80% bell, eps=4.0)")
    print(f"# eps (area ratio)      = {EPS:.4f}")
    print(f"# bell length           = {bell_len:.6f} m   ({L_FRAC:.0%} of conical nozzle, cone_len {cone_len:.6f} m)")
    print(f"# throat radius         = {RT:.6f} m   at x = {X_T:.6f} m")
    print(f"# exit radius           = {re_:.6f} m   at x = {x_e:.6f} m")
    print(f"# theta_n (inflection)  = {theta_n:.4f} deg")
    print(f"# theta_e (exit)        = {theta_e:.4f} deg")
    print(f"# entrant arc start     = {THETA_START_DEG:.1f} deg")
    print(f"# meridian points       = {len(meridian)}")
    print(f"#   throat min radius   = {r_min:.6f} m (target {RT:.6f})")
    print(f"#   exit radius         = {r_max_end:.6f} m (target {re_:.6f})")
    print(f"# polygon verts         = {len(verts)}")
    print(f"# domain x1             = {x_e:.6f} m")
    print(f"# flat chamber          = x in [0, {tip_global[0]:.6f}], hermite-blend descent from r={RC:.6f} to r={RC_tip:.6f}")
    print(f"# entrant arc wall slope at tip = {slope_tip:.4f}")
    print()
    # the dense meridian table and the polygon, beside this script, the
    # way cases/nozzle-cdv/mesh_gen.py writes contour.csv + verts.txt.
    here = os.path.dirname(os.path.abspath(__file__))
    with open(os.path.join(here, "meridian.csv"), "w") as fh:
        fh.write("# dense Rao/parabolic bell meridian: x [m], r [m]\n")
        fh.write("# eps=4.0, Rt=0.020605 m @ x=0.149250 m, 80% bell\n")
        fh.write("x_m,r_m\n")
        for x, r in meridian:
            fh.write(f"{x:.9f},{r:.9f}\n")
    with open(os.path.join(here, "verts.toml"), "w") as fh:
        fh.write(
            "# the body polygon for case.toml ([[x, r], ...], closure over the top)\n"
        )
        fh.write("verts = [" + ", ".join(f"[{x:.6f}, {r:.6f}]" for x, r in verts) + "]\n")
    print("wrote meridian.csv and verts.toml beside this script")


if __name__ == "__main__":
    main()
