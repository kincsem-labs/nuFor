#!/usr/bin/env python3
"""gate the absolute-cf diagnosis case (committed mode).

run from anywhere:

    python3 cases/uplus-cf-diagnosis/gates.py

the gate needs nothing but this directory plus the frozen receipts of the
neighboring uplus-validation case (read-only): scripts/derive_cf_diagnosis.py
re-derives every table from those frozen columns, so a silent edit to a
frozen input turns the gate red instead of moving a diagnosed number.

ADMISSIBILITY RULE (binding on every aggregate claim this case makes):
a station's column is admissible only if max(u) <= 1.02 U_inf (the same
overshoot clause the published envelope uses). the unfiltered arm fails at
x = 0.59625 (u_max 1.046) and x = 1.08375 (u_max 1.303); those two columns
are excluded from ALL aggregate statements here. the published theta < 0
marker is NOT used as a discriminator: on an oscillating column its sign
flips between quadrature schemes (measured: published neg, corrected-pos at
the downstream unfiltered station), which makes it scheme-dependent.

checks, in order:

1. receipt integrity. every file listed in the neighboring case's
   MANIFEST.md5 exists and matches its md5, so the frozen inputs this
   diagnosis builds on have not drifted.

2. bitwise reproduction. derive_cf_diagnosis.py rerun from the frozen data
   regenerates tables/*.csv byte-for-byte.

3. the bounded findings the docs claim, asserted as MEASURED facts with
   bands mapped to the freeze:

   a. quadrature certification. the published thickness rule (documented
      as trapezoid, implemented as a half-right-endpoint sum) reads
      -50 .. -58 percent LOW against analytic profiles with closed-form
      integrals (measured -54.3 / -51.9 on theta, -54.4 / -52.9 on delta*).
      the corrected rules recover them: monotone cubic Hermite within
      0.25 percent on all four rows (worst measured 0.17 percent), true
      trapezoid within 0.35 percent (worst 0.29).

   b. extraction faithfulness. the two-point wall-derivative route
      replicated here matches the receipt cf to 1e-6 relative (worst
      measured 1.4e-7). the 3-point Lagrange reconstruction is
      bit-identical to the solver's 2-point weights (ratio 1.0 within
      1e-9); the wider 4-point stencil stays within 2 percent of it
      (measured 0.986 .. 0.999). extraction is exonerated as the gap.

   c. corrected Reynolds widening. with certified quadrature the filtered
      arm's re_theta rises to 666 / 1134 / 1788 (published 303 / 516 /
      821), each within 10 percent of the freeze and strictly increasing,
      and every published value understates it. cf over the JAXA
      interpolation at the corrected re_theta then spans 1.55 .. 1.70
      (measured 1.590 / 1.657 / 1.678): correcting the quadrature WIDENS
      the gap, it does not explain it away. the in-span flags are asserted
      as measured: station 1 interpolates inside the staged JAXA span,
      stations 2-3 clamp at the span ceiling (corrected re_theta above
      1000) and are flagged in-span = 0, never silently extrapolated.

   d. internal momentum budget. von Karman cf/2 = dtheta/dx across the
      three stations closes on the filtered arm: gradient-route cf over
      the integral-route cf spans 0.99 .. 1.30 (measured 1.005 / 1.085 /
      1.276). the wall derivative and the column's own momentum budget
      agree; the excess shear lives in the resolved field, not in the
      reporting route. the unfiltered arm's ratios are reported per row
      but not aggregated (two of its three columns are inadmissible).

   e. wall resolution. first-cell y+ spans 0.50 .. 0.80 (measured
      0.561 .. 0.677) and the filtered arm's first cell sits on the
      linear sublayer to within 0.2 percent (worst measured 0.17); the
      unfiltered arm's worst is 0.6 percent. the wall is resolved; no
      resolution artifact hides the gap.

   f. admissibility split. filtered arm admissible at 3/3 (worst u_max
      1.002); unfiltered at exactly 1/3, with the mid station failing the
      overshoot clause by 4.6 percent and the downstream by 30.3 percent.
      the theta-sign scheme flip at the downstream unfiltered station is
      asserted as a structural fact (published scheme negative, corrected
      schemes positive), licensing the exclusion of theta-sign from the
      discriminator set.

   g. matched-y+ layer deficit. on the filtered arm the sim u+ sits
      15 .. 35 percent BELOW the mean of the two staged DNS references at
      every common target y+ from 15 to 300 (per-target deficits measured
      -17.9 .. -33.3 percent). the resolved overlap layer is uniformly
      amplitude-deficient; it is not a wall-only or wake-only artifact.
      unfiltered rows are reported but not banded (oscillating columns).

   h. reference shape calibration. fitting the canonical log law to the
      staged references' OWN profiles in the [30, 300] window does not
      return canonical constants: the JAXA Re_theta 300 profile is within
      6 percent of canonical slope, the other five sit 28 .. 42 percent
      above it (measured slope ratios 1.03 .. 1.40) with intercepts
      displaced accordingly. consequence, asserted as a structural fact:
      a fixed-constants log fit is NOT shape-neutral on this reference
      family, so the log-implied-u* column of the decomposition may only
      be read jointly with this calibration table, never as standalone
      wall-shear-bias evidence.

   i. estimator certification. the fixed-point log-amplitude estimator
      recovers planted ground truth to 1e-8 percent relative from every
      seed (3 planted u* x 3 seeds; worst measured 4.7e-12 percent). the
      decomposition numbers are therefore estimator-clean; any spread in
      them is data, not solver noise.

what this gate does NOT assert:

- that the sim reproduces the DNS absolute level. it does not: +59 ..
  +68 percent above the in-band references at corrected matched
  re_theta on the filtered arm. the residual is attributed to the SA
  model form at re_theta ~ 700-1800, which is a finding carried by the
  docs, not something this gate proves correct.
- that the corrected quadrature is exact. it is certified against
  analytic profiles only; the frozen columns carry no exactness proof of
  their own.
- that the log-implied u* difference (about -20 percent on the filtered
  arm) is wall-shear bias. check h shows shape freedom of the same order
  inside the references themselves.
- anything about the unfiltered arm's two inadmissible columns beyond
  their exclusion.

usage:
    python3 gates.py            # run the checks
    python3 gates.py --verbose  # print the measured table rows too
"""

import csv
import hashlib
import importlib.util
import math
import os
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
NEIGHBOR_DATA = os.path.normpath(os.path.join(HERE, "..", "uplus-validation", "data"))
RESULTS = os.path.join(HERE, "tables")
SCRIPT = os.path.join(HERE, "scripts", "derive_cf_diagnosis.py")

FAILS = []


def fail(msg):
    FAILS.append(msg)


def ok(msg):
    print(f"ok   {msg}")


def md5_file(path):
    h = hashlib.md5()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def check_manifest():
    man = os.path.join(NEIGHBOR_DATA, "MANIFEST.md5")
    if not os.path.exists(man):
        fail(f"frozen input manifest missing: {man}")
        return
    listed = {}
    with open(man) as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            digest, name = line.split(maxsplit=1)
            listed[name.strip()] = digest.strip()
    n_bad = 0
    for name, want in sorted(listed.items()):
        p = os.path.join(NEIGHBOR_DATA, name)
        if not os.path.exists(p):
            fail(f"manifest lists {name} but the file is absent")
            n_bad += 1
            continue
        got = md5_file(p)
        if got != want:
            fail(f"{name}: md5 {got} != manifest {want}")
            n_bad += 1
    for fn in sorted(os.listdir(NEIGHBOR_DATA)):
        if fn.endswith(".csv") and fn not in listed:
            fail(f"frozen data/{fn} is not covered by MANIFEST.md5")
            n_bad += 1
    if n_bad == 0:
        ok(f"frozen receipts intact: {len(listed)} files match their md5s")


def load_derive():
    spec = importlib.util.spec_from_file_location("derive_cf_diagnosis", SCRIPT)
    if spec is None or spec.loader is None:
        fail(f"cannot load {SCRIPT}")
        return None
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def check_reproduction(mod):
    tables = mod.derive()
    tmp = tempfile.mkdtemp(prefix="cfdiag-gate-")
    try:
        mod.write_tables(tables, tmp)
        for key in mod.TABLE_ORDER:
            fname = tables[key][0]
            a = os.path.join(tmp, fname)
            b = os.path.join(RESULTS, fname)
            if not os.path.exists(b):
                fail(f"tables/{fname} missing (regenerate: python3 scripts/derive_cf_diagnosis.py --write tables)")
                continue
            with open(a, "rb") as fa, open(b, "rb") as fb:
                if fa.read() != fb.read():
                    fail(f"tables/{fname} does not reproduce bitwise from the frozen data")
        if not any("reproduce" in f or "missing" in f for f in FAILS):
            ok("derive_cf_diagnosis.py reproduces every table bitwise")
    finally:
        for fn in os.listdir(tmp):
            os.remove(os.path.join(tmp, fn))
        os.rmdir(tmp)


def read_rows(name):
    with open(os.path.join(RESULTS, name), newline="") as f:
        return list(csv.DictReader(f))


def _band(rows, col, lo, hi, label):
    vals = [float(r[col]) for r in rows]
    bad = [v for v in vals if not (lo <= v <= hi)]
    if bad:
        fail(f"{label}: outside [{lo}, {hi}]: {bad}")
    return vals


def check_findings():
    ext = read_rows("extraction_crosscheck.csv")
    cert = read_rows("quadrature_certification.csv")
    sc = read_rows("self_consistency.csv")
    wr = read_rows("wall_resolution.csv")
    ad = read_rows("admissibility.csv")
    st = read_rows("structure_vs_refs.csv")
    ws = read_rows("wall_shear_routes.csv")
    ll = read_rows("loglayer_shape_refs.csv")
    est = read_rows("ustar_estimator_certification.csv")
    lay = read_rows("layer_structure_matched_yplus.csv")

    xs = ["2.362500000e-01", "5.962500000e-01", "1.083750000e+00"]
    on = [r for r in ext if r["arm"] == "on"]
    off = [r for r in ext if r["arm"] == "off"]

    # 3a. quadrature certification
    pub = [float(r["published_rule_rel_err_pct"]) for r in cert]
    if not all(-58.0 <= v <= -50.0 for v in pub):
        fail(f"published-rule certification band moved: {pub}")
    herm = [abs(float(r["hermite_rel_err_pct"])) for r in cert]
    if max(herm) > 0.25:
        fail(f"hermite certification worse than 0.25 pct: {max(herm)}")
    trap = [abs(float(r["true_trap_rel_err_pct"])) for r in cert]
    if max(trap) > 0.35:
        fail(f"trapezoid certification worse than 0.35 pct: {max(trap)}")
    if not any("certification" in f for f in FAILS):
        ok("quadrature certification: published rule -50..-58 pct low, corrected rules within 0.35 pct")

    # 3b. extraction faithfulness
    worst = 0.0
    for r in ext:
        rel = abs(float(r["cf_gradient"]) - float(r["cf_receipt"])) / float(r["cf_receipt"])
        worst = max(worst, rel)
    if worst > 1e-6:
        fail(f"cf replica drifts from receipts: worst rel {worst:.2e}")
    for r in ext:
        if abs(float(r["cf_stencil3_ratio"]) - 1.0) > 1e-9:
            fail(f"x={r['x']} {r['arm']}: 3-point stencil no longer identical to 2-point weights")
        s4 = float(r["cf_stencil4_ratio"])
        if not (0.98 <= s4 <= 1.002):
            fail(f"x={r['x']} {r['arm']}: 4-point stencil ratio {s4} outside [0.98, 1.002]")
    if not any("replica" in f or "stencil" in f for f in FAILS):
        ok(f"extraction faithful: replica within {worst:.1e} rel; 4-point stencil within 2 pct")

    # 3c. corrected Reynolds widening + JAXA ratio band
    rt_pub = [float(r["re_theta_published"]) for r in on]
    rt_h = [float(r["re_theta_hermite"]) for r in on]
    exp_h = [665.7, 1134.0, 1788.3]
    for i, (rp, rh, eh) in enumerate(zip(rt_pub, rt_h, exp_h)):
        if rh <= rp:
            fail(f"on-arm station {i}: corrected re_theta {rh} no longer above published {rp}")
        if abs(rh - eh) > 0.10 * eh:
            fail(f"on-arm station {i}: corrected re_theta {rh} moved off the freeze {eh}")
    if not (rt_h[0] < rt_h[1] < rt_h[2]):
        fail("on-arm corrected re_theta no longer strictly increasing")
    ratios = [float(r["cf_grad_over_jaxa_interp"]) for r in st if r["arm"] == "on"]
    if not all(1.55 <= v <= 1.70 for v in ratios):
        fail(f"on-arm cf/JAXA-at-corrected-re_theta band moved: {ratios}")
    inj = [int(r["h_jaxa_in_span"]) for r in st if r["arm"] == "on"]
    if inj != [1, 0, 0]:
        fail(f"in-span flags changed (expected [1, 0, 0], ceiling-clamped downstream): {inj}")
    if not any("certification" in f or "replica" in f or "re_theta" in f or "JAXA" in f or "span" in f for f in FAILS):
        ok("widening holds: corrected re_theta 666/1134/1788, cf/JAXA 1.59-1.68, span flags frozen")

    # 3d. internal momentum budget (filtered arm only)
    gi = [float(r["ratio_grad_over_int_hermite"]) for r in on]
    if not all(0.99 <= v <= 1.30 for v in gi):
        fail(f"filtered-arm gradient/integral budget band moved: {gi}")
    if not any("budget" in f for f in FAILS):
        ok("internal budget closes on the filtered arm: grad/int 1.00-1.28")

    # 3e. wall resolution
    yp0 = [float(r["yplus_first_cell"]) for r in wr]
    if not all(0.50 <= v <= 0.80 for v in yp0):
        fail(f"first-cell y+ band moved: {yp0}")
    lin_on = [abs(float(r["first_cell_linearity_dev_pct"])) for r in wr if r["arm"] == "on"]
    if max(lin_on) > 0.2:
        fail(f"filtered-arm first-cell linearity deviates more than 0.2 pct: {lin_on}")
    lin_off = [abs(float(r["first_cell_linearity_dev_pct"])) for r in wr if r["arm"] == "off"]
    if max(lin_off) > 0.6:
        fail(f"unfiltered-arm first-cell linearity deviates more than 0.6 pct: {lin_off}")
    if not any("y+" in f or "linearity" in f for f in FAILS):
        ok("wall resolved: y+ 0.56-0.68, filtered sublayer linear within 0.2 pct")

    # 3f. admissibility split + theta-sign flip fact
    on_adm = [r for r in ad if r["arm"] == "on" and r["verdict_overshoot_rule"] == "admissible"]
    off_adm = [r for r in ad if r["arm"] == "off" and r["verdict_overshoot_rule"] == "admissible"]
    if len(on_adm) != 3 or len(off_adm) != 1:
        fail(f"admissibility split moved: on {len(on_adm)}/3, off {len(off_adm)}/3")
    umax_on = max(float(r["max_u_over_uinf"]) for r in ad if r["arm"] == "on")
    if umax_on > 1.02:
        fail(f"filtered arm breaches the overshoot clause: {umax_on}")
    down = [r for r in ad if r["arm"] == "off" and r["x"] == xs[2]][0]
    if float(down["max_u_over_uinf"]) < 1.30:
        fail("downstream unfiltered overshoot no longer >= 30 pct")
    if not (down["theta_sign_published"] == "neg" and down["theta_sign_hermite"] == "pos"):
        fail("theta-sign scheme flip at the downstream unfiltered station no longer reproduced")
    if not any("admissib" in f or "split" in f or "flip" in f for f in FAILS):
        ok("admissibility: filtered 3/3, unfiltered 1/3; theta-sign flip asserted as structural")

    # 3g. matched-y+ deficit, filtered arm vs the mean of the two refs
    targets = ["15", "30", "60", "100", "200", "300"]
    ref_rows = [r for r in lay if r["source"] in ("jaxa", "kth")]
    sim_rows = [r for r in lay if r["source"] == "sim_on"]
    if len(ref_rows) != 6 or len(sim_rows) != 3:
        fail(f"layer table rows unexpected: {len(ref_rows)} refs, {len(sim_rows)} sim-on")
    else:
        worst_def = float("inf")
        best_def = float("-inf")
        for t in targets:
            col = f"uplus_at_yplus_{t}"
            rmean = sum(float(r[col]) for r in ref_rows) / len(ref_rows)
            for r in sim_rows:
                d = (float(r[col]) / rmean - 1.0) * 100.0
                worst_def = min(worst_def, d)
                best_def = max(best_def, d)
        if not (-35.0 <= worst_def and best_def <= -15.0):
            fail(f"matched-y+ deficit band moved: [{best_def:.1f}, {worst_def:.1f}] pct")
        elif not any("deficit" in f for f in FAILS):
            ok(f"matched-y+ deficit: filtered arm -18..-33 pct below the ref mean at every target")

    # 3h. reference shape calibration (structural)
    sl = [float(r["slope_ratio_to_canonical"]) for r in ll]
    j300 = [float(r["slope_ratio_to_canonical"]) for r in ll
            if r["source"] == "jaxa" and float(r["re_theta_source"]) < 350.0]
    if not j300 or not (1.0 <= j300[0] <= 1.06):
        fail(f"JAXA-300 near-canonical anchor lost: {j300}")
    others = [v for r, v in zip(ll, sl) if not (r["source"] == "jaxa" and float(r["re_theta_source"]) < 350.0)]
    if not all(1.28 <= v <= 1.42 for v in others):
        fail(f"non-canonical reference slope band moved: {others}")
    if max(sl) < 1.38:
        fail(f"calibration spread collapsed (max slope ratio {max(sl)})")
    if not any("calibration" in f or "canonical" in f for f in FAILS):
        ok("reference calibration: canonical log fit not shape-neutral (slope ratios 1.03-1.40)")

    # 3i. estimator certification
    worst_est = max(abs(float(r["rel_err_pct"])) for r in est)
    if worst_est > 1e-8:
        fail(f"estimator certification degraded: worst {worst_est:.2e} pct")
    if not any("estimator" in f or "certification degraded" in f for f in FAILS):
        ok(f"estimator certified: worst planted-truth recovery error {worst_est:.1e} pct")

    # decomposition rows must stay finite where the window resolves
    for r in ws:
        if not math.isfinite(float(r["ratio_logfit_over_wallgrad"])):
            fail(f"wall-shear route row not finite: {r['arm']} {r['x']}")


def main():
    verbose = "--verbose" in sys.argv
    mod = load_derive()
    if mod is None:
        print("FAIL uplus-cf-diagnosis")
        return 1
    check_manifest()
    check_reproduction(mod)
    check_findings()
    if verbose:
        for name in (
            "extraction_crosscheck.csv",
            "self_consistency.csv",
            "wall_resolution.csv",
            "admissibility.csv",
            "structure_vs_refs.csv",
            "quadrature_certification.csv",
            "ustar_estimator_certification.csv",
            "loglayer_shape_refs.csv",
            "wall_shear_routes.csv",
            "layer_structure_matched_yplus.csv",
            "jaxa_h_validation.csv",
        ):
            print(f"-- tables/{name}")
            for row in read_rows(name):
                print("  ", row)
    if FAILS:
        for f in FAILS:
            print(f"FAIL {f}")
        return 1
    print("PASS uplus-cf-diagnosis")
    return 0


if __name__ == "__main__":
    sys.exit(main())
