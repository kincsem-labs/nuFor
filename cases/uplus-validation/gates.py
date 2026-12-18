#!/usr/bin/env python3
"""gate the u+ production-filter cross-check case (committed mode).

run from anywhere:

    python3 cases/uplus-validation/gates.py

the gate needs nothing but this directory: frozen receipts under data/,
derived tables under tables/, and analyze.py. no march artifacts, no
solver build.

checks, in order:

1. receipt integrity. every data/*.csv matches its md5 in
   MANIFEST.md5, so a silent edit to a frozen input turns the gate red
   instead of moving a published number.

2. bitwise reproduction. analyze.py rerun from the frozen data
   regenerates tables/*.csv byte-for-byte. a derived table that was
   hand-edited after freezing fails here.

3. the bounded findings the docs claim. these are the measurements
   behind the "experimental cross-check" section, asserted as MEASURED
   facts, not aspirations:

   a. profile admissibility split. the filtered arm holds physically
      admissible columns at all three stations (max u <= 1.02 U_inf and
      positive momentum thickness everywhere); the unfiltered arm holds
      admissible columns at exactly one station. the unfiltered
      downstream station x = 1.08375 carries theta < 0 (u overshoots the
      freestream by 30 percent inside the saturated checkerboard), which
      is the single hard fact that disqualifies its skin-friction
      reading. thresholds: the domain tops out at a supersonic-outflow
      boundary, so an interior column reading more than 2 percent above
      U_inf has leaked; a negative theta cannot support any comparison.

   b. band-score reduction. the canonical u+ band score of the filtered
      arm stays at most half the unfiltered arm's at every station
      (measured ratios 0.42 / 0.13 / 0.21 at t = 6.0). the factor two
      is deliberately loose so the gate pins the direction of the PR #30
      result without encoding its late-march noise floor.

   c. the analytic-line picture, honestly framed. the filtered arm's
      cf sits 10 to 25 percent ABOVE the ITTC-57 line at every station
      (measured +11.4 / +13.4 / +22.1 percent), a tight cluster; the
      unfiltered arm straddles the same line from 0.89 to 1.37 times it.
      the gate asserts both measured bands. what it does NOT assert:
      that either arm is "right" against correlations: T3A overlaps
      numerically but its shape factors (H >= 1.9) mark it
      transitional, and the Princeton Smith survey starts at
      Re_theta 4601, above the sim envelope. the in-band DNS
      comparison lives in check 4 below, not in this band claim.

   d. the arm-split envelope. filtered-vs-unfiltered cf differences stay
      inside [-12, +28] percent (measured +9.9 / +27.0 / -11.0 percent),
      matching the "up to ~20 percent late-march split" the research note
      reports, with the negative branch landing exactly on the station
      whose unfiltered profile is invalid.

4. the in-band DNS comparison (added when the low-Re fully-turbulent
   references got staged: JAXA ZPG-TBL Re_theta 300-1000, KTH Li et al.
   2009 Re_theta 670/800). matching key: the filtered arm's re_theta at
   each station (302.7 / 515.8 / 820.9, all inside the staged JAXA
   span), JAXA interpolated linearly in re_theta. asserted bounds, each
   mapped to its measured values:

   a. sign finding. BOTH arms sit above BOTH references at ALL THREE
      stations (every one of the six error columns strictly positive).
      the filtered arm's cf-over-JAXA error spans +36.5 .. +49.5
      percent (per station +40.4 / +36.5 / +49.5); asserted band
      [35, 51]. the unfiltered arm spans +7.5 .. +68.0 percent
      (+27.8 / +7.5 / +68.0); asserted band [7, 69].

   b. reference self-consistency, which is what licenses calling the
      JAXA curve a reference at all. source-provided JAXA C_f vs the
      Schlatter fit at its own re_theta measures -2.8 / -1.0 / -2.6 /
      -2.9 percent; asserted band [-3.5, +0.5]. KTH c_f vs the JAXA
      interpolation at the same re_theta measures -0.3 / +0.8 percent;
      asserted band [-1.5, +1.5]. two independent DNS groups agreeing
      within ~1 percent of each other.

   c. structural facts. every matched re_theta falls inside the staged
      JAXA span (no extrapolation, cf_jaxa never blank); the downstream
      station keeps a negative re_theta_off (inadmissible-profile
      marker, mirrors check 3a); the mid station is where the
      unfiltered error is minimal (its closeness to DNS is coincidence,
      not validation - that profile overshoots U_inf and is gated out
      by check 3a).

   what this gate does NOT assert: that the sim reproduces the DNS
   absolute level. it does not, by tens of percent, and the filter fix
   moved cf AWAY from the DNS at the one admissible unfiltered station.
   that residual belongs to the solver/model lane; the docs carry it.

usage:
    python3 gates.py            # run the checks
    python3 gates.py --verbose  # print the measured table rows too
"""

import csv
import hashlib
import importlib.util
import os
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data")
RESULTS = os.path.join(HERE, "tables")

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
    man = os.path.join(DATA, "MANIFEST.md5")
    if not os.path.exists(man):
        fail("data/MANIFEST.md5 missing")
        return
    listed = {}
    with open(man) as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            digest, name = line.split(maxsplit=1)
            listed[name.strip()] = digest.strip()
    for name, want in sorted(listed.items()):
        p = os.path.join(DATA, name)
        if not os.path.exists(p):
            fail(f"manifest lists {name} but the file is absent")
            continue
        got = md5_file(p)
        if got != want:
            fail(f"{name}: md5 {got} != manifest {want}")
    # every csv present on disk must also be listed
    for fn in sorted(os.listdir(DATA)):
        if fn.endswith(".csv") and fn not in listed:
            fail(f"data/{fn} is not covered by MANIFEST.md5")
    if not FAILS:
        ok(f"manifest: {len(listed)} receipts match their md5s")


def load_analyze():
    path = os.path.join(HERE, "analyze.py")
    spec = importlib.util.spec_from_file_location("uplus_analyze", path)
    if spec is None or spec.loader is None:
        fail(f"cannot load analyze.py from {path}")
        return None
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def check_reproduction(analyze_mod):
    tables = analyze_mod.derive()
    tmp = tempfile.mkdtemp(prefix="uplus-gate-")
    try:
        analyze_mod.write_tables(tables, tmp)
        for key in analyze_mod.TABLE_ORDER:
            fname = tables[key][0]
            a = os.path.join(tmp, fname)
            b = os.path.join(RESULTS, fname)
            if not os.path.exists(b):
                fail(f"tables/{fname} missing (regenerate: python3 analyze.py --write tables)")
                continue
            with open(a, "rb") as fa, open(b, "rb") as fb:
                if fa.read() != fb.read():
                    fail(f"tables/{fname} does not reproduce bitwise from the frozen data")
        if not any("reproduce" in f or "missing" in f for f in FAILS):
            ok("analyze.py reproduces every derived table bitwise")
    finally:
        for fn in os.listdir(tmp):
            os.remove(os.path.join(tmp, fn))
        os.rmdir(tmp)


def read_rows(name):
    with open(os.path.join(RESULTS, name), newline="") as f:
        return list(csv.DictReader(f))


def check_findings():
    env = {(r["arm"], r["x"]): r for r in read_rows("coverage_envelope.csv")}
    cmp_ = {r["x"]: r for r in read_rows("comparison_t6.csv")}
    with open(os.path.join(DATA, "sim_stations_t6.csv"), newline="") as f:
        st = {(r["arm"], float(r["x"])): r for r in csv.DictReader(f)}

    xs = sorted({float(k[1]) for k in env})

    # 3a. admissibility split
    on_valid = sum(1 for x in xs if env[("on", _xstr(x))]["profile_valid"] == "1")
    off_valid = sum(1 for x in xs if env[("off", _xstr(x))]["profile_valid"] == "1")
    if on_valid != 3:
        fail(f"filtered arm admissible at {on_valid}/3 stations, expected 3")
    if off_valid != 1:
        fail(f"unfiltered arm admissible at {off_valid}/3 stations, expected 1 (measured freeze)")
    worst = env[("off", _xstr(1.08375))]
    if float(worst["theta"]) >= 0.0:
        fail("unfiltered x=1.08375 theta no longer negative; the freeze drifted")
    if not FAILS:
        ok(f"admissibility split holds: filtered {on_valid}/3, unfiltered {off_valid}/3")

    # 3b. band-score reduction
    for x in xs:
        xo = _xstr(x)
        b_on = float(st[("on", x)]["u_score_band"])
        b_off = float(st[("off", x)]["u_score_band"])
        if b_on > 0.5 * b_off:
            fail(f"x={xo}: band score {b_on:.4f} not <= half of unfiltered {b_off:.4f}")
    if not any("band score" in f for f in FAILS):
        ok("band scores: filtered arm at most half the unfiltered at every station")

    # 3c. analytic-line bands
    for x in xs:
        r = cmp_[_xstr(x)]
        ratio_on = float(r["ratio_on_ittc57"])
        ratio_off = float(r["ratio_off_ittc57"])
        if not (1.10 <= ratio_on <= 1.25):
            fail(f"x={_xstr(x)}: filtered cf/ITTC57 = {ratio_on:.3f} outside measured band [1.10, 1.25]")
        if not (0.85 <= ratio_off <= 1.40):
            fail(f"x={_xstr(x)}: unfiltered cf/ITTC57 = {ratio_off:.3f} outside measured band [0.85, 1.40]")
    lo_off = min(float(cmp_[_xstr(x)]["ratio_off_ittc57"]) for x in xs)
    hi_off = max(float(cmp_[_xstr(x)]["ratio_off_ittc57"]) for x in xs)
    if not (lo_off <= 0.90 and hi_off >= 1.35):
        fail(f"unfiltered straddle band changed: [{lo_off:.3f}, {hi_off:.3f}]")
    if not any("cf/ITTC57" in f or "straddle" in f for f in FAILS):
        ok("analytic picture: filtered +11..22% over ITTC57 at every station, unfiltered straddles 0.89..1.37x")

    # 3d. arm-split envelope
    for x in xs:
        r = cmp_[_xstr(x)]
        split = (float(r["cf_on"]) / float(r["cf_off"]) - 1.0) * 100.0
        if not (-12.0 <= split <= 28.0):
            fail(f"x={_xstr(x)}: on/off split {split:+.1f}% outside measured envelope [-12, +28]")
    if not any("split" in f for f in FAILS):
        ok("arm split stays inside the measured [-12, +28]% envelope")


def check_inband():
    """check 4: the in-band DNS comparison (docstring item 4 maps every
    asserted bound to its measured value)."""
    ib = read_rows("inband_comparison.csv")
    summ = read_rows("inband_summary.csv")
    if len(ib) != 3 or len(summ) != 6:
        fail(f"inband tables wrong size: {len(ib)} stations, {len(summ)} refs")
        return

    # 4a. sign finding + bands: both arms above both references everywhere.
    before = len(FAILS)
    for r in ib:
        eo = float(r["rel_err_off_jaxa_pct"])
        en = float(r["rel_err_on_jaxa_pct"])
        es_o = float(r["rel_err_off_schl_pct"])
        es_n = float(r["rel_err_on_schl_pct"])
        if not (eo > 0 and en > 0 and es_o > 0 and es_n > 0):
            fail(f"x={r['x']}: an error column went non-positive; the sign finding broke")
        if not (35.0 <= en <= 51.0):
            fail(f"x={r['x']}: filtered cf-over-JAXA {en:+.1f}% outside band [35, 51]")
        if not (7.0 <= eo <= 69.0):
            fail(f"x={r['x']}: unfiltered cf-over-JAXA {eo:+.1f}% outside band [7, 69]")
    if len(FAILS) == before:
        ok("both arms sit above both in-band refs at all 3 stations (on +36..+49%, off +7..+68%)")

    # 4b. reference self-consistency.
    before = len(FAILS)
    jaxa_rows = [r for r in summ if r["ref_file"].startswith("ref_jaxa")]
    kth_rows = [r for r in summ if r["ref_file"].startswith("ref_kth")]
    if len(jaxa_rows) != 4 or len(kth_rows) != 2:
        fail(f"summary carries {len(jaxa_rows)} JAXA + {len(kth_rows)} KTH rows, expected 4+2")
    else:
        for r in jaxa_rows:
            e = float(r["rel_err_vs_schl_pct"])
            if not (-3.5 <= e <= 0.5):
                fail(f"{r['ref_file']}: C_f vs Schlatter {e:+.1f}% outside [-3.5, +0.5]")
        for r in kth_rows:
            e = float(r["rel_err_vs_jaxa_interp_pct"])
            if not (-1.5 <= e <= 1.5):
                fail(f"{r['ref_file']}: c_f vs JAXA interp {e:+.1f}% outside [-1.5, +1.5]")
    if len(FAILS) == before:
        ok("refs self-consistent: JAXA within 3% of Schlatter fit, KTH within 1% of JAXA")

    # 4c. structural facts: matched key always interpolable (never blank),
    # downstream keeps the inadmissible-profile marker, mid station carries
    # the minimal unfiltered error.
    if any(not r["cf_jaxa"] for r in ib):
        fail("a matched re_theta fell outside the staged JAXA span (blank cf_jaxa)")
    by_x = {r["x"]: r for r in ib}
    down = by_x[_xstr(1.08375)]
    if float(down["re_theta_off"]) >= 0.0:
        fail("downstream re_theta_off no longer negative; the freeze drifted")
    eo_min = min(ib, key=lambda r: float(r["rel_err_off_jaxa_pct"]))
    if eo_min["x"] != _xstr(0.59625):
        fail(f"minimal unfiltered-DNS error moved off the mid station: x={eo_min['x']}")
    env_off = {(r["arm"], r["x"]): r for r in read_rows("coverage_envelope.csv")}
    if env_off[("off", _xstr(0.59625))]["profile_valid"] != "0":
        fail("mid-station unfiltered profile became admissible; docstring caveat stale")
    if not any("JAXA span" in f or "re_theta_off" in f or "minimal" in f or "admissible" in f for f in FAILS):
        ok("structural: every match interpolated in-span; markers frozen as documented")


def _xstr(x):
    # match analyze.py's fmt() output used as table keys
    return f"{float(x):.9e}"


def main():
    verbose = "--verbose" in sys.argv
    analyze_mod = load_analyze()
    check_manifest()
    check_reproduction(analyze_mod)
    check_findings()
    check_inband()
    if verbose:
        for name in ("coverage_envelope.csv", "comparison_t6.csv", "settle_summary.csv"):
            print(f"-- tables/{name}")
            for row in read_rows(name):
                print("  ", row)
    if FAILS:
        for f in FAILS:
            print(f"FAIL {f}")
        return 1
    print("PASS uplus-validation")
    return 0


if __name__ == "__main__":
    sys.exit(main())