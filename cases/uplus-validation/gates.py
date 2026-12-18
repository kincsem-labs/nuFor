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
      that either arm is "right". no staged reference is a fully
      turbulent ZPG plate inside the sim envelope (Re_theta 303 to 821):
      T3A overlaps numerically but its shape factors (H >= 1.9) and
      Blasius-tracking friction mark it transitional, and the Princeton
      Smith survey starts at Re_theta 4601. clustering near a
      correlation is not validation; the docs carry that caveat and this
      gate refuses to over-claim past it.

   d. the arm-split envelope. filtered-vs-unfiltered cf differences stay
      inside [-12, +28] percent (measured +9.9 / +27.0 / -11.0 percent),
      matching the "up to ~20 percent late-march split" the research note
      reports, with the negative branch landing exactly on the station
      whose unfiltered profile is invalid.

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


def _xstr(x):
    # match analyze.py's fmt() output used as table keys
    return f"{float(x):.9e}"


def main():
    verbose = "--verbose" in sys.argv
    analyze_mod = load_analyze()
    check_manifest()
    check_reproduction(analyze_mod)
    check_findings()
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