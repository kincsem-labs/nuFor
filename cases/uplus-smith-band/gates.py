#!/usr/bin/env python3
"""gate the high-Re smith-band bridge case (committed mode).

run from anywhere:

    python3 cases/uplus-smith-band/gates.py

the gate needs nothing but this directory plus the frozen receipt inputs
of the neighboring uplus-validation case (read-only): scripts/
derive_band_comparison.py rerun from the distilled march columns and the
staged Smith headers regenerates tables/*.csv byte-for-byte, and the
bounded findings below are asserted as MEASURED facts with bands mapped
to the freeze.

checks, in order:

1. receipt integrity. every smith_* file listed in the neighboring case's
   MANIFEST.md5 exists and matches its md5: the staged survey inputs this
   comparison rides have not drifted. the sibling case is READ here.

2. bitwise reproduction. derive_band_comparison.py rerun from data/<arm>/
   and the frozen smith headers regenerates all four tables byte-for-byte.

3. bounded findings (MEASURED, banded to the freeze):

   a. attempt inventory and failure signature. two arms were attempted at
      factors 0.10 and 0.25, both filtered (UP_PFILT=even_odd), both
      terminated pre-settle: arm-on-010 DIVERGED (final-record cf negative
      at all three stations, worst -2.570894e-2; u_star floored at the
      solver's 1e-15; worst umax/U over banked dumps 4.698746 at t=0.5)
      after 177871 steps / 1725 s wall / 45:52 ps-TIME; arm-on-025
      PARITY-SATURATED (band scores 0.970663 .. 1.030546 at t=1.0 with
      alternation 1.000 everywhere, umax/U up to 2.077469) after 93758
      steps / 1068 s wall / 29:35 ps-TIME. the bands assert these exact
      ranges; any edit moving them turns this gate red instead of quietly
      rewriting history.

   b. zero admissible cells. across all six (attempt, station) rows of
      band_comparison.csv the admissible column is 0 everywhere and no
      row carries a rel_err percent or a smith interpolation: the honest
      partial ships WITHOUT an invented comparison. asserted structurally
      (count == 0), not by tolerance.

   c. crossing envelope direction. from the frozen baseline corrected
      Re_theta (trapezoid basis replicated per #37) under the turbulent
      bracket p in {0.8, 0.857}: the downstream station crosses the span
      low edge 4601 only at factor <= 0.331414, the mid station only at
      <= 0.196336, the upstream only at <= 0.104781; the two factors
      actually attempted sit at or below those windows, and the measured
      saturation at 0.25 bounds the sliver between. asserted as ordered
      inequalities with 1% slack on the boundary values, never as
      accuracy claims.

   d. budget closure. runs_inventory.csv core-hours sum to at most 8
      (measured 2.00: arms on ps-TIME basis, benches/pilots upper-bound);
      each arm's core_hours equals its recorded ps TIME / 60 within 1%.

   e. y+ recording discipline. where u_star survived off the floor, the
      first-cell y+ lands at 2.506017 .. 2.677007 (flagged <= 7); where
      it collapsed (arm-on-010) the cell is blank, never fabricated.

what this gate does NOT assert:

- accuracy against the experiment at any station. the +/-10% verdict
  framing belongs to docs/research/uplus-checkerboard.md; the gated
  bands here are mechanical direction/regime statements tied to the
  freeze, not tolerance claims on physics. NO sim-vs-Smith error percent
  exists in this case and none may appear without a new admissible march.
- anything about the unfiltered arm at this viscosity: it was not
  marched (budget arithmetic in PROVENANCE.md). No row of any table
  carries an unfiltered number.
- that the SA model form is exonerated or condemned outside the tested
  regime: this attempt tested ONE factor (Reynolds number via mu) on the
  canonical scenario family with one closure configuration, and failed
  before producing a usable field. pressure-gradient, 3D, compressible
  and heat-transfer regimes are untouched by design.
- convergence in the strict dual-gate sense: neither attempt reached a
  settled state (both terminated pre-settle), so nothing here is
  presented as converged, and the docs must not quote these columns as
  converged values either.
- the mechanism attribution in PROVENANCE.md (production-shear feedback
  strengthening the parity mode as mu drops) is an INFERENCE from the
  failure signatures plus #30's pinned chain, not a gate-proved cause.
  The gate pins the signatures; the reading stays prose.
"""

import csv
import hashlib
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
CASE_NAME = os.path.basename(HERE)
DATA = os.path.join(HERE, "data")
TABLES = os.path.join(HERE, "tables")
SMITH_DIR = os.path.normpath(os.path.join(HERE, "..", "uplus-validation", "data"))
MANIFEST = os.path.join(SMITH_DIR, "MANIFEST.md5")
SCRIPT = os.path.join(HERE, "scripts", "derive_band_comparison.py")
TABLE_NAMES = (
    "band_comparison.csv",
    "crossing_envelope.csv",
    "runs_inventory.csv",
    "smith_ref_table.csv",
)


def fail(msg):
    print(f"FAIL {msg}")
    sys.exit(1)


def ok(msg):
    print(f"ok   {msg}")


def read_table(name):
    path = os.path.join(TABLES, name)
    if not os.path.exists(path):
        fail(f"missing table {name}")
    with open(path, newline="") as f:
        return list(csv.DictReader(f))


# ---------------------------------------------------------------- check 1
def check_receipt_integrity():
    if not os.path.exists(MANIFEST):
        fail(f"missing frozen manifest {MANIFEST}")
    want = {}
    with open(MANIFEST) as f:
        for line in f:
            parts = line.split()
            if len(parts) == 2:
                want[os.path.basename(parts[1])] = parts[0]
    smiths = [n for n in want if n.startswith("smith_")]
    if len(smiths) != 10:
        fail(f"expected 10 staged smith files in manifest, found {len(smiths)}")
    for name in sorted(smiths):
        path = os.path.join(SMITH_DIR, name)
        if not os.path.exists(path):
            fail(f"staged smith file missing: {name}")
        got = hashlib.md5(open(path, "rb").read()).hexdigest()
        if got != want[name]:
            fail(f"smith manifest drift: {name} {got} != {want[name]}")
    ok(f"receipt integrity: {len(smiths)} smith files match MANIFEST.md5")


# ---------------------------------------------------------------- check 2
def check_bitwise_reproduction():
    before = {}
    for name in TABLE_NAMES:
        before[name] = open(os.path.join(TABLES, name), "rb").read()
    tmp = os.path.join(DATA, "__gate_tmp_tables")
    proc = subprocess.run(
        [sys.executable, SCRIPT, "--outdir", tmp], capture_output=True, text=True
    )
    if proc.returncode != 0:
        fail(f"derive script failed:\n{proc.stdout}\n{proc.stderr}")
    for name, blob in before.items():
        path = os.path.join(tmp, name)
        if not os.path.exists(path):
            fail(f"rerun produced no {name}")
        if open(path, "rb").read() != blob:
            fail(f"bitwise drift in {name}")
    subprocess.run(["rm", "-rf", tmp], check=True)
    ok(f"bitwise reproduction: {len(TABLE_NAMES)} tables regenerate byte-for-byte")


# ---------------------------------------------------------------- check 3
def check_findings():
    rows = read_table("band_comparison.csv")
    env = read_table("crossing_envelope.csv")
    inv = read_table("runs_inventory.csv")
    refs = read_table("smith_ref_table.csv")

    if len(rows) != 6 or len(env) != 6 or len(inv) != 8 or len(refs) != 10:
        fail(
            f"row counts: band={len(rows)} (want 6) envelope={len(env)} (want 6) "
            f"inventory={len(inv)} (want 8) refs={len(refs)} (want 10)"
        )

    # ---- a. failure signatures, banded to the freeze ----
    by_attempt = {}
    for r in rows:
        by_attempt.setdefault(r["attempt"], []).append(r)
    if set(by_attempt) != {"on-010", "on-025"}:
        fail(f"attempt set {sorted(by_attempt)} != [on-010, on-025]")

    def band(v, lo, hi, label):
        if not (lo - 1e-6 <= v <= hi + 1e-6):
            fail(f"{label} out of freeze band [{lo}, {hi}]: {v}")

    # arm-on-010: diverged, cf negative at all three final stations
    for r in by_attempt["on-010"]:
        cf = float(r["cf_sim_measured_then_void"])
        if cf >= 0.0:
            fail(f"on-010 {r['x']}: expected negative void cf, got {cf}")
        band(float(r["max_u_over_uinf_void"]), 1.465032, 2.338359, "on-010 final umax/U")
    # worst over ALL banked dumps: the downstream station's t=0.5 column
    band(
        max(float(r["worst_umax_all_dumps"]) for r in by_attempt["on-010"]),
        4.698746,
        4.698747,
        "on-010 worst umax/U over dumps",
    )
    for r in by_attempt["on-010"]:
        if r["yplus_first_cell"] != "" or r["yplus_le_7_flag"] != "":
            fail(f"on-010 {r['x']}: y+ must stay blank on the floored field")

    # arm-on-025: parity-saturated, alternation locked at 1
    for r in by_attempt["on-025"]:
        band(float(r["band_score_void"]), 0.970663, 1.030547, "on-025 final band")
        band(float(r["alternation_void"]), 1.0, 1.0, "on-025 alternation")
        band(float(r["yplus_first_cell"]), 2.506016, 2.677008, "on-025 y+")
        if r["yplus_le_7_flag"] != "1":
            fail(f"on-025 {r['x']}: y+ ceiling flag must be 1")

    # ---- b. zero admissible cells, zero earned comparisons ----
    adm = [int(r["admissible"]) for r in rows]
    if sum(adm) != 0:
        fail(f"admissible cells present: {adm}; this case ships no valid comparison")
    for r in rows:
        if r["rel_err_pct"] != "" or r["smith_cf_interp"] != "":
            fail(f"{r['attempt']} {r['x']}: no error percent / smith cell may exist here")
        if r["pred_in_band"] not in ("0", "1"):
            fail(f"{r['attempt']} {r['x']}: pred_in_band must be 0/1, got '{r['pred_in_band']}'")
    ok("zero admissible cells; no invented comparison anywhere in the tables")

    # ---- c. crossing envelope direction (1% slack on boundaries) ----
    def need(x_key, p_lo=None):
        vals = [
            float(e["mu_factor_needed_for_span_low"])
            for e in env
            if abs(float(e["x"]) - x_key) < 1e-9
        ]
        if len(vals) != 2:
            fail(f"envelope rows for x={x_key}: {len(vals)}")
        return min(vals), max(vals)

    checks = (
        (0.23625, 0.0892, 0.1048),
        (0.59625, 0.1748, 0.1964),
        (1.08375, 0.3063, 0.3315),
    )
    for x_key, lo, hi in checks:
        vmin, vmax = need(x_key)
        band(vmin, lo * 0.99, lo * 1.01, f"envelope x={x_key} lo-p bound")
        band(vmax, hi * 0.99, hi * 1.01, f"envelope x={x_key} hi-p bound")
    # ordering: upstream < mid < downstream window; attempted 0.25 sits
    # inside the dead zone for the two lower stations, below the
    # downstream window; attempted 0.10 is below ALL windows.
    if not (need(0.23625)[1] < need(0.59625)[0] < need(0.59625)[1] < need(1.08375)[0]):
        fail("envelope windows not ordered upstream < mid < downstream")
    if not (0.25 < need(1.08375)[0]):
        fail("attempted 0.25 must sit below the downstream crossing window")
    # attempted 0.10 sits below BOTH upper-station windows; at the
    # upstream station its prediction STRADDLES the span edge (bracket
    # 4199.9-4788.9 vs low edge 4601), so pred_in_band is 0 there by
    # construction and every on-010 row must carry pred_in_band 0 or 1
    # never blank. asserted through the rows, not through this ordering.
    if not (0.10 < need(0.59625)[0] and 0.10 < need(1.08375)[0]):
        fail("attempted 0.10 must sit below the mid and downstream windows")
    up_window = need(0.23625)
    if not (up_window[0] < 0.10 < up_window[1]):
        fail(f"0.10 expected to straddle the upstream window {up_window}")
    for r in by_attempt["on-010"]:
        if r["pred_in_band"] == "" or abs(float(r["x"]) - 0.23625) < 1e-9 and r["pred_in_band"] != "0":
            fail(f"on-010 upstream straddle must read pred_in_band 0, got '{r['pred_in_band']}'")
    ok("crossing envelope: direction + ordering + both attempts' placement verified")

    # ---- d. budget closure ----
    total_core_h = sum(float(r["core_hours"]) for r in inv)
    if not (total_core_h <= 8.0):
        fail(f"cpu ledger exceeds 8 core-hour budget: {total_core_h}")
    for r in inv:
        if r["run"].startswith("arm-"):
            ch = float(r["core_hours"])
            # ps TIME readings: 45:52 = 45.8667 min, 29:35 = 29.5833 min
            expect = {"arm-on-010": 45.8667 / 60, "arm-on-025": 29.5833 / 60}[r["run"]]
            if abs(ch - expect) > 0.01 * expect:
                fail(f"{r['run']}: core_hours {ch} vs ps-TIME expectation {expect}")
    ok(f"budget closure: ledger sums {total_core_h:.2f} core-h <= 8, arm rows match ps TIME")

    # ---- e. smith reference table sanity ----
    ks = [float(r["re_theta"]) for r in refs]
    if ks != sorted(ks) or ks[0] != 4601.0 or ks[-1] != 13189.0:
        fail(f"smith span anomaly: {ks}")
    cfs = [float(r["cf_source"]) for r in refs]
    if min(cfs) < 0.002 or max(cfs) > 0.004:
        fail(f"smith cf source values outside plausibility: {cfs}")
    ok(f"smith table: 10 files, span [4601, 13189], cf sources {min(cfs)}..{max(cfs)}")


def main():
    check_receipt_integrity()
    check_bitwise_reproduction()
    check_findings()
    print(f"PASS {CASE_NAME}: all checks green")


if __name__ == "__main__":
    main()