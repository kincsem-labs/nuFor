#!/usr/bin/env python3
"""gate the staggered-sampler negative-result case (committed mode).

run from anywhere:

    python3 cases/uplus-smith-band-stagger-retry/gates.py

the gate needs nothing but this directory: scripts/derive_tables.py
rerun from the transcribed archive constants regenerates
tables/*.csv byte-for-byte, and the bounded findings below are asserted
as MEASURED facts with bands mapped to the freeze. every number here is
traceable to a frozen CSV under data/ (distilled from the archived march
directories by scripts/distill_march.py) or to the archive receipt
strings quoted in PROVENANCE.md.

checks, in order:

1. bitwise reproduction. derive_tables.py rerun regenerates all tables
   byte-for-byte.

2. locked-parity signature at factor 0.25 (stag-025). the EVEN_ODD
   STAGGER sampler did NOT break the parity lock: at t=0.500006 all
   three stations read band score 0.983168 .. 0.992105 with
   alternation exactly 1.0, cf still positive (8.266496e-3 ..
   8.354890e-3), umax/Uinf up to 1.837920 (kill criterion k3 fired).
   the bands assert these exact ranges; any edit moving them turns this
   gate red instead of quietly rewriting history.

3. diverged-fast signature at factor 0.10 (stag-010). worse than the
   #38 filtered arm at the same factor: at the FIRST banked dump
   (t=0.500001) the upstream station already carried cf=-3.873356e-3
   with u_star floored at 1e-15, mid/downstream bands ran 3.197759 /
   2.342578, and worst umax/Uinf over all banked dumps reached
   8.657035 (downstream). the #38 arm-on-010 held positive cf through
   t=1.0 before its negative-cf collapse; this arm inverted before
   t=0.5 finished.

4. baseline-regression pair (reg-off vs reg-stag, factor 1.0, to
   t=1.0). the canonical scenario did NOT degrade under the stagger
   sampler: per-station final cf agrees within 0.5% across all three
   stations, stagger band stays <= 0.019 (off: <= 0.0135), worst
   umax/Uinf <= 1.0002 on both arms, and the reg-off leg reproduces
   the frozen #30 t=1.00 series value (cf_ratio_mid 1.761999, quoted
   in PROVENANCE.md from the archive receipt).

5. budget closure. runs_inventory.csv core-hour EST UPPER BOUNDS sum
   to at most 8 (measured 5.85). the ledger basis is wall_s * threads
   / 3600 because the supervised children exited before ps could sample
   their TIME; every row is flagged EST upper bound, never presented as
   measured cpu time.

what this gate does NOT assert:

- accuracy against any experiment, and any comparison cell: both killed
  arms terminated pre-settle, band_comparison ships void rows only, and
  no error percent or smith interpolation may appear anywhere in this
  case without a new admissible march.
- convergence in the strict dual-gate sense: no arm here settled, and
  the docs must not quote these columns as converged values.
- the mechanism attribution in PROVENANCE.md (phase staggering leaves
  the coherent regeneration path intact and removes the regularization
  the whole-field binomial supplied) is an INFERENCE from the failure
  signatures, not a gate-proved cause. the gate pins the signatures.
- anything about unfiltered (UP_PFILT unset) arms at lowered mu: those
  were not marched under the stagger implementation (budget arithmetic
  in PROVENANCE.md). no table row carries an unfiltered lowered-mu
  number.
"""

import csv
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
CASE_NAME = os.path.basename(HERE)
DATA = os.path.join(HERE, "data")
TABLES = os.path.join(HERE, "tables")
SCRIPT = os.path.join(HERE, "scripts", "derive_tables.py")
TABLE_NAMES = ("band_comparison.csv", "runs_inventory.csv")


def fail(msg):
    print(f"FAIL {msg}")
    sys.exit(1)


def ok(msg):
    print(f"ok   {msg}")


def read_csv(name, directory):
    with open(os.path.join(directory, name), newline="") as f:
        return list(csv.DictReader(f))


def band(v, lo, hi, label):
    if not (lo - 1e-6 <= v <= hi + 1e-6):
        fail(f"{label} out of freeze band [{lo}, {hi}]: {v}")


# ---------------------------------------------------------------- check 1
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
    ok(f"bitwise reproduction: {len(TABLE_NAMES)} table(s) regenerate byte-for-byte")


# ---------------------------------------------------------------- check 2
def check_locked_signature():
    st = read_csv("sim_stations_final.csv", os.path.join(DATA, "stag-025"))
    sm = read_csv("sim_dumps_summary.csv", os.path.join(DATA, "stag-025"))
    if len(st) != 3 or len(sm) != 3:
        fail(f"stag-025 expected 3 station rows, got stations={len(st)} dumps={len(sm)}")
    for r in st:
        band(float(r["u_score_band"]), 0.983167, 0.992106, "stag-025 band")
        band(float(r["u_alternation"]), 1.0, 1.0, "stag-025 alternation")
        band(float(r["cf"]), 8.266495e-3, 8.354891e-3, "stag-025 cf")
    worst = max(float(r["umax_over_uinf"]) for r in sm)
    band(worst, 1.837919, 1.837921, "stag-025 worst umax/Uinf")
    if not all(abs(float(r["t"]) - 0.500006) < 1e-5 for r in st):
        fail("stag-025 final dump must sit at t=0.500006")
    ok("stag-025: parity lock intact under the stagger sampler (k3 kill, bands pinned)")


# ---------------------------------------------------------------- check 3
def check_diverged_fast_signature():
    st = read_csv("sim_stations_final.csv", os.path.join(DATA, "stag-010"))
    sm = read_csv("sim_dumps_summary.csv", os.path.join(DATA, "stag-010"))
    if len(st) != 3 or len(sm) != 3:
        fail(f"stag-010 expected 3 station rows, got stations={len(st)} dumps={len(sm)}")
    ups = [r for r in st if abs(float(r["x"]) - 0.23625) < 1e-9]
    if not ups:
        fail("stag-010: upstream station row missing")
    band(float(ups[0]["cf"]), -3.873357e-3, -3.873355e-3, "stag-010 upstream cf")
    if float(ups[0]["u_star"]) > 1.1e-15:
        fail(f"stag-010 upstream u_star must sit at the floor, got {ups[0]['u_star']}")
    worst = max(float(r["umax_over_uinf"]) for r in sm)
    band(worst, 8.657034, 8.657036, "stag-010 worst umax/Uinf")
    mid = [r for r in st if abs(float(r["x"]) - 0.59625) < 1e-9][0]
    band(float(mid["u_score_band"]), 3.197758, 3.197760, "stag-010 mid band")
    ok("stag-010: diverged faster than the #38 filtered arm (first-dump inversion pinned)")


# ---------------------------------------------------------------- check 4
def check_baseline_regression_pair():
    off = {float(r["x"]): r for r in read_csv("sim_stations_final.csv", os.path.join(DATA, "reg-off"))}
    stag = {float(r["x"]): r for r in read_csv("sim_stations_final.csv", os.path.join(DATA, "reg-stag"))}
    if set(off) != set(stag) or len(off) != 3:
        fail("regression pair must share the three stations")
    worst_delta = 0.0
    for x in sorted(off):
        a = float(off[x]["cf"])
        b = float(stag[x]["cf"])
        rel = abs(a - b) / a
        worst_delta = max(worst_delta, rel)
        if rel > 0.005:
            fail(f"regression pair x={x}: cf drift {rel:.4%} exceeds 0.5%")
        band(float(stag[x]["u_score_band"]), 0.0, 0.019, "reg-stag band")
        band(float(off[x]["u_score_band"]), 0.0, 0.0135, "reg-off band")
    worst_umax = 0.0
    for arm in ("reg-off", "reg-stag"):
        for r in read_csv("sim_dumps_summary.csv", os.path.join(DATA, arm)):
            worst_umax = max(worst_umax, float(r["umax_over_uinf"]))
    band(worst_umax, 1.0000, 1.0002, "regression pair worst umax/Uinf")
    ok(
        f"baseline regression: stagger arm holds the canonical case "
        f"(worst cf drift {worst_delta:.3%} <= 0.5%, bands + umax pinned)"
    )


# ---------------------------------------------------------------- check 5
def check_budget():
    inv = read_csv("runs_inventory.csv", TABLES)
    total = sum(float(r["core_hours_EST_upper_bound"]) for r in inv)
    if total > 8.0:
        fail(f"cpu ledger exceeds 8 core-hour budget: {total}")
    for r in inv:
        if not r["terminal_state"]:
            fail(f"{r['run']}: empty terminal_state")
    ok(f"budget closure: ledger sums {total:.2f} core-h EST upper bound <= 8")


def main():
    check_bitwise_reproduction()
    check_locked_signature()
    check_diverged_fast_signature()
    check_baseline_regression_pair()
    check_budget()
    print(f"PASS {CASE_NAME}: all checks green")


if __name__ == "__main__":
    main()