#!/usr/bin/env python3
"""the sweep summary gate: summary.csv shape + the self-check row.

the bounded runner-level CI hook 10-runner-design.md sanctions ("a
runner-level gate that verifies summary.csv's shape + self-check row is
the right CI hook"). it reads the committed sweep's summary.csv and its
self-check receipt and checks the batch contract, no march:

- summary.csv exists with the runner's header, one row per manifest
  variant, every status in the closed vocabulary
  (PASS/FAIL/SKIP/CRASH/TIMEOUT/BUDGET).
- the eps=4.0 self-check row is PASS, its notes carry the re-derivation
  verdict, and its thrust/Cf columns equal the committed case's headline
  numbers (11788 N, 1.2419): a sweep whose committed point does not
  re-derive is a broken sweep, and this gate is what keeps it broken-
  visible in CI.
- the eps=4.0 self-check receipt lists the nine thrust fields and the
  wall-duty fields as re-derived (== lines), and the design's named
  anchor (11788, 1.2419, 1.008) as MATCH.

stdlib only; exits non-zero on any violation.

usage:
    python3 tools/sweep_summary_gate.py
"""
from __future__ import annotations

import csv
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import sweep_runner as runner  # noqa: E402

SWEEP = Path(__file__).resolve().parents[1] / "cases" / "design-loop-seed" / "sweep" / "legs-eps"
SUMMARY = SWEEP / "summary.csv"
EXPECTED_HEADER = [
    "variant",
    "eps",
    "status",
    "wall_s",
    "gate_exit",
    "thrust_n",
    "thrust_coefficient",
    "wall_duty_mw",
    "fire_step",
    "notes",
]
EXPECTED_VARIANTS = ("eps3.5", "eps4.0", "eps6.0", "eps8.0", "eps10.0")
HEADLINE_THRUST = "11788.0"
HEADLINE_CF = "1.2419"

FAILURES = []


def check(name, ok, detail=""):
    print(("PASS " if ok else "FAIL ") + name + (f": {detail}" if detail else ""))
    if not ok:
        FAILURES.append(name)


def main():
    if not SUMMARY.exists():
        print(f"FAIL no summary.csv at {SUMMARY}")
        return 1
    with open(SUMMARY, newline="") as fh:
        rows = list(csv.DictReader(fh))
    header = list(rows[0].keys()) if rows else []
    check("summary header is the runner's fields", header == EXPECTED_HEADER, ",".join(header))
    names = [r["variant"] for r in rows]
    check("one row per variant", tuple(names) == EXPECTED_VARIANTS, ",".join(names))
    check(
        "every status in the closed vocabulary",
        all(r["status"] in runner.STATUS_VOCAB for r in rows),
        ",".join(f"{r['variant']}={r['status']}" for r in rows),
    )

    self_row = next((r for r in rows if r["variant"] == "eps4.0"), None)
    if self_row is None:
        print("FAIL no eps4.0 row")
        return 1
    check("the eps=4.0 self-check row is PASS", self_row["status"] == "PASS", self_row["status"])
    check(
        "the self-check re-derivation verdict is in the row",
        "self-check: RE-DERIVED" in self_row["notes"],
        self_row["notes"][:120],
    )
    check(
        "the self-check row carries the committed headline",
        self_row["thrust_n"] == HEADLINE_THRUST and self_row["thrust_coefficient"] == HEADLINE_CF,
        f"thrust {self_row['thrust_n']}, Cf {self_row['thrust_coefficient']}",
    )

    receipt = SWEEP / "eps4.0" / "receipts" / "self-check.txt"
    if not receipt.exists():
        print(f"FAIL no self-check receipt at {receipt}")
        return 1
    text = receipt.read_text()
    n_eq = text.count("  == ")
    check(
        "the receipt re-derives every gate field",
        n_eq >= len(runner.THRUST_FIELDS) + len(runner.DUTY_FIELDS),
        f"{n_eq} == lines",
    )
    check(
        "the receipt carries no mismatch",
        "!=" not in text and "MISMATCH" not in text,
    )
    check(
        "the design's named anchor matches",
        "MATCH" in text and "(11788, 1.2419, 1.008)" in text,
    )

    if FAILURES:
        print(f"SUMMARY GATE FAIL: {', '.join(FAILURES)}")
        return 1
    print("summary gate passed")
    return 0


if __name__ == "__main__":
    sys.exit(main())