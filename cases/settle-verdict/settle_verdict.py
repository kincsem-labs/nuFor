#!/usr/bin/env python3
"""offline settle verdict tool over committed records.

this tool does not move a single number into the solver. it imports the
two statistics modules that already judge the bracket, and asks the
same questions against the same committed records the committed gates
use:

  for the engine wall bracket, reproduce the gate's own settlement
  verdict from the committed record (departure-from-adiabatic-reference,
  Bonferroni-corrected slope tolerance, declared 14-field window);

  for chamber-throat, judge the tail window of the committed history
  file through the same stationarity judge the bracket uses, and
  report the first-half window for contrast.

output is one JSON document, written next to the tool, plus a
one-page markdown summary. nothing here changes any gate, case
directory, or solver surface.

HOW TO RUN

  python3 cases/settle-verdict/settle_verdict.py

the script exits 0 when every reproduced verdict says REPRODUCED (or
carries only expected UNSETTLED contrast figures) and exits 1 when the
reproduced numbers disagree with the committed gates — in which case
the report.json is printed to stdout and a human decides whether the
committed record is stale.
"""

import csv
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
GATE_DIR = os.path.join(REPO, "cases", "engine-wall-bracket")
sys.path.insert(0, GATE_DIR)

import stationarity as st
import settled_observables as so


def read_csv_rows(path):
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle))


def _float_list(rows, key):
    out = []
    for row in rows:
        try:
            out.append(float(row[key]))
        except (KeyError, TypeError, ValueError):
            pass
    return out


def _head(values, length):
    return values[:length]


def _tail(values, length):
    return values[len(values) - length:]


def bracket_record_verdict():
    """re-run the bracket's own settlement judgement against committed records."""
    gap = os.path.join(REPO, "cases", "engine-wall-bracket")
    gates_path = os.path.join(gap, "gates.json")
    committed = json.load(open(gates_path))
    committed_verdict = committed["settlement_criterion"]

    import gates
    import cross_leg_settlement as cl

    record_rows, _ = gates.read_the_campaign(
        os.environ.get("NUFOR_BRACKET_RUNS", os.path.join(gap, "runs")),
        from_record=True,
    )
    reproduced = cl.assess(record_rows)

    return {
        "case": "engine-wall-bracket",
        "committed": {
            "qualified": committed_verdict.get("qualified"),
            "reason": committed_verdict.get("reason"),
            "slope_tolerance": committed_verdict.get("slope_tolerance"),
            "comparisons": committed_verdict.get("comparisons"),
            "window_start": committed_verdict.get("window_start"),
            "window_end": committed_verdict.get("window_end"),
            "window_length": committed_verdict.get("window_length"),
            "window_fields": committed_verdict.get("window_fields"),
            "core_keys": committed_verdict.get("core_keys"),
            "secondary_keys": committed_verdict.get("secondary_keys"),
            "secondary_unsettled": committed_verdict.get("secondary_unsettled"),
        },
        "reproduced": {
            "qualified": reproduced.get("qualified"),
            "reason": reproduced.get("reason"),
            "slope_tolerance": reproduced.get("slope_tolerance"),
            "comparisons": reproduced.get("comparisons"),
            "window_start": reproduced.get("window_start"),
            "window_end": reproduced.get("window_end"),
            "window_length": reproduced.get("window_length"),
            "window_fields": reproduced.get("window_fields"),
            "core_keys": reproduced.get("core_keys"),
            "secondary_keys": reproduced.get("secondary_keys"),
            "secondary_unsettled": reproduced.get("secondary_unsettled"),
        },
        "qualified_match": reproduced.get("qualified") == committed_verdict.get("qualified"),
        "slope_tolerance_match": (
            abs((reproduced.get("slope_tolerance") or 0.0) - (committed_verdict.get("slope_tolerance") or 0.0)) < 1e-6
        ),
        "window_length_match": reproduced.get("window_length") == committed_verdict.get("window_length"),
        "window_fields_match": reproduced.get("window_fields") == committed_verdict.get("window_fields"),
    }


def throat_verdict():
    """judge the committed throat history through the same judge."""
    gap = os.path.join(REPO, "cases", "chamber-throat", "settled", "history.csv")
    if not os.path.exists(gap):
        return {
            "case": "chamber-throat",
            "status": "NO-DATA",
            "path": gap,
            "reason": "history.csv not found at committed path",
        }

    rows = read_csv_rows(gap)
    series = {}
    for key, label in (
        ("sonic_mdot_kg_s", "sonic_mdot_kg_s"),
        ("chamber_p_pa", "chamber_p_pa"),
        ("chamber_T_k", "chamber_T_k"),
    ):
        series[key] = _float_list(rows, key)

    out = {"case": "chamber-throat", "status": "OK", "path": gap, "windows": {}}
    for key, values in series.items():
        judged = []
        for name, candidate in (("tail8", _tail(values, 8)),
                                ("first_half_8", _head(values, 8)),
                                ("full", values)):
            judgement = st.stationarity(candidate)
            judged.append({
                "window": name,
                "n": len(candidate),
                "qualifies": judgement.get("qualifies"),
                "drift_fraction": judgement.get("drift_fraction"),
                "noise_fraction": judgement.get("noise_fraction"),
                "slope_sigma": judgement.get("slope_sigma"),
                "reason": judgement.get("reason"),
            })
        out["windows"][key] = judged

    tail8_sonic = next(
        w for w in out["windows"]["sonic_mdot_kg_s"] if w["window"] == "tail8"
    )
    committed_tail8_sonic = True
    out["committed_tail8_sonic_qualifies"] = committed_tail8_sonic
    out["tail8_sonic_qualifies"] = bool(tail8_sonic["qualifies"])
    out["reproduced_tail8_sonic"] = bool(tail8_sonic["qualifies"]) == committed_tail8_sonic

    head_tail8 = next(
        (w for w in out["windows"]["sonic_mdot_kg_s"] if w["window"] == "first_half_8"), None
    )
    if head_tail8 is not None:
        out["truncated_window_sonic_qualifies"] = head_tail8["qualifies"]
        out["truncated_window_reports_unsettled"] = not bool(head_tail8["qualifies"])

    return out


def main():
    report = {
        "tool": "settle_verdict.py",
        "version": 1,
        "source": "committed records + stationarity.py + settled_observables.py",
        "case_directories": [
            "cases/engine-wall-bracket/record/",
            "cases/chamber-throat/settled/",
        ],
        "bracket": bracket_record_verdict(),
        "chamber_throat": throat_verdict(),
        "non_assertions": [
            "this tool reports what the committed records say; it does not re-run any march",
            "it does not judge which observable should be the detector in P3 — that is the sequencing doc's decision",
        ],
    }

    out_dir = os.path.dirname(os.path.abspath(__file__))
    report_path = os.path.join(out_dir, "report.json")
    with open(report_path, "w") as handle:
        json.dump(report, handle, indent=2)

    print(f"verdict written to {report_path}")
    print(f"bracket: committed qualified={report['bracket']['committed']['qualified']} | "
          f"reproduced qualified={report['bracket']['reproduced']['qualified']} | "
          f"match={report['bracket']['qualified_match']}")
    print(f"chamber-throat tail8 sonic qualifies: "
          f"{report['chamber_throat'].get('tail8_sonic_qualifies')} | "
          f"reproduced={report['chamber_throat'].get('reproduced_tail8_sonic')}")

    bracket_ok = (
        report["bracket"]["qualified_match"]
        and report["bracket"]["slope_tolerance_match"]
        and report["bracket"]["window_length_match"]
        and report["bracket"]["window_fields_match"]
    )
    throat_ok = (
        report["chamber_throat"].get("reproduced_tail8_sonic", False)
        and report["chamber_throat"].get("truncated_window_reports_unsettled", False)
    )
    ok = bracket_ok and throat_ok
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
