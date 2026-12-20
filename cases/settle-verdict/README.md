# settle-verdict

offline verdict tool over committed records. stdlib only, python 3.14, no solver changes.

## what this is

For ONE commissioned gap-study phase (cases/engine-roadmap-gaps/30-sequencing.md, P1):
reproduce the two committed "settled" verdicts over their recorded data, and prove the identical criterion reports UNSETTLED when the window is truncated. That is the yardstick the P3 in-loop settle detector will inherit.

## what it does NOT do

- does not run any march
- does not edit gates, cases, or the solver
- does not judge which observable should be the detector in P3 — that is the sequencing doc's decision
- does not promise a new contract — it ships the existing contract, re-derived, plus the truncated-window contrast

## how to run

```
python3 cases/settle-verdict/settle_verdict.py
```

exit 0 means both reproduced verdicts match the committed gates (bracket qualified, chamber-throat tail8 sonic qualifies, truncated window reports UNSETTLED). exit 1 means a committed record disagrees with the re-derivation — a stale record, in which case the report.json is printed to stdout and a human decides whether the gate or the record is wrong.

## cases reproduced

| case | record | source | criterion |
|---|---|---|---|
| engine-wall-bracket | cases/engine-wall-bracket/record/ + gates.json | cases/engine-wall-bracket/cross_leg_settlement.py | departure-from-adiabatic-reference, Bonferroni-corrected slope tolerance, declared 14-field joint window |
| chamber-throat | cases/chamber-throat/settled/history.csv | cases/engine-wall-bracket/stationarity.py | drift / noise / slope significance; tail8 window |

## source files read

- cases/engine-wall-bracket/cross_leg_settlement.py — assess, series_by_field, departures_from, judge, slope_tolerance_for
- cases/engine-wall-bracket/stationarity.py — MIN_WINDOW, ols_fit, bartlett_neffective, stationarity
- cases/engine-wall-bracket/gates.py — measure_one_leg_from_record, read_the_campaign, judge
- cases/engine-wall-bracket/record/manifest.json — 5 legs, 63 fields each, 318–320 duty rows each
- cases/engine-wall-bracket/gates.json — committed settlement_criterion block
- cases/chamber-throat/distill.py — SETTLED_SAMPLES=8
- cases/chamber-throat/settled/history.csv — 17 rows, sonic_mdot_kg_s, chamber_p_pa, chamber_T_k columns
- cases/chamber-throat/settled/settled.json — committed settled state, 8 settled samples, step 4223

## outputs

- report.json — machine-readable verdict per case, with committed vs reproduced side by side
- REPORT.md — one-page summary (below)
- SOURCES.md5 — md5 manifest of the new files
