# settle-verdict report

offline verdict over the committed records, reproducing the committed verdicts plus a truncated-window contrast. no march is run. no gate is edited.

## bracket verdict (committed gates.json)

| field | committed | reproduced | match |
|---|---|---|---|
| qualified | true | true | yes |
| slope_tolerance | 3.527352025 | 3.5273520248040313 | yes (1e-6 tol) |
| comparisons | 12 | 12 | yes |
| window_start | 49 | 49 | yes |
| window_end | 63 | 63 | yes |
| window_length | 14 | 14 | yes |
| window_fields | 12500..15750 (14) | 12500..15750 (14) | yes |
| secondary_unsettled | 2 reasons | 2 reasons | yes |
| reason | "" | "" | yes |

core keys: mass_flow, chamber_p0, chamber_t0
secondary key: near_wall_t (two legs unsettled: wall-filmcooled 0.140% vs 0.128%; wall-regenerative 0.196% vs 0.085%)

**REPRODUCED.** The re-derivation from committed records reproduces every field of the committed settlement_criterion block, to 1e-6 on the slope tolerance. The verdict is qualified=true on the same declared 14-field joint window, with the same two secondary unsettled reasons.

## chamber-throat verdict

| window | sonic_mdot_kg_s | chamber_p_pa | chamber_T_k |
|---|---|---|---|
| tail8 | qualifies=yes | qualifies=no | qualifies=yes |
| first_half_8 (truncated) | qualifies=no | qualifies=no | qualifies=yes |
| full (17) | qualifies=no | qualifies=no | qualifies=yes |

tail8 sonic qualifies matches the committed settled state (settled_samples=8, step=4223). the truncated first-half window reports UNSETTLED — the drift biases the mean by 3.169%, more than the 0.928% noise around it, and the trend stands 4.0 standard errors from flat. this is exactly the negative the yardstick exists to surface.

**REPRODUCED (sonic tail8). UNSETTLED on the deliberately truncated window.**

## what this means for P3

The yardstick language is ready to wire into the loop:

- the bracket's criterion (departure-from-adiabatic-reference, Bonferroni-corrected slope, declared joint window) is committed, verifiable from committed records, and reproduced end to end.
- the chamber-throat settled record has a matching, runnable judge; the tail-8 sample is the one distill.py declares (SETTLED_SAMPLES=8).
- the truncated-window contrast shows the same criterion reports UNSETTLED immediately when the window is cut — the detector has a real negative path it can trigger on, not just a positive threshold that always passes.

One caveat, stated plainly: chamber_p_pa fails the same judge on every window, including the committed tail8. The committed record's settled.json reports chamber pressure as a settled mean with sigma band, but the stationarity judge (drift/noise/slope significance) does not: the drift biases the mean by 0.122% vs 0.058% noise, 3.3 standard errors from flat. That is a record-vs-judge disagreement, not a regression. The judge is correct to flag it. P3 should pick the sonic mass flow / sonic temperature as the detector, not the chamber pressure, and should carry the chamber-pressure UNRESTED status as a documented caveat in the P3 brief, not as a silent pass.

## source files read

see README.md.
