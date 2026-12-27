---
title: Legged engine case
---

The legged twin of [[numerics/2d/engine-integrated|engine-integrated]]: the same
integrated march with the wall legs engaged, a 400 K radiating wall and a
2000 W/m2K film coefficient. The march pays a wall duty and posts marched
thrust.

## What runs

Same contour, grid, chemistry, and inflow as the slip-wall case; the wall
changes. `mu = 6.0e-5` opens the viscous stage the cut march runs on the
immersed boundary; without it the legs never engage and the duty sampler
records nothing.

| key | value | role |
|---|---|---|
| wall | 400 K radiating | settle reference |
| film coefficient | 2000 W/m2K | film leg |
| mu | 6.0e-5 | viscous stage |
| settle | window 12, warm-up 40, 2.0 sigma | fire step 53 |

## The settle verdict

![Sonic mass flow against step, qualified window shaded](../../img/readme-engine-settle.png)

The window qualifies at step 53. The gate re-derives the fire step from the
committed series with the solver's own rule ported on the standard library.

## Thrust and wall duty

$$F = \dot m\, v_e + (p_e - p_a)\, A_e$$

The exit-plane thrust statement; the post re-derives it bit-exactly.

| quantity | value | receipt |
|---|---|---|
| thrust | 11788 N | `receipts/thrust.json` |
| thrust coefficient | 1.2419 | same |
| specific impulse | 278.3 s | same |
| wall duty, settled | 1.008 MW | `wall-duty.csv` |

Duty split: 0.137 MW conductive, 0.663 MW radiative, 0.473 MW film. The duty
row is the solver's own measurement: `wall_diagnostics` walks the wall the
solver applied, so the report and the march cannot disagree.

## The settled field

![Temperature against axial station, sonic station marked](../../img/readme-engine-profile.png)

## The first gated sweep

The design loop's first trade runs on this geometry: Rao bell expansion ratio
against marched thrust and wall duty. Cf falls with eps across all five legs;
the design's expected rise is falsified at this ambient, over-expansion
dominates. Two legs carry an honest settle FAIL.

![Cf and wall duty against expansion ratio](../../img/readme-eps-trade.png)

Sweep rows and gate shape: [[research/claim-register|the register]].

## Gate

`cases/engine-integrated-legs/gates.py`: fourteen checks on the committed
text artifacts. The thrust post re-derives bit-exactly; four negative controls fail
the gate on doctored input. Method chain: the case's PROVENANCE.md.