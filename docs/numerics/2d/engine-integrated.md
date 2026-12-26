---
title: Integrated engine case
---

One integrated march. Injector, chamber, converging, throat and Rao bell on a clustered wall grid, stopped by the settle check instead of a fixed step count. The window qualifies at step 52; the gate re-derives the same step.

## What runs

A Rao parabolic bell, eps=4, 80% bell, on the P4 pilot's clustered grid. Cut-cell wall representation, nine-species Li2004 chemistry, reservoir inflow, subsonic outflow, slip walls. The physics and boundaries follow the chamber-throat case; the contour and grid follow the clustered pilot; the settle keys are the default-off `[time]` keys, switched on here.

| key | value | role |
|---|---|---|
| equations | euler_axi | axisymmetric euler |
| eos | combustion, Li2004 | nine-species H2/O2 |
| grid | 110x60, clustered wall | first_cell 0.0002 m |
| contour | Rao bell eps=4 | Rt 0.020605 m |
| injector_area | 6.982337e-4 m^2 | precedent seed |
| settle_window | 12, warm-up 40 | settle check |
| settle_tolerance | 2.0 sigma | slope bound |
| settle_decision | true | stop on qualify |
| max_steps | 1200 | 23x the fire step |

## The settle verdict

The march stops when the sonic-station mass flow holds a qualified window. It fires at step 52.

![Sonic mass flow against step, qualified window shaded](engine-integrated-settle.png)

The window reads steady. Mean 4.3770 kg/s, noise 0.0313%, drift bias 0.0042%, slope 0.68 sigma against a 2.0 sigma tolerance. The gate re-derives this from the committed series with the solver's own rule ported on the standard library, and lands on the same step.

| check | measured | bound |
|---|---|---|
| fire step, recorded | 52 | verdict line |
| fire step, re-derived | 52 | equal |
| window slope | 0.68 sigma | 2.0 sigma |
| drift bias | 0.0042% | under noise |
| noise | 0.0313% | scale 4.377 kg/s |

## The settled field

The flux mach crosses one at the throat and runs supersonic to the exit. The chamber stays subsonic.

![Flux mach against axial station, sonic crossing marked](engine-integrated-profile.png)

| contract | measured | bound |
|---|---|---|
| chamber flux mach | 0.0257 | below 0.1 |
| exit flux mach | 2.3363 | above 1.0 |
| throat area vs analytic | 1.83% | 3% |
| chamber-to-exit mdot spread | 2.27% | 5% |
| pressure order | 12.0 > 7.033 >= 7.0 > 0.543 MPa | strict |

The throat area sits 1.83% over analytic pi Rt^2. Cut-cell annuli on a clustered grid, not a staircase. The exit station reads 2.3% below the chamber. Cut-cell face areas plus the bell's area growth, not a conservation error. The settled-window sonic flow is steady to 0.078%.

## Reproducibility

Three independent marches wrote the same restart, md5 6338d80e…f8. The per-step record run wrote a settled field byte-identical to the canonical run. The restart binary stays out of the tree. No case directory tracks one. The committed text receipts and their md5 carry reproducibility instead.

## Honest negatives

No thrust gate and no wall-duty gate ship. The settled field carries a momentum-plus-pressure thrust of ~9.6 kN (Cf ~ 0.24 against p_c=7 MPa), but the march ends at t=0.72 microseconds and the case is a settle demonstration, not a performance record. Wall heat flux needs the [[numerics/2d/engine-integrated-legs|legged twin]]. P4 deferred it, this case keeps slip walls, the deferral stands.

The injector seed carries a residual analytic tension. The precedent seed ships, measurement-supported. The flux-match reading is logged in the case's SEED_SCAN.md. It moves no gated conclusion.

Source. `cases/engine-integrated/`. Gate. `gates.py`, nine checks, negative control fails on a ramp-tampered series. Method chain and measured-vs-projected split in the case's PROVENANCE.md.
