---
title: Turbulent flat plate
---

The turbulent flat plate closes the RANS story: Spalart-Allmaras carrying a
genuinely turbulent layer at Reynolds numbers where flat-plate correlations
apply. Model mechanics live on [[numerics/2d/sa-model|the SA page]]; this is
the validation record.

## Operating point

| quantity | value | receipt |
|---|---|---|
| Re_x band | 5e4 to 5e5 | [[verification/grid-convergence|grid study]] |
| farfield | nu_tilde_inf = 3 nu | `turb2d.rs` SaParams |
| virtual leading edge | 0.2 upstream of inflow | Blasius inflow at that station |
| first cell | y+ ~ 1 at exit station | clustered grid, growth 1.2 |

Plate enters laminar, transitions on the wall; steady layer reached by
time-accurate march (~4 flow-throughs), `nu_tilde` reaching hundreds of nu
at mid-chord.

## Measurement

Skin friction from the solver's own wall shear, quadratic-consistent
one-sided derivative pinning no-slip at the wall face:

$$c_f = \frac{2\mu}{\rho U_\infty^2}\left.\frac{\partial u}{\partial y}\right|_{wall}$$

<!-- src: crates/nufor-core/tests/turbulent_plate.rs wall_cf:25-38; estimator shape as blasius.rs -->

References bounding the answer:

$$c_f^{power} = 0.0592\, Re_x^{-1/5}, \qquad c_f^{ITTC} = \frac{0.075}{(\log_{10} Re_x - 2)^2}$$

In the transition band the references disagree with each other beyond any
agreement tolerance (CFL3D SA runs 12-15 percent below the power law near
Re_x 1e6); the honest comparison is against the model reference, correlations
as context.

## Results

| check | measured | gate |
|---|---|---|
| layer sustained | nu_tilde > 10 nu asserted (coarse); hundreds measured (full grid) | `tests/turbulent_plate.rs` |
| cf vs correlations | 12-19 percent above power law, Re_x 1.3e5-3.3e5; corners excluded | [[verification/grid-convergence]] |
| grid convergence | 320x120 moves mid-band cf 4.1 percent | [[verification/grid-convergence]] |
| checkerboard cross-check | filtered arm admissible at all stations at t = 6 | `cases/uplus-validation/` gated |

![Skin friction cf against Re_x at t = 6: filter-off and even_odd arms against ITTC-57 and Schlichting lines, log-log](../../img/uplus-validation-cf.png)

Regenerates via `cases/uplus-validation/figure.py` from md5-pinned CSVs.

Not validated: inner-scaled log-law u+ (TMR data banked); Re_x past ~5e5.
Local time stepping does not converge on stiff wall layers; the march is the
validated path.

## See also

- [[numerics/2d/sa-model|Spalart-Allmaras model]]
- [[numerics/2d/blasius|Blasius flat plate]]
- [[verification/grid-convergence|Grid convergence study]]
