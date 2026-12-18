---
title: CFL time-step control
---

Explicit updates are conditionally stable: the step is capped by the fastest
wave over the grid, recomputed from the current state every step.

## The criterion

Over all cells, with $a$ the [[numerics/foundations/eos|sound speed]]:

$$s_{\max} = \max_k \left(|u_k| + a_k\right), \qquad \Delta t = \mathrm{cfl}\,\frac{\Delta x}{s_{\max}}$$

`cfl` comes from `[numerics] cfl`, validated into $(0, 1]$; forward Euler
with a first-order finite-volume update is stable at $cfl \le 1$, shipped
cases run 0.4 to 0.5 ([[formats/case-toml|case format]]). Every HLL face wave
speed is a characteristic speed of an adjacent cell, so one pass bounds all
waves. `s_max` returns alongside `dt` for logging.

<!-- src: fortran/api/nuforkernels.f90 nfor_cfl_dt:325-344; wrapper crates/nufor-core/src/cfl.rs -->

The 2D solvers size against $\min(\Delta x, \Delta y)$ with
$s_{\max} = \max_k(\max(|u_k|,|v_k|) + a_k)$ (`smax_of`, solver2d.rs).

## Per-cell variants

- local time stepping: $\Delta t_k = \min(\mathrm{cfl}\, h_k / s_k,\; 0.25\, h_k^2 / D_k)$, residual form, steady targets only ([[numerics/2d/viscous|viscous]], `model_local_dts` axi.rs).
- cut cells: extra volume-fraction factor ([[numerics/2d/cut-cells|cut cells]]).

Higher-order integrators keep the same wave-speed sizing per stage
([[numerics/2d/euler|2D Euler]]).

## Results

| check | band | gate |
|---|---|---|
| definition values | exact in binary | `tests/cfl.rs` |
| fastest cell governs | asserted | same |
| scaling in cfl, dx | linear, asserted | same |
| rejection matrix | structured errors | same |

## See also

- [[numerics/foundations/eos|Ideal-gas EOS]]
- [[numerics/fluxes/hll|HLL flux]]
- [[numerics/1d/euler|1D Euler milestone]]
