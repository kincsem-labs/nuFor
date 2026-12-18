---
title: CFL time-step control
---

Explicit updates are conditionally stable: the numerical domain of
dependence must contain the physical one, which caps the step by the fastest
wave over the grid. nuFor recomputes one global increment from the current
state every step, so the cap tracks the flow instead of being tuned once.

## The criterion

Over all cells, with $a$ the [[numerics/foundations/eos|sound speed]]:

$$s_{\max} = \max_k \left(|u_k| + a_k\right), \qquad \Delta t = \mathrm{cfl}\,\frac{\Delta x}{s_{\max}}$$

$cfl$ comes from `[numerics] cfl` in the case file and is validated into
$(0, 1]$ at the kernel boundary; forward Euler with a first-order
finite-volume update is stable at $cfl \le 1$, and shipped cases run
0.4 to 0.5 ([[formats/case-toml|case format]]). Because every HLL face wave
speed is a characteristic speed of one of its two adjacent cells, the cell
maximum bounds every wave in the flux, and one pass over the cells suffices.

<!-- src-note: fortran/api/nuforkernels.f90 nfor_cfl_dt lines 325-344 (rust wrapper crates/nufor-core/src/cfl.rs cfl_dt) -->

The 2D solvers use the same form on the smaller cell width,
$s_{\max} = \max_k(\max(|u_k|,|v_k|) + a_k)$ against
$\min(\Delta x, \Delta y)$ (`smax_of`, solver2d.rs), because the face
fluxes couple both directions through one update.

## Where it sits in the loop

```mermaid
flowchart TD
    U["state U^n"] --> SP["s_max = max |u| + a"]
    SP --> DT["dt = cfl dx / s_max"]
    DT --> F["face fluxes"]
    F --> UP["U^(n+1) = U^n - dt/dx (F_r - F_l)"]
    UP --> SP
```

`dt` shrinks automatically where the flow accelerates and grows again when
it settles; `s_max` is returned alongside `dt` so drivers log the current
Courant activity without a second pass.

## Per-cell variants

Two lanes step cells individually rather than globally, both bounded the
same way plus a diffusive term:

- local time stepping (`local_time_stepping = true`): acoustic bound
  $\Delta t_k = \mathrm{cfl}\, h_k / s_k$ capped by the diffusion bound
  $\Delta t_k \le 0.25\, h_k^2 / D_k$ with $D_k$ the binding diffusivity
  of the lane ([[numerics/2d/viscous|viscous terms]],
  `model_local_dts` in axi.rs). Residual-form: only the converged state is
  physical.
- cut-cell sliver bound: the update divides by the fluid volume fraction, so
  the increment carries an extra factor $\alpha_V$
  ([[numerics/2d/cut-cells|cut cells]]).

Higher-order integrators (two-stage Heun,
[[numerics/2d/euler|2D Euler]]) enlarge the usable stability region but keep
the same wave-speed sizing per stage.

## Results

| check | measured | gate |
|---|---|---|
| definition values | $\gamma = 2$, $p = 8$ states give exact $\|u\| + a$ and $\Delta t$ in binary | `crates/nufor-core/tests/cfl.rs` |
| fastest cell governs | mixed field: global step set by the max-speed cell | same |
| scaling | $\Delta t$ linear in `cfl` and $\Delta x$ asserted | same |
| rejection | `cfl` outside $(0, 1]$, non-positive $\Delta x$, $\gamma \le 1$, inadmissible states: structured errors | same |

## See also

- [[numerics/foundations/eos|Ideal-gas EOS]]
- [[numerics/fluxes/hll|HLL flux]]
- [[numerics/1d/euler|1D Euler milestone]]
