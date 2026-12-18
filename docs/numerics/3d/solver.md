---
title: 3D HLLC solver
---

The three-dimensional extension of the verified 2D scheme: three-wave HLLC
on all three face families, van Leer MUSCL strips, two-stage Heun step.
Validation embeds the Sod tube in a box uniform in y and z.

## The flux

Across any axis-aligned face the flow rotates into the face frame (one
normal component, two passive tangents); the star state builds as in 2D
([[numerics/2d/euler|2D Euler]]), tangent momentum rides through unchanged.
On uniform flow the flux reduces to the exact physical flux, asserted
directly.

<!-- src: crates/nufor-core/src/hllc3d.rs hllc_flux3:27 -->

## The step

`advance3d` walks three perpendicular sweeps, one per face family, limited
strips, conservative divergence update; `advance3d_rk2` wraps the
predictor-corrector pair. Step sizing matches 2D
([[numerics/foundations/time-step|CFL]]).

## Results

Sod tube (1 / 0.125 density jump, gamma 1.4) in a 3D box:

| feature | exact | assert | gate |
|---|---|---|---|
| star plateau rho | 0.426 | within 0.05 | `tests/3d_flux.rs`:104 |
| far states | 1.0 / 0.125 | held | same |
| positivity | rho > 0 | asserted | same |

## See also

- [[numerics/3d/state-grid|3D foundations]]
- [[numerics/3d/viscous|3D Navier-Stokes]]
- [[numerics/fluxes/hll-vs-hllc|HLL vs HLLC]]
