---
title: 3D HLLC solver
---

The three-dimensional extension of the verified 2D scheme: the same
three-wave HLLC flux on all three face families, van Leer MUSCL strips, and
the two-stage Heun step. Validation runs the Sod tube inside a 3D box: if
the 3D machinery is right, a 1D problem embedded in it must reproduce the
classic profile exactly.

## The flux across a family

Across any axis-aligned face the flow rotates into the face frame: one normal
component plus two passive tangents (`hllc_flux3`, axis 0/1/2 for normal
x/y/z, hllc3d.rs line 27). The star state builds exactly as in 2D
([[numerics/2d/euler|2D Euler]]); the extra tangent momentum rides through
unchanged because pressure does no work along the face. On uniform flow the
flux reduces to the exact physical flux, which the test asserts directly.

## The step

`advance3d` walks the domain in three perpendicular sweeps, one per face
family, reconstructing each primitive strip with the van Leer limiter and
adding the flux divergence conservatively; `advance3d_rk2` wraps the
predictor-corrector pair so the spatial order is not masked by first-order
time integration. The time step sizes from the fastest characteristic over
the cells exactly as in 2D
([[numerics/foundations/time-step|CFL control]]).

## Results

The Sod tube (left rho 1, u 0, p 1; right rho 0.125, u 0, p 0.1; gamma 1.4)
run in a box uniform in y and z:

| feature | exact value | assertion | gate |
|---|---|---|---|
| star plateau density (between rarefaction tail and contact) | 0.426 | within 0.05 asserted | `crates/nufor-core/tests/3d_flux.rs` line 104 |
| far-left / far-right states | 1.0 / 0.125 | held | same file |
| positivity | rho > 0 everywhere | asserted | same |

So the 3D step is a faithful extension of the verified 1D and 2D paths, not
a parallel reimplementation to be trusted on faith.

## See also

- [[numerics/3d/state-grid|3D foundations]]
- [[numerics/3d/viscous|3D Navier-Stokes]], the diffusive layer
- [[numerics/fluxes/hll-vs-hllc|HLL vs HLLC]]
- [[operations/memory-budget|Memory budget]]
