---
title: 3D channel validation
---

The 3D Poiseuille hold: analytic parabola between two no-slip plates, driven
by the balancing body force, verified by holding the exact steady state.

## Setup

Slab $[0, 0.5] \times [0, 1] \times [0, 0.25]$, plates at $y = 0, 1$,
transmissive elsewhere. Initial condition:

$$u(y) = 4\, u_{max}\, y (1 - y), \qquad B = 8 \mu\, u_{max}$$

$B$ balances $\mu\, \partial^2 u / \partial y^2$ everywhere. Constants:
$\mu = u_{max} = 0.05$, Pr = 0.72, marched to t = 0.05.

<!-- src: crates/nufor-core/tests/viscous3d_validation.rs:13-72 -->

## Results

| check | band | gate |
|---|---|---|
| worst profile error | < 1e-3 measured; assert < 1e-2 | `tests/viscous3d_validation.rs`:91 |
| spanwise invariance | roundoff | same |
| positivity | asserted | same |

## See also

- [[numerics/3d/viscous|3D Navier-Stokes]]
- [[numerics/2d/channel-flow|Channel flow (2D)]]
