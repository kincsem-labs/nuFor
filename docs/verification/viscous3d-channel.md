---
title: 3D channel validation
---

The 3D Poiseuille hold: the analytic parabola between two no-slip plates,
carried in a slab with the balancing body force, verified steady by holding
style (initialize the exact state, march, require it unchanged).

## Setup

Slab $[0, 0.5] \times [0, 1] \times [0, 0.25]$: no-slip plates at $y = 0$
and $y = 1$, transmissive elsewhere. Initial condition is the exact
parabola

$$u(y) = 4\, u_{max}\, y (1 - y), \qquad B = 8 \mu\, u_{max}$$

where $B$ is the streamwise body force that balances
$\mu\, \partial^2 u / \partial y^2$ everywhere, making the parabola a
steady solution of the forced equations. Constants: $\mu = 0.05$,
$u_{max} = 0.05$, Pr = 0.72, marched to physical time 0.05 (about ten steps
at the diffusion-capped increment).

<!-- src-note: crates/nufor-core/tests/viscous3d_validation.rs parabola() line 13, constants line 42, march loop line 61 -->

## What is checked

The recovered $u(y)$ at the streamwise mid-plane must remain the parabola at
every spanwise station: neither decay (viscous drain unbalanced) nor growth
(body force unbalanced), invariant in $z$ (the operator must not manufacture
spanwise structure from a spanwise-invariant field), density positive.

| check | measured | gate |
|---|---|---|
| worst profile error over the cross-section | below 1e-3 (assertion band < 1e-2, about 2% of u_max) | `tests/viscous3d_validation.rs` line 91 |
| spanwise invariance | holds to roundoff | same |
| density positivity | asserted throughout | same |

## See also

- [[numerics/3d/viscous|3D Navier-Stokes]]
- [[numerics/2d/channel-flow|Channel flow (2D)]], the 2D original
