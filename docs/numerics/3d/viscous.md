---
title: 3D Navier-Stokes
---

The 2D viscous operator grown into three directions: full Navier-Stokes
diffusive flux on the structured 3D grid, no-slip adiabatic walls selectable
on any of six faces. Two analytic holds close the operator.

## The stress rows

For an x-face (div = du/dx + dv/dy + dw/dz):

$$\tau_{xx} = \mu\left(2\frac{\partial u}{\partial x} - \tfrac{2}{3}\,\mathrm{div}\right), \quad \tau_{xy} = \mu\left(\frac{\partial v}{\partial x} + \frac{\partial u}{\partial y}\right), \quad \tau_{xz} = \mu\left(\frac{\partial w}{\partial x} + \frac{\partial u}{\partial z}\right)$$

Energy flux: face velocity into that row plus conduction
$\kappa\, \partial T/\partial x$, $\kappa = \mu c_p / \mathrm{Pr}$.
Gradients cell-centered, averaged to faces; y- and z-faces analogous.

<!-- src: crates/nufor-core/src/viscous3d.rs add_viscous3d:270 -->

## Walls

`Walls3d` marks any subset of the six faces solid; open faces transmissive.
Wall shear, quadratic-consistent one-sided derivative reduced on uniform
grids:

$$\left.\frac{\partial p}{\partial n}\right|_{wall} = \frac{9 p_0 - p_1}{3\Delta}$$

Adiabatic: no heat flux, no wall-parallel velocity, zero stress work at the
wall. Signs follow the divergence form.

<!-- src: crates/nufor-core/src/viscous3d.rs wall shear:55, Walls3d:18 -->

## The march

`advance3d_visc_rk2`: Heun two-stage, each stage an inviscid sweep capped by
the diffusion bound plus the viscous add (`viscous3d.rs`:573).

## Results

Hold style: initialize the exact steady state, require the march keeps it.

| case | analytic | assert | gate |
|---|---|---|---|
| channel | Poiseuille parabola | worst error < 1e-2 | `tests/viscous3d_validation.rs`:91 |
| duct | double-Fourier series | band asserted | same:195 |
| axis symmetry | y-wall vs z-wall drain identical | asserted | same |

Setups: [[verification/viscous3d-channel|channel]],
[[verification/viscous3d-duct|duct]].

## See also

- [[numerics/3d/solver|3D HLLC solver]]
- [[numerics/2d/viscous|Viscous terms]]
