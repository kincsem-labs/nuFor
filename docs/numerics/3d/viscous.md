---
title: 3D Navier-Stokes
---

The 2D viscous operator grown into three directions: full Navier-Stokes
diffusive flux on the structured 3D grid, with no-slip adiabatic walls
selectable on any of the six domain faces. Two analytic holds close the
operator against exact solutions.

## The stress rows

Each face carries its stress row with the Stokes hypothesis term explicit.
For an x-face (u, v, w velocities; div = du/dx + dv/dy + dw/dz):

$$\tau_{xx} = \mu\left(2\frac{\partial u}{\partial x} - \tfrac{2}{3}\,\mathrm{div}\right), \quad \tau_{xy} = \mu\left(\frac{\partial v}{\partial x} + \frac{\partial u}{\partial y}\right), \quad \tau_{xz} = \mu\left(\frac{\partial w}{\partial x} + \frac{\partial u}{\partial z}\right)$$

The energy flux is the face velocity dotted into that row plus conduction
$\kappa\, \partial T/\partial x$ with $\kappa = \mu c_p / \mathrm{Pr}$
linking conduction to viscosity through the Prandtl number. Gradients are
cell-centered and averaged to faces; y- and z-faces carry the analogous rows.

<!-- src-note: crates/nufor-core/src/viscous3d.rs add_viscous3d line 270 -->

## Wall treatment

`Walls3d` marks any subset of the six faces solid (viscous3d.rs line 18);
open faces stay transmissive, matching the inviscid ghosts. Wall shear uses
the one-sided quadratic-consistent derivative through the wall value and the
first two cell centers, reduced on uniform grids to

$$\left.\frac{\partial p}{\partial n}\right|_{wall} = \frac{9 p_0 - p_1}{3\Delta},$$

exact for profiles quadratic near the wall (viscous3d.rs line 55). Walls are
adiabatic: no heat flux, no wall-parallel velocity, so the energy flux through
a wall face vanishes and stress work at the wall is zero. Signs follow the
divergence form: the low-side wall face enters its cell as a loss, the
high-side with the negated tangential stress.

## The march

`advance3d_visc_rk2` (viscous3d.rs line 573) is the 3D counterpart of the 2D
viscous RK2: Heun two-stage, each stage an inviscid sweep capped by the
explicit diffusion bound followed by the viscous add, averaged at the end.

## Results

Both validations use the hold style: initialize the exact steady state and
verify the march keeps it rather than developing toward it.

| case | analytic solution | assertion | gate |
|---|---|---|---|
| channel | Poiseuille parabola between y-plates | worst profile error < 1e-2 | `crates/nufor-core/tests/viscous3d_validation.rs` line 91 |
| square duct | double-Fourier series, four lateral walls | band asserted at line 195 | same |
| axis symmetry | shear between y-walls drains x-momentum identically to the same field between z-walls | asserted | same |

Detailed setups: [[verification/viscous3d-channel|channel]],
[[verification/viscous3d-duct|duct]].

## See also

- [[numerics/3d/solver|3D HLLC solver]]
- [[numerics/2d/viscous|Viscous terms]], the 2D original
