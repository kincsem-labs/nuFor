---
title: Viscous terms
---

Viscosity and heat conduction turn the sharp Euler solver into a full
compressible Navier-Stokes one, at the cost of second derivatives and a
more restrictive time step. The terms layer onto the existing 2D Euler
update rather than mixing into it, so the inviscid path stays intact and one
flag turns viscosity on.

## The viscous flux

The diffusive part of the conservation law, with Newtonian stress and
Fourier heat flux:

$$\frac{\partial \rho}{\partial t} = 0, \quad \frac{\partial \rho u_i}{\partial t} = \frac{\partial \tau_{ij}}{\partial x_j}, \quad \frac{\partial \rho e}{\partial t} = \frac{\partial (u_j \tau_{ij})}{\partial x_i} - \frac{\partial q_i}{\partial x_i}$$

$$\tau_{ij} = \mu \left( \partial_j u_i + \partial_i u_j - \tfrac{2}{3}\, \partial_k u_k\, \delta_{ij} \right), \qquad q_i = -k\, \partial_i T, \qquad k = \mu c_p / \mathrm{Pr}$$

<!-- src-note: crates/nufor-core/src/viscous2d.rs viscous_flux line 165; conductivity via conduction_coeff line 26 -->

The conductivity carries real units: $c_p = \gamma R/(\gamma-1)$ with the
case gas constant, so $k$ is W/m/K and wall heat flux comes out W/m^2.
Temperature comes from the closure: ideal-gas $T = p/(\rho R)$ under the
perfect model, the CEA table under `eqair`. Signs are chosen so a hot peak
cools.

## Numerical treatment

`add_viscous` computes cell-centered velocity and temperature gradients by
central differencing (one mirrored ghost layer at boundaries), averages them
onto each face, and adds the flux divergence to the same conservative update
as the inviscid flux. Domain-edge faces carry zero viscous flux, so mass and
total energy are conserved exactly.

| grid | gradient stencil | wall derivative |
|---|---|---|
| uniform axis | scalar fast path, central difference (bit-for-bit legacy) | one-sided $(9 u_0 - u_1)/(3\Delta)$ |
| stretched rectilinear | exact three-point Lagrange derivative at true centers (`quad_deriv_at`, line 450); quadratic-exact on any spacing | one-sided quadratic through true positions; stretched Poiseuille hold balances to machine precision |

A profile inflow side feeds the layer through the same machinery: ghost
velocities come from the profile at each row's true height (Blasius or a
loaded table), so the centered wall-normal gradient at the inflow column sees
the shear the incoming layer carries. That keeps the Blasius hold balanced
from the first cell.

## Body walls

![Detached bow shock ahead of a masked body in the viscous lane, schlieren: density-gradient picture of the blunt-body shock](../../img/capsule-eqair-schlieren.png)

Every face touching a solid cell is a wall, handled in two halves that read
the same cached mask:

```mermaid
flowchart LR
    subgraph advective half
        direction LR
        M["mirror state<br/>(rho, -u, p)"] --> H["HLLC"]
        F["fluid state<br/>+u, p"] --> H
        H --> Q["mass = 0<br/>momentum = p*<br/>energy = 0"]
    end
    subgraph viscous half
        direction LR
        W["T_w pinned at face"] --> C["one-sided quad<br/>derivative"]
        A["T at cell 1"] --> C
        B["T at cell 2"] --> C
        C --> QW["q_w = k dT/dn"]
    end
```

The advective half mirrors the fluid state about the face and runs the same
HLLC the interior uses; the reflected Riemann returns mass 0 with the
stagnation pressure the wall must hold. The viscous half is the no-slip
isothermal conductor: face flux from one-sided quadratic derivatives through
the wall value and the first two fluid centers.

A wall-adjacent fluid cell keeps centered gradients only on components whose
stencil stays inside the fluid; any component that would read a solid cell
becomes a one-sided interior difference, so the wall slope never leaks into
fluid-fluid faces. Faces between two solid cells carry nothing.

## Steady-state marching: local time stepping

On a clustered wall mesh the explicit diffusion bound at the first wall cell
is orders below the acoustic bound elsewhere, and a global step cannot cross
the shock layer in reasonable wall clock. `local_time_stepping = true` lets
every cell advance at its own bound through a two-stage Heun sweep in
residual form:

$$\Delta t_k = \min\!\left( \mathrm{cfl}\, \frac{h_k}{s_k},\; \frac{0.25\, h_k^2}{D_k} \right), \qquad D_k = \frac{\mu}{\rho}\kappa^{\max(1,\cdot)} + \frac{\mu + \rho\tilde\nu}{\rho\, \sigma}$$

with $h_k$ the smaller width touching the cell, $s_k$ its fastest wave, and
$D_k$ the binding diffusivity (momentium plus SA eddy when turbulence runs).

<!-- src-note: crates/nufor-core/src/viscous2d.rs local dt cap lines 1450-1460; axi.rs model_local_dts line 834 -->

The price of residual form: intermediate states are not conservative, which
bounds the method to steady targets where only the converged field is read.
Solid cells behind the mask step at the minimum fluid increment; the wake
keeps a positivity floor.

On sharp transients (impulsive start past a blunt body at Mach 20) even this
can drive undisturbed cells into the floor, so treat LTS on new case classes
as experimental until the run holds its freestream; the default global-dt
march is always the validated path.

The two-stage form is what the flag selects, because the one-stage form
turns upward on meshes whose cell widths span a large ratio: on the graded
showcase mesh over 200 sweeps the one-stage form ends at a looser density
ratio with a rising residual while the two-stage form ends tighter with a
falling residual (`crates/nufor-core/tests/lts_heun.rs` asserts exactly that
contrast). The one-stage form remains available as
`advance2d_model_visc_lts` for the axisymmetric lane.

## Stability without LTS

Explicit diffusion is unstable unless the step respects the diffusive bound
$\Delta t \le h^2/(2D)$ with the binding diffusivity above; heat conduction
usually diffuses several times faster than momentum ($\kappa \sim 4.9$ for
air), so conduction binds. `advance2d_visc_rk2` clamps its step to that
limit with a safety factor, so turning on viscosity never silently outruns
the scheme.

## Sutherland's law

Constant viscosity is the simple choice; a temperature-dependent law is
provided too:

$$\mu(T) = \mu_0 \left(\frac{T}{T_0}\right)^{3/2} \frac{T_0 + S}{T + S}$$

with air constants mu0 = 1.716e-5, T0 = 273.15 K, S = 110.4 K
(`sutherland_mu`, viscous2d.rs line 17). It lowers the cost of the
high-temperature channel cases.

## Results

| check | measured | gate |
|---|---|---|
| Poiseuille hold, stretched grid | balances to machine precision on the quadratic wall stencil | `tests/viscous2d.rs` |
| Blasius hold, clustered grid | layer held to about 2%, cf within a few percent of 0.664/sqrt(Re_x) | `tests/blasius_hold.rs` |
| two-stage vs one-stage LTS on graded mesh | two-stage leaves tighter field, smaller residual, asserted | `tests/lts_heun.rs` |
| channel-flow milestone | settled profile receipts in [[research/claim-register|the register]] | gated |

## See also

- [[numerics/2d/channel-flow|Channel flow]]
- [[numerics/2d/euler|2D Euler solver]]
- [[numerics/2d/cut-cells|Cut cells]], the fractional-geometry wall lane
- [[numerics/foundations/positivity|Positivity]]
