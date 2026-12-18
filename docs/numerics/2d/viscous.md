---
title: Viscous terms
---

Viscosity and heat conduction make the Euler solver a compressible Navier-Stokes one: second derivatives, tighter time step. Terms layer ONTO the 2D Euler update rather than mixing in, so the inviscid path stays intact and one flag turns viscosity on.

## The viscous flux

The diffusive part of the conservation law, with Newtonian stress and
Fourier heat flux:

$$\frac{\partial \rho}{\partial t} = 0, \quad \frac{\partial \rho u_i}{\partial t} = \frac{\partial \tau_{ij}}{\partial x_j}, \quad \frac{\partial \rho e}{\partial t} = \frac{\partial (u_j \tau_{ij})}{\partial x_i} - \frac{\partial q_i}{\partial x_i}$$

$$\tau_{ij} = \mu \left( \partial_j u_i + \partial_i u_j - \tfrac{2}{3}\, \partial_k u_k\, \delta_{ij} \right), \qquad q_i = -k\, \partial_i T, \qquad k = \mu c_p / \mathrm{Pr}$$

<!-- src-note: crates/nufor-core/src/viscous2d.rs viscous_flux line 165; conductivity via conduction_coeff line 26 -->

Conductivity carries real units: $c_p = \gamma R/(\gamma-1)$ with case gas constant, so $k$ is W/m/K and wall heat flux W/m^2. Temperature from the closure: $T = p/(\rho R)$ perfect, CEA table `eqair`. Signs chosen so a hot peak cools.

## Numerical treatment

`add_viscous`: cell-centered velocity/temperature gradients by central differencing (mirrored ghost at boundaries), averaged onto faces, added as flux divergence to the same conservative update as inviscid flux. Domain-edge faces carry zero viscous flux, so mass and total energy conserve exactly.

| grid | gradient stencil | wall derivative |
|---|---|---|
| uniform axis | scalar fast path, central difference (bit-for-bit legacy) | one-sided $(9 u_0 - u_1)/(3\Delta)$ |
| stretched rectilinear | exact three-point Lagrange derivative at true centers (`quad_deriv_at`, line 450); quadratic-exact on any spacing | one-sided quadratic through true positions; stretched Poiseuille hold balances to machine precision |

Profile inflow: ghost velocities from the profile at each row's true height (Blasius or loaded table), so the centered wall-normal gradient at the inflow column sees the incoming shear — Blasius hold balanced from the first cell.

## Body walls

![Detached bow shock ahead of a masked body in the viscous lane, schlieren: density-gradient picture of the blunt-body shock](../../img/capsule-eqair-schlieren.png)

Every face touching a solid cell is a wall, handled in two halves reading the same cached mask:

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

Advective half mirrors the fluid state about the face and runs the interior HLLC; the reflected Riemann returns mass 0 at the stagnation pressure the wall must hold. Viscous half: no-slip isothermal conductor, face flux from one-sided quadratic derivatives through wall value + first two fluid centers. Wall-adjacent fluid cells keep centered gradients only where stencils stay in fluid; components reading solid cells become one-sided interior differences (wall slope never leaks into fluid-fluid faces). Faces between two solid cells carry nothing.

## Steady-state marching: local time stepping

On a clustered wall mesh the diffusion bound at the first wall cell sits orders below the acoustic bound elsewhere; a global step cannot cross the shock layer in reasonable wall clock. `local_time_stepping = true`: every cell advances at its own bound, two-stage Heun residual form:

$$\Delta t_k = \min\!\left( \mathrm{cfl}\, \frac{h_k}{s_k},\; \frac{0.25\, h_k^2}{D_k} \right), \qquad D_k = \frac{\mu}{\rho}\kappa^{\max(1,\cdot)} + \frac{\mu + \rho\tilde\nu}{\rho\, \sigma}$$

$h_k$ smaller width touching the cell, $s_k$ fastest wave, $D_k$ binding diffusivity (momentum + SA eddy when turbulence runs).

<!-- src-note: crates/nufor-core/src/viscous2d.rs local dt cap lines 1450-1460; axi.rs model_local_dts line 834 -->

Price of residual form: intermediate states not conservative — method bounded to steady targets where only the converged field is read. Solid cells behind the mask step at the minimum fluid increment; wake keeps a positivity floor. On sharp transients (impulsive start past a blunt body at Mach 20) even this can drive undisturbed cells into the floor, so treat LTS on new case classes as experimental until the run holds freestream; default global-dt march always validated path. Two-stage is what the flag selects: the one-stage form turns upward on meshes spanning large width ratios (graded showcase mesh over 200 sweeps: one-stage ends looser density ratio + rising residual, two-stage tighter + falling; `tests/lts_heun.rs` asserts exactly that contrast). One-stage remains available as `advance2d_model_visc_lts` for the axisymmetric lane.

## Stability without LTS

Explicit diffusion unstable unless step respects $\Delta t \le h^2/(2D)$; heat conduction usually diffuses several times faster than momentum ($\kappa \sim 4.9$ air), so conduction binds. `advance2d_visc_rk2` clamps to that limit with safety factor: turning on viscosity never silently outruns the scheme.

## Sutherland's law

Constant viscosity is simple; temperature-dependent law provided too:

$$\mu(T) = \mu_0 \left(\frac{T}{T_0}\right)^{3/2} \frac{T_0 + S}{T + S}$$

Air constants mu0 = 1.716e-5, T0 = 273.15 K, S = 110.4 K (`sutherland_mu`, viscous2d.rs line 17); lowers cost on high-temperature channel cases.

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
