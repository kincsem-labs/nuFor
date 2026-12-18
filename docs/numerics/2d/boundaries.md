---
title: 2D boundary conditions
---

The 2D solver exposes one condition per domain side. A ghost layer is filled
per side before reconstruction, so the flux step itself never branches on
boundary type; what changes is only the values the ghosts carry. This page
is the condition vocabulary with each ghost rule stated as an equation.

## Ghost-fill rules

Let the interior cell adjacent to the face hold primitives $(\rho, u, v, p)$
and let $n$ be the face normal direction. Every rule below is a map from the
interior state (plus case constants) to the ghost state:

| condition | ghost rule |
|---|---|
| Transmissive (default) | copy interior: $(\rho, u, v, p)$ unchanged |
| SlipWall | mirror the normal component: $u_n \to -u_n$, tangential velocity, $\rho$, $p$ copied |
| NoSlipWall | mirror both velocity components: $\mathbf{u} \to -\mathbf{u}$, scalars copied; wall-average velocity vanishes |
| SupersonicInflow | ghost pinned to the fixed freestream $(\rho_\infty, u_\infty, v_\infty, p_\infty)$; a supersonic face cannot send signals upstream |
| SupersonicOutflow | copy interior (standard supersonic exit) |
| SubsonicOutflow | copy interior but pin ghost pressure to the fixed back value (`[boundaries.outflow_state]`) |
| ProfileInflow | prescribe $u(y), v(y)$ at each row's true height; $\rho, p$ stay freestream |
| ReservoirInflow | isentropic expansion of $(p_t, T_t)$ to the local interior pressure (below) |
| ReservoirInflowRealGas | same idea, stagnation state a composition; ghost takes the interior cell's own $p, T$ |

<!-- src-note: crates/nufor-core/src/solver2d.rs ghost_value lines 281-302 (slip/no-slip/supersonic arms); reservoir arm lines 303-330 -->

A closed slip box therefore conserves mass exactly and a uniform stream runs
over a slip wall undisturbed; both are asserted (`tests/2d_bc.rs`).

## Reservoir inflow: the isentropic expansion

The subsonic inflow is not a fixed state. The ghost expands the reservoir to
the pressure the face actually sees, so an upstream-traveling compression
meets a denser, slower ghost: acoustic feedback a pinned inflow cannot give.
With $c_p = \gamma R/(\gamma-1)$ and $p_r = \max(p_{loc}/p_t,\, 10^{-9})$:

$$T_{loc} = T_t\, p_r^{(\gamma-1)/\gamma}, \qquad \rho_{loc} = \frac{p_{loc}}{R\, T_{loc}}, \qquad u_{loc} = \sqrt{\max\!\left(2 c_p (T_t - T_{loc}),\, 0\right)}$$

directed into the domain; tangential velocity zero.

<!-- src-note: crates/nufor-core/src/solver2d.rs ghost_value lines 318-330; characteristic.rs inflow_ghost is the lane-facing twin -->

The real-gas variant differs where it must: the stagnation state is a
composition, the ghost takes the interior cell's own pressure and temperature
(the state the face sees), and the mixture gamma comes from the closure at
reservoir temperature.

The ghost's temperature is the chamber's, not the reservoir's: gas leaving a
reservoir has expanded and mixed by the time it reaches the face, and the
combustion closure's formation offset makes a ghost/chamber temperature
difference a megajoule-scale enthalpy difference. Matching it wrongly cools
the first column, drops its pressure, thins the ghost, and runs the feed
away.

## Injector area

A chamber is fed through an injector at its head, not across its whole face,
so ReservoirInflow takes an optional `injector_area` (m^2). The injector is a
converging nozzle: the mass flux between tank state and chamber pressure
follows the isentropic relation, with exit Mach

$$M_e^2 = \frac{2}{\gamma - 1}\left[\left(\frac{p_c}{p_t}\right)^{(\gamma-1)/\gamma} - 1\right]$$

and the flux chokes at $M_e = 1$, past which the flow follows the tank state
and injector area alone. Choked mass flux of the tank state:

$$\dot{m}_{choke} = \rho_t \sqrt{\gamma R T_t} \left(\frac{2}{\gamma+1}\right)^{\frac{\gamma+1}{2(\gamma-1)}} A_{inj}$$

Below the critical ratio the injector runs unchoked and the flux follows the
chamber pressure. The face's flow area counts fluid rows only: wall-covered
rows carry no flow, and spreading the injector's flow over them starves the
chamber. Nothing about the geometry is assumed; the critical ratio and choked
flux come from the mixture's own gamma and tank state.

<!-- src-note: crates/nufor-core/src/axi.rs injector_mass_flow lines 237-275; feed_system.rs injector_flux mirrors it (tank blowdown seam) -->

The injector sets the mass flow and leaves the ghost's state alone: a ghost
carrying the injector's own exit state would sit at sound speed against a
slow chamber, and the cells next to the face would pile up mass while draining
energy to match it. Settled contract receipts for the shipped chamber run:
[[research/claim-register|the claim register]].

## Profile inflow caveats

ProfileInflow prescribes the entering flow (Blasius layer anchored at a
virtual leading edge, or a loaded y/u/v table) evaluated at each row's true
height, so clustered meshes get the profile at the right station and the
viscous pass sees the shear the incoming layer carries. It is an inflow-plane
prescription, not a far-field Riemann condition: the corner where the profile
meets a wall or outflow side always carries a small compatibility transient,
and validation assertions treat those stations accordingly.

## Lane coverage

The two engine conditions (ReservoirInflowRealGas, injector) live on the rust
lanes (axisymmetric and planar marches); the MPI Fortran core carries them as
transmissive until its boundary vocabulary grows.

## Results

| check | measured | gate |
|---|---|---|
| closed slip box | every cell held exactly at its initial state, no mass leak | `crates/nufor-core/tests/2d_bc.rs` |
| slip-wall channel, supersonic | uniform to machine precision, no spurious wall waves | same |
| Blasius hold on clustered grid | layer held to about 2%, cf matches 0.664/sqrt(Re_x) within a few percent over interior stations | `tests/blasius_hold.rs`, [[numerics/2d/blasius|Blasius page]] |
| reservoir feedback | compression meets a denser ghost; smoke-march receipts in the register | [[research/claim-register|register]] |

## See also

- [[numerics/2d/euler|2D Euler solver]]
- [[numerics/2d/blasius|Blasius flat plate]]
- [[numerics/2d/viscous|Viscous terms]]
- [[numerics/2d/tank-feed|Tank feed]], the blowdown coupling this feeds
