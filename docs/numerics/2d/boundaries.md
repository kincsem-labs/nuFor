---
title: 2D boundary conditions
---

One condition/side; ghost filled before reconstruction → flux step never branches on BC type (only ghost values differ). Condition vocabulary w/ ghost rules as equations.

## Ghost-fill rules

Interior cell holds $(\rho, u, v, p)$; $n$ = face normal. Rule = map interior (+case constants) → ghost:

| condition | ghost rule |
|---|---|
| Transmissive (default) | copy interior: $(\rho, u, v, p)$ unchanged |
| SlipWall | mirror the normal component: $u_n \to -u_n$, tangential velocity, $\rho$, $p$ copied |
| NoSlipWall | mirror both velocity components: $\mathbf{u} \to -\mathbf{u}$, scalars copied; wall-average velocity vanishes |
| SupersonicInflow | ghost pinned to fixed freestream $(\rho_\infty, u_\infty, v_\infty, p_\infty)$; no upstream signal propagation |
| SupersonicOutflow | copy interior (standard supersonic exit) |
| SubsonicOutflow | copy interior but pin ghost pressure to the fixed back value (`[boundaries.outflow_state]`) |
| ProfileInflow | prescribe $u(y), v(y)$ at each row's true height; $\rho, p$ stay freestream |
| ReservoirInflow | isentropic expansion of $(p_t, T_t)$ to the local interior pressure (below) |
| ReservoirInflowRealGas | same idea, stagnation state a composition; ghost takes the interior cell's own $p, T$ |

<!-- src-note: crates/nufor-core/src/solver2d.rs ghost_value lines 281-302 (slip/no-slip/supersonic arms); reservoir arm lines 303-330 -->

Closed slip box → exact mass conservation; uniform stream over slip wall undisturbed (asserted `tests/2d_bc.rs`).

## Reservoir inflow: the isentropic expansion

Subsonic inflow ≠ fixed state: ghost expands reservoir to face-seen p → upstream compression meets denser/slower ghost (acoustic feedback pinned inflow can't give). $c_p = \gamma R/(\gamma-1)$, $p_r = \max(p_{loc}/p_t, 10^{-9})$:

$$T_{loc} = T_t\, p_r^{(\gamma-1)/\gamma}, \qquad \rho_{loc} = \frac{p_{loc}}{R\, T_{loc}}, \qquad u_{loc} = \sqrt{\max\!\left(2 c_p (T_t - T_{loc}),\, 0\right)}$$

(directed inward; tangential vel = 0.)

<!-- src-note: crates/nufor-core/src/solver2d.rs ghost_value lines 318-330; characteristic.rs inflow_ghost is the lane-facing twin -->

Real-gas variant: stagnation state = composition; ghost takes interior cell's own p/T (face-seen state); mixture γ from closure at reservoir T. Ghost T = chamber's, not reservoir's: gas expanded+mixed by face; combustion closure's formation offset → ghost/chamber ΔT = MJ-scale enthalpy Δ. Wrong match → cools first col, drops p, thins ghost, runs feed away.

## Injector area

Chamber fed via injector (not full face) → `injector_area` (m²). Converging nozzle; flux from tank→chamber p follows isentropic relation, exit Mach

$$M_e^2 = \frac{2}{\gamma - 1}\left[\left(\frac{p_c}{p_t}\right)^{(\gamma-1)/\gamma} - 1\right]$$

choke at $M_e = 1$; past that flux = f(tank state, A_inj) only. Choked mass flux:

$$\dot{m}_{choke} = \rho_t \sqrt{\gamma R T_t} \left(\frac{2}{\gamma+1}\right)^{\frac{\gamma+1}{2(\gamma-1)}} A_{inj}$$

Below critical ratio → unchoked (flux ∝ chamber p). Flow area = fluid rows only (wall rows carry no flow; spreading over them starves chamber). No geometry assumed; critical ratio + choked flux from mixture γ + tank state.

<!-- src-note: crates/nufor-core/src/axi.rs injector_mass_flow lines 237-275; feed_system.rs injector_flux mirrors it (tank blowdown seam) -->

Injector sets mass flow, leaves ghost state alone (ghost at injector exit state → sound-speed vs slow chamber → cells pile mass, drain energy). Receipts: [[research/claim-register|register]].

## Profile inflow caveats

ProfileInflow: Blasius (anchored at virtual LE) or loaded y/u/v table, at each row's true height → clustered meshes get right station; viscous pass sees incoming shear. Inflow-plane prescription ≠ far-field Riemann: profile/wall/outflow corner carries small compatibility transient (validation accounts for it).

## Lane coverage

Engine conditions (ReservoirInflowRealGas, injector): rust lanes only; MPI Fortran core = transmissive until vocabulary grows.

## Results

| check | measured | gate |
|---|---|---|
| closed slip box | every cell held exactly at its initial state, no mass leak | `crates/nufor-core/tests/2d_bc.rs` |
| slip-wall channel, supersonic | uniform to machine precision, no spurious wall waves | same |
| Blasius hold on clustered grid | layer held ~2%; cf matches 0.664/sqrt(Re_x) at interior stations | `tests/blasius_hold.rs`, [[numerics/2d/blasius|Blasius page]] |
| reservoir feedback | compression meets a denser ghost; smoke-march receipts in the register | [[research/claim-register|register]] |

## See also

- [[numerics/2d/euler|2D Euler solver]]
- [[numerics/2d/blasius|Blasius flat plate]]
- [[numerics/2d/viscous|Viscous terms]]
- [[numerics/2d/tank-feed|Tank feed]], the blowdown coupling this feeds
