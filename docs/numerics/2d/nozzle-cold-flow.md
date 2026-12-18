---
title: Nozzle cold flow
---

Axisymmetric converging-diverging nozzle: the first engine-component case on the ladder. Validation against Liou's CDV nozzle (AIAA 87-0355, NPARC/WIND archive): cosine area law from chamber to exit, three exit pressure ratios exercising every 1D nozzle regime.

## Geometry

Area law, archive units:

$$
A(x) = \begin{cases}
1.75 - 0.75\cos\left((0.2x - 1)\pi\right), \quad 0 \le x < 5 \\
1.25 - 0.25\cos\left((0.2x - 1)\pi\right), \quad 5 \le x \le 10
\end{cases}
$$

A(0) = 2.5, A(5) = 1.0 (throat), A(10) = 1.5; axisymmetric radius $r(x) = \sqrt{A(x)/\pi}$ gives 0.892 inlet, 0.564 throat, 0.691 exit. Wall enters as polygon body mask (61 contour points closed over domain top); south boundary is symmetry axis; march runs inviscid axisymmetric Euler on 160x48 grid.

## Boundary conditions

Two new boundary conditions: reservoir inflow and subsonic back-pressure outflow.

**Reservoir inflow** (west) holds a stagnation state, expanding to local face pressure:

$$
p_{ghost} = p_{int}, \quad
T_{ghost} = T_t \left(\frac{p_{int}}{p_t}\right)^{(\gamma-1)/\gamma}, \quad
\rho_{ghost} = \frac{p_{int}}{R T_{ghost}}, \quad
u_{ghost} = \sqrt{2 c_p (T_t - T_{ghost})}
$$

Inflow is not fixed: when the throat chokes and a compression travels upstream, the ghost answers denser/slower—the acoustic feedback a supersonic-inflow ghost lacks. Tangential velocity zero (ghost never injects swirl); one development bug answered the tangential variable with expansion speed, ringing the inlet plane with spurious radial momentum until fixed.

**Subsonic back-pressure outflow** (east) copies interior but pins ghost pressure to back value—standard for subsonic-exit pressure-ratio studies; the supersonic case uses supersonic outflow.

Restart chaining (`[time] restart_in/restart_out`) splits long marches across invocations.

## The three regimes

At A_e/A_t = 1.5, gamma 1.4, 1D theory gives critical ratios: first critical (just-sonic throat) at p_e/p_t = 0.8805, third critical (fully supersonic exit) at 0.1602, shock-at-exit at 0.1263.

- **0.89**: just above first critical, subsonic throughout, no choke
- **0.75**: choked with normal shock in divergent section; 1D places it at x = 7.56
- **0.16**: just below third critical, fully supersonic downstream, 1D exit Mach 1.854

1D reference (quasi-1D isentropic + normal-shock jump at pressure-matching station) is the analytic gate. 2D axisymmetric solution differs by radial distribution the 1D theory folds away; centerline and exit-plane profiles compare directly, wall deviation is part of the answer not error.

## Results

Deep-converged marches (t = 160 to 400, past startup transient; supersonic exit Mach identical across window, steady state reached).

![Mach field, p_e/p_t = 0.89: subsonic throughout, never chokes](../../img/nozzle-p89-mach.png)
The same run in its other fields:

![Schlieren view, same pressure ratio](../../img/nozzle-p89-schlieren.png)

![Density field, same pressure ratio](../../img/nozzle-p89-rho.png)

![Pressure field, same pressure ratio](../../img/nozzle-p89-p.png)

![Temperature field, same pressure ratio](../../img/nozzle-p89-t.png)

![Mach field, p_e/p_t = 0.75: choked throat, normal shock in the divergent section](../../img/nozzle-p75-mach.png)
The same run in its other fields:

![Schlieren view, same pressure ratio](../../img/nozzle-p75-schlieren.png)

![Density field, same pressure ratio](../../img/nozzle-p75-rho.png)

![Pressure field, same pressure ratio](../../img/nozzle-p75-p.png)

![Temperature field, same pressure ratio](../../img/nozzle-p75-t.png)

![Mach field, p_e/p_t = 0.16: fully supersonic expansion to the exit](../../img/nozzle-p16-mach.png)
The same run in its other fields:

![Schlieren view, same pressure ratio](../../img/nozzle-p16-schlieren.png)

![Density field, same pressure ratio](../../img/nozzle-p16-rho.png)

![Pressure field, same pressure ratio](../../img/nozzle-p16-p.png)

![Temperature field, same pressure ratio](../../img/nozzle-p16-t.png)

**0.89 (subsonic).** Never chokes; far-field pressure holds: exit centerline p/pt = 0.874 vs 0.890 back (1.8%). Exit Mach under 1D: 0.372 vs 0.411 centerline, 0.336 mass-averaged; exit-core mass flux 7.5% low. Plane mass-flux spread 15%, indicating residual transients. Centerline Mach peaks 0.49 at throat, decelerates smoothly.

**0.16 (fully supersonic).** Throat chokes (centerline M = 1.017 at x = 5); expansion to exit conserves mass flux to 0.07% across all planes—tightest steady-state statement in the case. Exit plane axisymmetric profile: M lowest on axis (1.714, highest pressure), peaks mid-radius vs 1D 1.854, drops in wall rim. Mass-averaged exit Mach 1.742, ~6% under 1D. Shortfall geometric: staircase wall passes ~4% under analytic throat area (0.957 vs 1.0), shifting the whole solution.

**0.75 (normal shock).** Choked, accelerating to M ~ 1.6 past throat; normal shock stands x = 5.75-6.2 vs 1D prediction x = 7.56—2D shock sits early with staircase-induced post-shock oscillation absent in other cases. Exit pressure matches (0.729 vs 0.750), far field correct, but shock station + post-shock wall pressure weakest here: captured, not resolved. Cut cells are the ladder's answer.

## The staircase caveat

Staircase wall on Cartesian mesh carries step-induced ripple: effective throat area a few percent under analytic, post-shock noise where steps meet standing discontinuity. Centerline/exit-plane gates clean (axis far from steps); wall distribution reported as-is with caveat.

Centerline Mach trace shows 2D shortfall as curve offset; wall-pressure trace shows step-induced ripple at shock:

![centerline Mach vs 1d](nozzle-cdv-mach.png)

![wall pressure vs 1d](nozzle-cdv-wallp.png)

## Gates

- Throat: choked runs reach M = 1 at x = 5; subsonic stays < 1
- Exit vs 1D: subsonic 1.8% p, 9.5% M; supersonic mass-avg M within 6%; shock exit p within 2.8%, station early
- Mass flux spread: 0.07% supersonic, 15% subsonic
- Receipts: `cases/nozzle-cdv/gates.json`
