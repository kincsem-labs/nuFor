---
title: Nozzle cold flow
---

Axisym CDV nozzle (first engine-component case). Validation vs Liou CDV (AIAA 87-0355, NPARC/WIND): cosine area law, 3 exit p-ratios covering every 1D regime.

## Geometry

Area law, archive units:

$$
A(x) = \begin{cases}
1.75 - 0.75\cos\left((0.2x - 1)\pi\right), \quad 0 \le x < 5 \\
1.25 - 0.25\cos\left((0.2x - 1)\pi\right), \quad 5 \le x \le 10
\end{cases}
$$

A(0)=2.5, A(5)=1.0 (throat), A(10)=1.5; r(x)=√(A/π) → 0.892/0.564/0.691. Polygon mask (61 pts), south = axis, inviscid axi Euler 160×48.

## Boundary conditions

BCs: reservoir inflow + subsonic back-pressure outflow.

**Reservoir inflow** (W): stagnation state expands to local face p:

$$
p_{ghost} = p_{int}, \quad
T_{ghost} = T_t \left(\frac{p_{int}}{p_t}\right)^{(\gamma-1)/\gamma}, \quad
\rho_{ghost} = \frac{p_{int}}{R T_{ghost}}, \quad
u_{ghost} = \sqrt{2 c_p (T_t - T_{ghost})}
$$

Not fixed: upstream compression → ghost denser/slower (acoustic feedback supersonic inflow lacks). Tangential vel = 0 (no swirl injection; prior bug used expansion speed → inlet ringing).

**Subsonic outflow** (E): copies interior, pins ghost p to back value. Supersonic cases use supersonic outflow. Restart chaining (`[time] restart_in/restart_out`) splits long marches.

## The three regimes

A_e/A_t=1.5, γ=1.4 → 1D criticals: 1st (sonic throat) p_e/p_t=0.8805, 3rd (full-sup) 0.1602, shock-at-exit 0.1263.

- **0.89**: just above first critical, subsonic throughout, no choke
- **0.75**: choked with normal shock in divergent section; 1D places it at x = 7.56
- **0.16**: just below third critical, fully supersonic downstream, 1D exit Mach 1.854

1D ref (quasi-1D isentropic + NS jump at pressure-match) = analytic gate. 2D differs by radial dist 1D folds; centerline/exit profiles compare directly; wall deviation = answer, not error.

## Results

Deep-converged (t=160-400; exit M steady).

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

**0.89**: never chokes; exit CL p/pt 0.874 vs 0.890 (1.8%). Exit M 0.372 CL / 0.336 mass-avg vs 1D 0.411; core flux −7.5%; plane spread 15% (transients). CL M peak 0.49@throat, smooth decel.

**0.16**: throat choked (CL M=1.017@x=5); mass flux conserved 0.07% (tightest). Exit profile: M min on axis (1.714), peak mid-radius, drops at rim. Mass-avg 1.742 (~6% < 1D). Gap geometric: staircase ~4% under analytic throat (0.957 vs 1.0).

**0.75**: choked, M~1.6 past throat; NS at x=5.75-6.2 vs 1D 7.56 (early; staircase ripple). Exit p matches (0.729 vs 0.750); shock station + post-shock wall p weakest (captured ≠ resolved). Cut cells = ladder answer.

## The staircase caveat

Staircase: step-induced ripple (throat ~4% under analytic; post-shock noise at discontinuity). CL/exit gates clean (axis far from steps); wall dist as-is w/ caveat.

CL Mach offset + wall-p ripple:

![centerline Mach vs 1d](nozzle-cdv-mach.png)

![wall pressure vs 1d](nozzle-cdv-wallp.png)

## Gates

- Throat: choked runs reach M = 1 at x = 5; subsonic stays < 1
- Exit vs 1D: subsonic 1.8% p, 9.5% M; supersonic mass-avg M within 6%; shock exit p within 2.8%, station early
- Mass flux spread: 0.07% supersonic, 15% subsonic
- Receipts: `cases/nozzle-cdv/gates.json`
