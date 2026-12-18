---
title: Keeping the solution positive
---

A compressible solver that allows negative density or pressure is a crash
with a stack trace. nuFor protects positivity structurally first (wave-speed
ranking, CFL sizing, limiting) and keeps floors plus diagnostics for the
corners those cannot reach. This page names each layer and where it lives.

## Why negatives appear at all

Reconstruction extrapolates primitives beyond the cell averages, and
extrapolation is not bounded on the cell: a limiter that mis-ranks waves or
an over-optimistic CFL overshoots exactly the densest or most rarefied
cell, and the multi-stage update then interpolates through a negative
intermediate. Shocks and near-vacuum states are where discrete schemes slip.

## Layer 1: wave-speed ranking (structural)

Walking shock relations in the verification suites, the most common surprise
was pressure estimated slightly negative by a Davis-style bounding estimate
while the true Riemann problem was fine. The 2D/3D HLLC flux replaced crude
contact bounding with the PVRS pressure estimate,

$$p^* = \max\!\left(0,\; \tfrac{1}{2}(p_L + p_R) - \tfrac{1}{2}(u_N^R - u_N^L)\,\bar\rho\,\bar a\right),$$

whose explicit `max(0, .)` floor removes the systematically wrong ranking
that manufactured those negatives
([[numerics/fluxes/hll-vs-hllc|HLL vs HLLC]], hllc2d.rs lines 84-100). The
floor stays for genuine corner cases; the ranking choice means it is almost
never reached.

## Layer 2: state floors (defensive)

The flux clamps $\rho$ and $p$ to 1e-12 before they touch a square root or
a division (`rl = left.rho.max(1e-12)` and friends, hllc2d.rs lines 59-70),
so a reconstruction overshoot degrades to a slightly wrong but finite state
rather than a NaN that poisons the field. Sound speeds clamp at the same
floor.

One caveat, stated plainly: the reacting lane carries an additional
internal-energy floor tied to its chemistry closure, and the hypersonic
lanes deliberately have none (`tests/internal_energy_floor.rs` asserts the
equilibrium-air lane runs floor-free, because a hypersonic flow's internal
energy legitimately goes negative against a zero floor).

## Layer 3: CFL sizing (stability)

Too high a Courant number and the local Riemann solution coalesces into a
state that is no longer a convex combination of the cell averages, losing
positive preservation. The step is sized from the fastest characteristic
over the current state ([[numerics/foundations/time-step|CFL control]]);
shipped cases run cfl 0.4 to 0.5, inside the a-priori band for the HLLC
family. Cut cells add the volume-fraction bound
([[numerics/2d/cut-cells|cut cells]]).

## Layer 4: diagnostics (detection)

`check_physical` scans the field for the failure mode anyway and reports a
blow-up reason instead of propagating garbage
([[numerics/foundations/diagnostics|diagnostics]]). On drained cells the
reset policy is a vacuum seed rather than a rescale, because the rescale
factor overflows once the density underflows.

## See also

- [[numerics/foundations/eos|Ideal-gas EOS]]
- [[numerics/fluxes/hll|HLL flux]]
- [[numerics/foundations/time-step|CFL time step]]
- [[numerics/foundations/diagnostics|Diagnostics]]
