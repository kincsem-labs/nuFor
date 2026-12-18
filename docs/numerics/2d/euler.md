---
title: 2D Euler solver
---

The two-dimensional finite-volume Euler solver: HLLC flux, van Leer MUSCL
reconstruction, two-stage Heun time stepping. The inviscid core every later
lane builds on.

## Update

$$U^{n+1} = U^n - \frac{\Delta t}{\Delta x}\left(F_{i+1/2} - F_{i-1/2}\right) - \frac{\Delta t}{\Delta y}\left(G_{j+1/2} - G_{j-1/2}\right)$$

Conservative by construction. Ghosts fill per side before reconstruction
([[numerics/2d/boundaries|boundaries]]); the flux code never branches on
boundary type.

<!-- src: crates/nufor-core/src/solver2d.rs advance2d_capped -->

## Reconstruction

Van Leer limiter on one-sided differences $d_m$, $d_p$:

$$\tilde{p} = 0 \;\; (d_m d_p \le 0), \qquad \tilde{p} = \frac{2\, d_m\, d_p}{d_m + d_p} \;\; (\text{otherwise})$$

Faces extrapolate half a cell each side; the reconstructed state stays inside
the local data (TVD). `muscl = false` falls back to first-order
piecewise-constant. Stretched grids limit physical gradients over true
distances (`face_states_axis`).

<!-- src: crates/nufor-core/src/solver2d.rs van_leer:12, face_states:25 -->

## Flux

Three-wave HLLC in the face frame; wave speeds from the PVRS pressure
estimate:

$$p^* = \max\!\left(0,\; \tfrac{1}{2}(p_L + p_R) - \tfrac{1}{2}(u_N^R - u_N^L)\,\bar\rho\,\bar a\right)$$

Star states follow Toro's closed form; the flux picks $F_L$, $F_R$, $F^{*L}$,
or $F^{*R}$ by contact position. $\rho, p$ floor at 1e-12. Derivation and
receipts: [[numerics/fluxes/hll-vs-hllc|HLL vs HLLC]].

<!-- src: crates/nufor-core/src/hllc2d.rs hllc_flux:56-152 -->

## Time stepping

Two-stage Heun over the single-step operator $\mathcal{L}$:

$$U^{(1)} = U^n + \Delta t_0\,\mathcal{L}(U^n), \quad U^{(2)} = U^{(1)} + \Delta t_1\,\mathcal{L}(U^{(1)}), \quad U^{n+1} = \tfrac{1}{2}\left(U^n + U^{(2)}\right)$$

Each `advance2d` sizes its own $\Delta t$ from the fastest characteristic of
the state it starts from, so $\Delta t_0$ and $\Delta t_1$ can differ
slightly ([[numerics/foundations/time-step|CFL]]).

<!-- src: crates/nufor-core/src/solver2d.rs advance2d_rk2:1293-1314 -->

## Results

| check | band | gate |
|---|---|---|
| vortex order, MUSCL | > 1.55 | `tests/2d_solver.rs` |
| same faces, first order | < 1.15 | same |
| x-aligned Sod rows vs 1D | worst diff < 0.02 | same |
| mass drift, smooth run | < 1e-2 | same |
| positivity | rho > 0 everywhere | asserted |

## See also

- [[numerics/fluxes/hll-vs-hllc|HLL vs HLLC]]
- [[numerics/2d/viscous|Viscous terms]]
- [[numerics/2d/sa-model|Spalart-Allmaras model]]
