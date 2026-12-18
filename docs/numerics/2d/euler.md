---
title: 2D Euler solver
---

The two-dimensional finite-volume Euler solver: an HLLC Riemann flux with
van Leer MUSCL reconstruction, marched second order in time by an explicit
two-stage Heun step. It is the inviscid core every later lane (viscous,
SA, axisymmetric, cut cells) builds on.

## The update

Each cell advances by the face-flux divergence over its own width:

$$U^{n+1} = U^n - \frac{\Delta t}{\Delta x}\left(F_{i+1/2} - F_{i-1/2}\right) - \frac{\Delta t}{\Delta y}\left(G_{j+1/2} - G_{j-1/2}\right)$$

$U$ is the conserved state $(\rho, \rho u, \rho v, \rho e_t)$; $F$ and $G$
are the HLLC fluxes across the vertical and horizontal faces. The step is
conservative by construction: every interior face flux enters one cell with
one sign and its neighbor with the other.

<!-- src-note: crates/nufor-core/src/solver2d.rs advance2d_capped (update loop) -->

## Reconstruction: van Leer MUSCL

Interface states come from piecewise-linear extrapolation with the van Leer
(harmonic-mean) limiter. With one-sided differences $d_m = p_i - p_{i-1}$ and
$d_p = p_{i+1} - p_i$:

$$\tilde{p}_i = \begin{cases} 0 & d_m d_p \le 0 \\ \dfrac{2\, d_m\, d_p}{d_m + d_p} & \text{otherwise} \end{cases}$$

and the face values extrapolate half a cell each side, $p^-= p_i +
\tfrac{1}{2}\tilde{p}_i$, $p^+ = p_{i+1} - \tfrac{1}{2}\tilde{p}_{i+1}$.
The limiter zeroes at extrema and harmonically averages monotone pairs, so
the reconstructed state stays inside the local data (TVD). With `muscl =
false` the scheme falls back to piecewise-constant first-order HLLC; the
tests separate the two to measure the order the limiter buys.

<!-- src-note: crates/nufor-core/src/solver2d.rs van_leer line 12, face_states line 25 -->

On a non-uniform rectilinear grid the limiter acts on physical one-sided
gradients over true distances and the extrapolation runs to the true face
positions, with ghost centers reflected across boundary faces
(`face_states_axis`). Uniform axes keep the scalar fast path bit for bit.

## Flux: three-wave HLLC

`hllc_flux` rotates the two primitive states into the face frame (normal
component plus one passive tangent), floors $\rho$ and $p$ at 1e-12 so an
overshoot cannot poison the sound-speed square root, and takes per-side
effective gammas from the states themselves ($\gamma = a^2\rho/p$) so a
variable-composition face ranks correctly. Wave speeds come from a PVRS
pressure estimate:

$$p^* = \max\!\left(0,\; \tfrac{1}{2}(p_L + p_R) - \tfrac{1}{2}(u_N^R - u_N^L)\,\bar\rho\,\bar a\right)$$

with $\bar\rho, \bar a$ the arithmetic face averages; the estimate sharpens
the ranking so a rarefaction head is not under-ranked by a low-density
neighbor (Davis-style bounding manufactured negative pressures here; see
[[numerics/foundations/positivity|positivity]]). The star pressure and contact
speed follow the Toro closed form, the star states are built per side, and
the flux picks $F_L$, $F_R$, $F^{*L}$, or $F^{*R}$ by the location of the
contact relative to the face. Full derivation and receipts:
[[numerics/fluxes/hll-vs-hllc|HLL vs HLLC]].

<!-- src-note: crates/nufor-core/src/hllc2d.rs hllc_flux lines 56-152 -->

## Time stepping: two-stage Heun

The spatial accuracy is only second order if the integrator is, so
`advance2d_rk2` runs the predictor-corrector pair over the single-step
operator $\mathcal{L}$:

$$U^{(1)} = U^n + \Delta t_0\,\mathcal{L}(U^n), \qquad U^{(2)} = U^{(1)} + \Delta t_1\,\mathcal{L}(U^{(1)}), \qquad U^{n+1} = \tfrac{1}{2}\left(U^n + U^{(2)}\right)$$

<!-- src-note: crates/nufor-core/src/solver2d.rs advance2d_rk2 lines 1293-1314: two consecutive advance2d calls on a clone, then the 0.5/0.5 blend -->

One implementation detail differs from the textbook form: every `advance2d`
call sizes its own increment from the fastest characteristic over the cells
of the state it starts from,

$$\Delta t = \mathrm{cfl}\,\frac{\min(\Delta x, \Delta y)}{s_{\max}}, \qquad s_{\max} = \max_k \left(\max(|u_k|, |v_k|) + a_k\right),$$

so $\Delta t_0$ and $\Delta t_1$ can differ slightly on a stiff field; the
step reported for logging is the one sized from the start state
([[numerics/foundations/time-step|CFL control]]).

```mermaid
flowchart LR
    U["state U^n"] --> P["predictor stage<br/>advance2d"]
    P --> C["corrector stage<br/>advance2d"]
    C --> A["average<br/>0.5 (U^n + U^(2))"]
    A --> U
```

## Boundaries

Ghost cells are filled per side before reconstruction, so the flux step is
unchanged; the full condition vocabulary lives on
[[numerics/2d/boundaries|the boundaries page]]. This page's default path is
transmissive ghosts.

## Results

| check | measured | gate |
|---|---|---|
| smooth vortex convergence order, MUSCL | above 1.55, second-order band | `crates/nufor-core/tests/2d_solver.rs` |
| same face field, first-order HLLC | below 1.15 (order separation asserted) | same |
| x-aligned Sod rows vs the 1D solver | worst row density diff below 0.02 asserted (`tests/2d_solver.rs`) | same |
| mass conservation | 1D reflective tube: relative mass+energy drift below 1e-10 (`tests/euler.rs`); smooth 2D vortex run: below 1e-2 (`tests/2d_solver.rs`) | both |
| density positivity | asserted everywhere, floors at 1e-12 hold | `hllc2d.rs` |

Supersonic inflow/outflow, slip-wall, symmetry, and reservoir conditions are
boundary-milestone features documented on the boundaries page, not gaps here.

## See also

- [[numerics/fluxes/hll-vs-hllc|HLL vs HLLC]]
- [[numerics/2d/viscous|Viscous terms]], the layer this update carries
- [[numerics/2d/sa-model|Spalart-Allmaras model]]
- [[numerics/2d/boundaries|2D boundary conditions]]
