---
title: Spalart-Allmaras model
---

The Spalart-Allmaras one-equation RANS model as implemented in nuFor: what
runs per step, how it couples to the mean flow, and the guards that keep an
explicit scheme stable. Chosen first among RANS models for its single extra
scalar, wall treatment that rides the existing viscous machinery, and the
canonical 1994 NASA-Ames reference constants.

## What advances per step

One extra scalar per cell, $\tilde\nu$, transported with the mean flow in
the second-order Heun step:

$$\frac{D\tilde\nu}{Dt} = c_{b1}\,\tilde S\,\tilde\nu + \frac{1}{\sigma}\nabla\!\cdot\!\left[(\nu + \tilde\nu)\nabla\tilde\nu\right] + \frac{c_{b2}}{\sigma}\left|\nabla\tilde\nu\right|^2 - c_{w1} f_w \left(\frac{\tilde\nu}{d}\right)^{2}$$

Eddy viscosity closes on the mean flow:

$$\mu_t = \rho\,\tilde\nu\, f_{v1}(\chi), \qquad \chi = \frac{\tilde\nu}{\nu}$$

<!-- src: crates/nufor-core/src/sa.rs closures/constants:11-108; transport turb2d.rs advance_turb:162 -->

Per step: (1) inviscid Euler update (HLLC, MUSCL); (2) viscous fluxes with
molecular plus eddy viscosity, turbulent Prandtl carrying the eddy heat
flux; (3) `nu_tilde` transported: upwind advection on mean-flow face
velocities, central diffusion at $(\nu + \tilde\nu)/\sigma$ plus the
$c_{b2}/\sigma\,|\nabla\tilde\nu|^2$ cross term, source from the velocity
gradients the viscous pass already has. Stage two re-evaluates everything at
the stage-one state; the Heun average closes the step at the laminar
stepper's order.

## Closures

1994 baseline without trip terms:

$$f_{v1} = \frac{\chi^3}{\chi^3 + c_{v1}^3}, \quad f_{v2} = 1 - \frac{\chi}{1 + \chi f_{v1}}, \quad \tilde S = \max\!\left(s + \frac{f_{v2}\,\tilde\nu}{\kappa^2 d^2},\; c_s\,s\right)$$

$$g = r + c_{w2}(r^6 - r), \quad f_w = g\left(\frac{1 + c_{w3}^6}{g^6 + c_{w3}^6}\right)^{1/6}, \quad r = \min\!\left(\frac{\tilde\nu}{\tilde S\,\kappa^2 d^2},\; 10\right)$$

Constants (`sa.rs`: C_B1..C_S): c_b1 0.1355, c_b2 0.622, sigma 2/3, kappa
0.41, c_w1 the composite c_b1/kappa^2 + (1+c_b2)/sigma, c_w2 0.3, c_w3 2,
c_v1 7.1, cs 0.3. 2D vorticity `s` = |dv/dx - du/dy|. The $c_s s$ floor keeps
$\tilde S$ positive where $f_{v2} < 0$ (freestream); the r clip prevents
division blowups near walls.

## Walls and distance

Solid sides: no-slip mean flow, `nu_tilde` zeroed in the ghost layer (the SA
wall condition); open sides copy interior. Wall distance `d` = perpendicular
distance to the nearest solid grid plane (`wall_dist.rs`); far cells get the
domain size, where destruction vanishes as $1/d^2$.

## Stability under explicit stepping

- source bounded by construction: production linear in `nu_tilde`,
  destruction quadratic, so `nu_tilde = 0` is an exact fixed point;
- the step carries the SA diffusion bound
  $\Delta t < 0.25\, \Delta x^2 / ((\nu + \tilde\nu)/\sigma)$
  (`advance2d_sa_lts`, viscous2d.rs:1287), and `nu_tilde` clips
  non-negative after every step.

Freestream shows the model's known slow decay (at $\chi = 3$, $f_{v2} < 0$
floors and destruction slightly wins); behavior, not instability.

## The production-shear sampler (`sa_production_filter`)

The collocated centered pair admits one discrete artifact: an odd-even
oscillation riding the log layer on the turbulent plate, self-excited from
round-off and saturating near a quarter of the column mean while skin
friction stays settled ([[research/uplus-checkerboard|research note]]). The
production term, sampled from centered differences of the alternating u
itself, regenerates the mode in phase. `[physics.turbulence]
sa_production_filter`:

- `"off"` (default): bare centered velocity; reproduces every march to date
  bit for bit.
- `"even_odd"`: one binomial wall-normal filter step on the velocity samples
  before the vorticity stencil,

$$u_j \leftarrow u_j + \tfrac14\left(u_{j-1} - 2u_j + u_{j+1}\right)$$

whose fourier transfer $\cos^2(\theta/2)$ vanishes exactly at the nyquist
(alternating) wavenumber and equals one at zero wavenumber: constants and
straight ramps survive, resolved mean shear passes undamped, the parity
component feeding the source is annihilated. Edge rows pass through unchanged;
the operator never amplifies.

<!-- src: crates/nufor-core/src/turb2d.rs even_odd_smooth:92-110, sampling branch:262-268 -->

Serial-rust lane only: under mpirun the SA march runs in the Fortran core,
which samples production itself; a non-default value exits with a loud
refusal instead of marching unfiltered numerics under the flag.

## Verification

- closures unit-tested against hand-checked anchors: `fv1(c_v1) = 0.5`,
  `g(0) = 0`, `fw(0) = 0`, `fw(1) = 1` exactly, composite `c_w1` against its
  definition (`tests/sa.rs`).
- `nu_tilde = 0` reproduces the laminar viscous stepper exactly: existing
  laminar cases provably untouched.
- uniform freestream is a fixed point up to the known slow decay; a Gaussian
  peak decays at the analytic heat-kernel rate.
- no-slip channel runs hundreds of coupled steps, state physical,
  `nu_tilde` bounded; the one-sided quadratic-consistent wall shear is exact
  for the linear sublayer and the laminar parabola (Poiseuille hold balances
  to machine precision on the discrete stencil).
- a clean low-Re laminar channel is not turned turbulent: the
  numerically-over-active guard the research note demanded.

Validation verdict, including what remains open:
[[numerics/2d/turbulent-plate|the turbulent plate page]]. Two defects the
validation caught along the way: a stray `+1` in the `fw` denominator (found
by constant-by-constant audit against the published model) and a Blasius
inflow that refused to anchor at the singular leading edge.

## See also

- [[numerics/2d/viscous|Viscous terms]]
- [[numerics/2d/turbulent-plate|Turbulent flat plate]]
- [[formats/case-toml|The case file]]
