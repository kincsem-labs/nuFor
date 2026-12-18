---
title: Ideal-gas equation of state
---

The thermodynamic closure for the perfect-gas lanes: calorically ideal gas
with constant $\gamma$ and $R$, closed by the linear thermal law
$p = \rho R T$. All recovery paths run in the Fortran kernel layer wrapped
by `nufor-core`; the real-gas alternatives live on their own pages
([[numerics/foundations/equilibrium-air|equilibrium air]],
[[numerics/foundations/five-species|five species]]).

## Relations

From the primitive-consistent triple $(\rho, u, e_t)$ the kernels recover,
in order:

$$e_{int} = e_t - \tfrac{1}{2}u^2$$

$$p = (\gamma - 1)\,\rho\, e_{int}, \qquad a = \sqrt{\frac{\gamma p}{\rho}}, \qquad T = \frac{p}{\rho R}, \qquad M = \frac{|u|}{a}$$

$e_{int}$ is specific internal energy, $a$ the acoustic speed that sets the
CFL limit and the characteristic speeds $u \pm a$, $M$ the Mach label used
by boundary conditions and verification. These are the standard
compressible-Euler forms (LeVeque 2002, Toro 2013); the pressure relation is
the one the HLL/HLLC kernels invoke internally on every face.

<!-- src-note: fortran/api/nuforkernels.f90 nfor_eos_pressure lines 141-165; wrappers crates/nufor-core/src/eos.rs eos_pressure / eos_sound_speed / eos_mach / eos_temperature -->

## Admissibility

Every entry point enforces the same validity contract before computing:
$\rho > 0$, $e_{int} > 0$ (equivalently $p > 0$), all components finite,
and arguments in range ($\gamma > 1$ for pressure and sound speed,
$R > 0$ for temperature). Violations return a structured numerical-failure
code instead of writing a garbage state, which is what lets a solver step
that produces negative density or pressure fail loudly at the closure before
the flux update can consume it
([[numerics/foundations/positivity|positivity]]).

## gamma paths

The scalar `gamma` argument is the case-level constant. Two lanes derive an
effective gamma from the state instead: the HLLC flux takes per-side
$\gamma = a^2\rho/p$ so a variable-composition face ranks its waves with
its own gas ([[numerics/fluxes/hll-vs-hllc|HLL vs HLLC]]), and the cut-cell
planar march reads `gamma_of(model)` once per march from the model enum
(`cutcell_planar_march.rs`). The perfect-gas closure itself never varies
gamma inside a face.

## Results

| check | measured | gate |
|---|---|---|
| definition values | exactly representable inputs recover analytic outputs | `crates/nufor-core/tests/eos.rs` |
| Sod left state | $\rho = 1$, $u = 0$, $p = 1$, $\gamma = 1.4$ round trips | same |
| closed loop | `prim_to_cons` / `cons_to_prim` recovers $p$ and $a$ | same |
| rejection matrix | non-positive $\rho$ / $e_{int}$ / $p$, non-finite components, invalid $\gamma$ and $R$, mismatched and empty slices, single-cell calls | same |

## References

- LeVeque, R. J., *Finite Volume Methods for Hyperbolic Problems*, Cambridge
  University Press, 2002.
- Toro, E. F., *Riemann Solvers and Numerical Methods for Fluid Dynamics*,
  3rd ed., Springer, 2013.

## See also

- [[numerics/foundations/state-grid|State and grid]]
- [[numerics/foundations/positivity|Positivity]]
- [[numerics/foundations/equilibrium-air|Equilibrium air]]
