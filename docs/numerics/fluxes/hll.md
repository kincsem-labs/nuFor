---
title: HLL numerical flux
---

The baseline approximate Riemann solver: Harten-Lax-van Leer replaces the
exact Riemann fan with two waves bounding one intermediate state, chosen so
the update stays conservative for any wave speeds that bracket the true
ones. It is the 1D Euler milestone flux; [[numerics/fluxes/hll-vs-hllc|HLL vs
HLLC]] records why the 2D path moved to the three-wave form.

## Construction

For faces whose wave fan straddles zero ($s_L \le 0 \le s_R$), the HLL flux
is the unique constant state consistent with the integral conservation law
across the two waves:

$$F = \frac{s_R\, F_L - s_L\, F_R + s_L\, s_R\,(U_R - U_L)}{s_R - s_L}$$

with $U = (\rho, m, E)$ the conserved state and
$F(U) = (\rho u,\; \rho u^2 + p,\; u(E + p))$ the physical flux. Outside
that window the flux degenerates to the upwind physical flux: $F_L$ when
$s_L \ge 0$, $F_R$ when $s_R \le 0$. Conservatism holds for any
$(s_L, s_R)$; only accuracy depends on the choice.

<!-- src-note: fortran/api/nuforkernels.f90 nfor_hll_flux lines 287-300 (rust wrapper crates/nufor-core/src/flux.rs hll_flux) -->

## Wave speeds: Davis bounds

The kernel brackets the face characteristics from the two states alone, no
Roe average and no iteration:

$$s_L = \min(u_L - a_L,\; u_R - a_R), \qquad s_R = \max(u_L + a_L,\; u_R + a_R)$$

Both sound speeds come through the [[numerics/foundations/eos|ideal-gas
equation of state]], recovered from conserved states with the same
admissibility rules ($\rho > 0$, $e_{int} > 0$, finite everywhere); a bad
face fails with a structured error instead of producing a flux. The
arithmetic-average alternative is documented inconsistent in the literature
and not implemented.

```mermaid
graph TD
    UL["conserved left state"] --> PR["recover u, p, a"]
    UR["conserved right state"] --> PR
    PR --> S["Davis speeds s_L, s_R"]
    S --> B{"location"}
    B -- "s_L >= 0" --> FL["F_L"]
    B -- "s_R <= 0" --> FR["F_R"]
    B -- "otherwise" --> FM["middle formula"]
```

## Results

| check | measured | gate |
|---|---|---|
| identical states | return the physical flux exactly | `crates/nufor-core/tests/hll.rs` |
| supersonic left / right faces | upwind physical flux, exact | same |
| Sod face at $t = 0$ | momentum flux 0.55 to machine precision (`tests/hll.rs` line 80) | same |
| generic subsonic faces | match an independent reimplementation of the formula to 1e-12 | same |
| rejection paths | non-positive $\rho$ / $e_{int}$, non-finite states, invalid $\gamma$, length mismatches | same |

The flux is first-order accurate; the MUSCL layer on top of it buys the
second order measured on [[numerics/2d/euler|the 2D solver page]].

## See also

- [[numerics/fluxes/hll-vs-hllc|HLL vs HLLC]]
- [[numerics/foundations/eos|Ideal-gas EOS]]
- [[numerics/foundations/time-step|CFL time step]]
- [[numerics/1d/euler|1D Euler milestone]]
