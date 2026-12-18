---
title: Supersonic wedge and oblique shock
---

A supersonic stream turning through a wedge is described in closed form by
the theta-beta-Mach relations; an oblique shock is a steady solution, so the
solver check is stationarity plus region averages against the exact reference.

## The relations

Weak branch, incoming $M_1$, turn $\theta$, shock angle $\beta$:

$$\tan\theta = \frac{2}{\tan\beta}\,\frac{M_1^2 \sin^2\beta - 1}{M_1^2(\gamma + \cos 2\beta) + 2}$$

Downstream state, normal component $M_{1,n} = M_1 \sin\beta$:

$$\frac{\rho_2}{\rho_1} = \frac{(\gamma+1) M_{1,n}^2}{(\gamma-1) M_{1,n}^2 + 2}, \qquad \frac{p_2}{p_1} = 1 + \frac{2\gamma}{\gamma+1}\left(M_{1,n}^2 - 1\right), \qquad M_2 = \frac{M_{2,n}}{\sin(\beta - \theta)}$$

<!-- src: crates/nufor-core/tests/oblique_shock.rs weak_shock_angle/shock_state:13-56 (same formulas) -->

## Results (gate case, gamma = 1.4)

| quantity | analytic | assert | gate |
|---|---|---|---|
| beta (M1 = 2, theta = 10 deg) | 39.31 deg | shock line fixed | `tests/oblique_shock.rs` |
| rho2/rho1 | 1.4584 | region avg within 0.06 | same |
| p2/p1 | 1.7066 | same march | same |
| M2 | 1.641 | implied | same |
| freestream rho | 1 | within 0.02 | same |

Analytic values recomputed from the cited test formulas; bands are the
test's own assertions. Larger turns follow the relations until detachment.

## See also

- [[numerics/2d/euler|2D Euler solver]]
- [[numerics/2d/shock-reflection|Shock reflection]]
- [[verification/index|Verification ladder]]
