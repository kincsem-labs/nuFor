---
title: Supersonic wedge and oblique shock
---

A supersonic stream turning through a wedge is the canonical 2D
compressible problem, and the whole shock system is described in closed form
by the theta-beta-Mach relations. The solver is checked against that exact
reference: an oblique shock is a steady solution, so a correct scheme holds
it in place.

## The theta-beta-M relation

For incoming Mach $M_1$ and turn angle $\theta$, the weak-branch shock sits
at angle $\beta$ from the incoming direction, solving

$$\tan\theta = \frac{2}{\tan\beta}\,\frac{M_1^2 \sin^2\beta - 1}{M_1^2(\gamma + \cos 2\beta) + 2}$$

The downstream state is the normal-shock jump applied to the normal component
$M_{1,n} = M_1 \sin\beta$:

$$\frac{\rho_2}{\rho_1} = \frac{(\gamma+1) M_{1,n}^2}{(\gamma-1) M_{1,n}^2 + 2}, \qquad \frac{p_2}{p_1} = 1 + \frac{2\gamma}{\gamma+1}\left(M_{1,n}^2 - 1\right), \qquad M_{2,n}^2 = \frac{M_{1,n}^2 + \frac{2}{\gamma-1}}{\frac{2\gamma}{\gamma-1} M_{1,n}^2 - 1}$$

with $M_2 = M_{2,n} / \sin(\beta - \theta)$. The test inverts the first
relation by bisection on the weak branch and takes the jumps verbatim
(`tests/oblique_shock.rs` lines 13-56); this page quotes the same formulas.

## Results (gate case, gamma = 1.4)

| quantity | analytic | measured band | gate |
|---|---|---|---|
| shock angle beta (M1 = 2, theta = 10 deg) | 39.31 deg | shock line fixed at that angle | `tests/oblique_shock.rs` |
| post-shock density ratio | 1.4584 | region average within 0.06 asserted | same |
| post-shock pressure ratio | 1.7066 | same march | same |
| downstream Mach | 1.641 | implied by the held states | same |
| freestream side | rho = 1 exactly | stays within 0.02 asserted | same |

The domain splits along the shock line $y = x\tan\beta$ (turned stream
below, free stream above) and marches; because the oblique shock is exact,
the check is stationarity plus region averages, not a convergence rate.
Push the turn harder (larger theta) and the post-shock state follows the
relations until the shock detaches, where the weak branch ends.

<!-- receipt: values recomputed from the same formulas as tests/oblique_shock.rs (GAMMA=1.4); assertion bands are the test's own -->

## See also

- [[numerics/2d/euler|2D Euler solver]]
- [[numerics/2d/shock-reflection|Shock reflection]]
- [[verification/index|Verification ladder]]
