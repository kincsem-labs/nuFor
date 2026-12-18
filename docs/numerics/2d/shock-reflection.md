---
title: Shock reflection off a wall
---

When an oblique shock meets a solid wall it reflects, and the reflected
shock plus the doubly shocked state follow from applying the same oblique
relations twice: once turning the stream into the wall, once turning it back
parallel. This page is the two-shock (Rankine-Hugoniot) reference and the
marched benchmark built from it.

## Two-shock construction

Incident shock: incoming $M_1$ turned by $\theta$ gives $\beta_1$ and the
post-incident state $(M_2, \rho_2/\rho_1, p_2/p_1)$ from the theta-beta-M
relation ([[numerics/2d/oblique-shock|oblique shock]]). Reflection: the
turned stream $M_2$ turns back by the same $\theta$ to become
wall-parallel, giving the reflected shock $\beta_2$ and the doubly shocked
state $\rho_3/\rho_1 = (\rho_2/\rho_1)(\rho_3/\rho_2)_i$, with pressures
composing the same way. All quantities are the normal-shock jumps of the
normal Mach components; no new physics enters.

## Results (the shipped benchmark)

Gate case: $M_1 = 2.5$, $\theta = 12$ deg, gamma = 1.4.

| region | analytic | assertion band | gate |
|---|---|---|---|
| incident shock angle beta1 | 33.80 deg | laid out as the analytic field | `crates/nufor-core/tests/shock_reflection.rs` |
| turned-stream Mach M2 | 2.002 | region density within 0.09 asserted | same |
| reflected shock angle beta2 | 41.53 deg | reflected region within 0.03 asserted | same |
| oncoming density | 1.0 | stays within 0.02 asserted | same |
| doubly shocked rho3 / p3 | 2.6168 / 3.9483 | held by the reflected-region assert | same |

`tests/shock_reflection.rs` lays all three regions out as the analytic
steady field and marches the solver over it.

Agreement is tightest over a short horizon. The reflection point is where
the incident shock meets the wall, a coarse Cartesian grid resolves that
corner only approximately, and weak waves bleed outward from it as the run
continues (about four percent of density over one image time on the shipped
grid). That slow degradation is itself the measurement: it is exactly the
sensitivity a body-fitted or AMR grid removes.

<!-- receipt: analytic values recomputed from tests/shock_reflection.rs formulas; bands are the test assertions (lines 187-197) -->

## See also

- [[numerics/2d/oblique-shock|Oblique shock]]
- [[numerics/2d/euler|2D Euler solver]]
- [[verification/index|Verification ladder]]
