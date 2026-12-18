---
title: Supersonic cylinder
---

First blunt-body case: a Mach-2 stream over a cylinder produces a detached
bow shock. The nose compression ratio is pinned by the normal-shock
relations, making standoff and post-shock density exact-reference checks.

## Reference

At the stagnation point the flow crosses a locally normal shock, then
decelerates isentropically:

$$\frac{\rho_2}{\rho_1} = \frac{(\gamma+1) M_1^2}{(\gamma-1) M_1^2 + 2} = 2.667 \;(M_1 = 2,\; \gamma = 1.4)$$

The stagnation peak sits a little above the ratio; the front stands several
cells off the surface (a blunt body cannot attach its shock).

<!-- src: crates/nufor-core/tests/cylinder.rs rho2_over_rho1:19-22 -->

## Body treatment

Cells inside the cylinder freeze to a quiescent reference; the fluid ring at
the surface loses its normal velocity each step (slip wall, tangential
velocity carried, zero-gradient scalars). Domain: Mach 2 in $+x$, cylinder
center $(1.2, 0.5)$ radius 0.25, supersonic inflow west / outflow east, slip
walls north and south.

## Results

| check | anchor | assert | gate |
|---|---|---|---|
| upstream rho | 1.0 | within 0.05 | `tests/cylinder.rs` |
| stagnation peak rho | 2.667 | band 2.3 to 3.3 | same |
| detachment | standoff > 0 | > 2 cell widths | same |

## See also

- [[numerics/2d/boundaries|2D boundary conditions]]
- [[numerics/2d/oblique-shock|Oblique shock]]
- [[numerics/2d/cut-cells|Cut cells]], the fractional-geometry successor
