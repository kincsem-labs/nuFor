---
title: Supersonic cylinder
---

The first blunt-body case: a Mach-2 stream over a circular cylinder produces
a detached bow shock standing off ahead of the stagnation point. The standoff
distance and post-shock density are pinned by the normal-shock relations at
the nose, which makes the case an exact-reference check on the immersed-body
path.

## The normal-shock reference

At the stagnation point the flow decelerates isentropically after crossing a
locally normal shock, so the compression ratio is the 1D Rankine-Hugoniot
value at the face-normal Mach:

$$\frac{\rho_2}{\rho_1} = \frac{(\gamma+1) M_1^2}{(\gamma-1) M_1^2 + 2}$$

which at $M_1 = 2$, $\gamma = 1.4$ gives 2.667. The stagnation-point peak
sits a little above that ratio (isentropic compression continues past the
shock), and the shock front itself stands several cells ahead of the surface:
a blunt body at supersonic speed cannot attach its shock.

<!-- receipt: tests/cylinder.rs rho2_over_rho1 (lines 19-22) implements exactly this ratio -->

## The immersed body

A circular body is cut from the Cartesian mesh: cells whose centers fall
inside freeze to a quiescent reference state, and the fluid ring adjacent to
the surface has its surface-normal velocity removed each step (slip wall,
tangential velocity carried, zero-gradient density and pressure). Domain:
Mach 2 in $+x$ over a cylinder centered $(1.2, 0.5)$, radius 0.25;
supersonic inflow west, supersonic outflow east, slip walls north and south.

```mermaid
flowchart LR
    FS["freestream M=2"] --> BS["bow shock<br/>detached, r_h > nose"]
    BS --> SL["shock layer<br/>rho -> rho2/rho1 ~ 2.67"]
    SL --> ST["stagnation<br/>peak rho a bit above 2.67"]
    ST --> WK["wake<br/>low-density behind body"]
```

## Results

| check | analytic anchor | assertion band | gate |
|---|---|---|---|
| upstream density | 1.0 (undisturbed inflow) | within 0.05 | `crates/nufor-core/tests/cylinder.rs` |
| stagnation-line peak density | rho2/rho1 = 2.667 at M2 | band 2.3 to 3.3 asserted | same |
| detachment | standoff > 0 | more than 2 cell widths asserted | same |

The frozen disc, the compression arc ahead of it, and the low-density wake
are what the quasi-steady density field shows; the figure-free table above is
the citable form.

## See also

- [[numerics/2d/boundaries|2D boundary conditions]]
- [[numerics/2d/oblique-shock|Oblique shock]]
- [[numerics/2d/cut-cells|Cut cells]], the fractional-geometry successor to the mask
