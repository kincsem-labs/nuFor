---
title: Catalytic walls
---

The five-species lane advects a dissociated shock layer over an inviscid wall: composition rides the flow, never touches the surface. Real thermal protection is neither inviscid nor inert: atoms recombine on it, dropping formation enthalpy into the wall as heat. This page: diffusive species transport through the viscous shock layer, and the wall condition deciding what happens at the surface. Values and receipts live in [[research/claim-register|the claim register]]; campaign narrative in [[research/results|results]].

## The transport

A viscous park5 case switches from the inviscid lane to the species viscous lane: same RK2 flow stepping, viscous pass after each substep. Mixture transport is Wilke (1950) rules over RP-1232 curve fits per species, viscosity

$$\mu_i = \exp(A_i z^2 + B_i z + C_i), \quad z = \ln T$$

converted from tabulated g/(cm s), mixed as

$$\mu_{mix} = \sum_i \frac{Y_i / M_i}{\sum_j Y_j / M_j} \frac{\mu_i}{\phi_i}, \quad \phi_i = \sum_j \frac{Y_j / M_j}{\sum_k Y_k / M_k}\left(1 + \sqrt{\mu_i / \mu_j}\right)^{1/2}$$

Same rule carries conductivity $k_i$ (quartic in $z$) to the mixture. Below 1000 K the fits fall back to Sutherland air, so the cold freestream never extrapolates a high-T fit out of range. Species diffusion is effective-binary: one $D_{eff}$ per cell from pair fits,

$$J_s = -\rho D_{eff} \nabla Y_s$$

with discrete fluxes built so $\sum_s J_s = 0$ exactly: divergence conserves $\sum_s Y_s = 1$ to roundoff without renormalization crutches (a sweep still renormalizes to kill accumulated drift). The march stays explicit, bounded by the diffusion number. Rather than a global field minimum (which would let the near-vacuum freestream's huge $D/\rho$ crush the whole march), each face pairs with the local stability limit of its two cells; the shock layer steps at its own diffusive pace, the freestream at the acoustic one.

## The wall

Isothermal at `physics.wall_temperature`, no-slip momentum, one of three composition conditions:

- `"none"`: zero gradient, $\partial Y_s/\partial n = 0$. Atoms bounce; wall heats by conduction alone.
- `"full"`: wall composition = equilibrium at $T_{wall}$. Every arriving atom recombines instantly; wall drains atoms and collects their formation enthalpy.
- `"partial"`: accommodates a fraction set by `physics.catalytic_efficiency`.

The fully-catalytic ghost uses the same closed-form equilibrium the chemistry substep relaxes toward, at $T_{wall}$ and near-wall density: degree of dissociation $\alpha$ solves

$$\frac{\alpha^2}{1-\alpha} = \frac{K_c M_{X_2}}{4\rho}, \quad \alpha = \frac{\sqrt{b^2+4b}-b}{2}, \quad b = \frac{K_c M_{X_2}}{4\rho}$$

with the closure's own $K_c$ fits, no new constants. Wall heating carries three pieces: conduction ($-k\,\partial T/\partial n$), catalytic formation-enthalpy flux, enthalpy dragged by species diffusion.

## Accommodation

A binary condition brackets but predicts nothing: metal oxides, nitrides, ceramics sit at different points between the ends. The lane takes that point as accommodation coefficient $\eta$, the fraction of arriving atoms taken and recombined:

$$Y^{wall}_s = (1-\eta)\,Y^{near}_s + \eta\,Y^{eq}_s(T_{wall}, \rho)$$

$\eta = 0$ is the zero-gradient wall, $\eta = 1$ the fully catalytic one; unaccommodated fraction stays in the gas phase, so atom drain and formation enthalpy scale with $\eta$ together and the gas cools a little less.

Mixing $\eta$ into the ghost (rather than scaling the flux afterwards) keeps atom mass balance and energy flux consistent at every value; a post-hoc factor on heat flux would not. It is the model's one surface-kinetics input: not fitted here, not tuned to a case; a measurement of a material's recombination efficiency supplies it, and a surface-kinetic closure could replace it later without disturbing the rest of the lane.

A constant cannot be assumed. Measured O/N atom surface loss probability spans roughly $10^{-5}$ to $10^{-1}$ on realistic surfaces, moving factors of 3-100 with material and state:

| material | measured range | notes |
|---|---|---|
| fused silica | ~$10^{-4}$-$10^{-3}$ | n/a |
| sintered alumina, SiC | ~$10^{-3}$-$10^{-2}$ | Arrhenius branch change near 1400 K (alumina), 1500 K (coated SiC) |
| clean metals | $10^{-3}$-$10^{-1}$ | an oxide or adsorbate layer shifts a metal by an order of magnitude alone: oxidised Ti below $10^{-3}$, clean Ti above 0.05 |

Most data come from coupons in low-pressure plasmas and flow tubes between 300 and 1000 K; an arcjet coupon changes state while it flies. Transfer requires matched surface state, pressure, temperature, which is why the lane takes $\eta$ as an input. References below.

References:

- Borrego et al., *Materials* 16, 1774 (2023), doi:10.3390/ma16051774
- Balat-Pichelin, NATO RTO-EN-AVT-142 paper 12 (2007)
- Oinuma et al., *J. Phys. D* 43, 255202 (2010), doi:10.1088/0022-3727/43/25/255202
- Paul et al., *Plasma Sources Sci. Technol.* 32, 075001 (2023), doi:10.1088/1361-6595/ace129
- Adams & Miller, NASA TSR-4 (1969)

## The accommodation series

Mach 20 nitrogen cylinder, isothermal 1000 K wall (400x200, t = 3 ms), accommodation stepped non-catalytic -> fully catalytic (receipts: `cases/cylinder-m20-park5-visc/gates.json`, ladder from `make_accommodation_cases.py`):

| accommodation | peak wall heat flux | vs non-catalytic | peak face |
|---|---|---|---|
| 0 | 3.746 MW/m2 | 1.000 | (0.963, 0.315) |
| 0.25 | 3.820 MW/m2 | 1.020 | (0.963, 0.315) |
| 0.5 | 3.895 MW/m2 | 1.040 | (0.963, 0.315) |
| 0.75 | 4.230 MW/m2 | 1.129 | (0.963, 0.315) |
| 1 | 4.893 MW/m2 | 1.306 | (0.963, 0.315) |

The ends reproduce the shipped wall-condition pair exactly (the gate checks this against the committed run logs); the peak grows monotonically with accommodation, fastest where atoms are coldest relative to the wall, where reflected atoms are worth the most formation enthalpy.

![Wall heat flux along the surface for each wall accommodation](cyl-park5visc-accommodation-qw.png)

![Heat-flux peak growth folded onto the swept accommodation](cyl-park5visc-qw-bracket.png)

![Atomic nitrogen mass fraction along the stagnation line: catalytic wall drains the near-wall layer](cyl-park5visc-yn-stagline.png)

![Peak wall heat flux against accommodation](cyl-park5visc-accommodation-peak.png)

Fully catalytic run, all fields:

![Temperature field: hottest gas pressed against the stagnation region](../../img/cyl-park5visc-full-t.png)

![Schlieren view](../../img/cyl-park5visc-full-schlieren.png)

![Mach field](../../img/cyl-park5visc-full-mach.png)

![Density field](../../img/cyl-park5visc-full-rho.png)

![Pressure field](../../img/cyl-park5visc-full-p.png)

Non-catalytic run, same grid (cooler shock layer, weaker recombination heating):

![Temperature field](../../img/cyl-park5visc-none-t.png)

![Schlieren view](../../img/cyl-park5visc-none-schlieren.png)

![Mach field](../../img/cyl-park5visc-none-mach.png)

![Density field](../../img/cyl-park5visc-none-rho.png)

![Pressure field](../../img/cyl-park5visc-none-p.png)

## Why the peak flux is withheld

Model study, not a bracket of wall heat flux: near the wall the gradient-length Knudsen number reaches 1089 on density and 9.3 on temperature across the series, ~10% of cells sit above breakdown. Wall heat flux there is not a continuum quantity whatever the conductivity is. First fluid row sampled along rays from body centre (`cases/cylinder-m20-park5-visc/gates.json`):

| ray | first-row T | wall clearance |
|---|---|---|
| nose, 180 deg | 6678 K | 0.0095 m |
| shoulder, 60 deg | 8586 K | 0.0100 m |
| lee, 0 deg | 11233 K | 0.0135 m |
| peak face, 18 deg | 18342 K | 0.0126 m |

Two earlier attributions of the peak are WITHDRAWN (record in [[research/claim-register|the register]]): the boundary-row/cut-cell story (field does not support it; peak sits inside a smooth region, neighbours read 16137/13180/18791 K) and the constant-conductance story (the species lane conducts with Wilke-mixed species conductivities varying in T and composition, `crates/nufor-core/src/species_props.rs`; the constant form belongs to single-species lanes, and the walk-through number predating the far-field repair was never a comparable stream).

| question | answer |
|---|---|
| what the series establishes | the shape of surface-chemistry sensitivity: accommodation moves the peak by 1.31x smoothly across the ladder, so a measured $\eta$ converts straight into a quoted flux |
| what it cannot establish | the absolute number; the wall flow is out of the range where a continuum solution means anything |

That cutoff is the declared closure for this capability. A denser stream or transition-regime resolution is what turns the series into a bracket.

Gates holding the series: ladder ends reproduce the shipped pair; peak grows monotonically with accommodation; every leg carries the continuum diagnostic.

## Using it

A park5 case with `physics.mu > 0` picks the lane automatically:

```toml
[physics]
eos = "park5"
gas = "n2"
mu = 1.716e-5
pr = 0.71
wall_temperature = 1000.0
catalytic_wall = "partial"     # "none", "partial" or "full"
catalytic_efficiency = 0.5      # accommodation, in [0, 1]
```

Shipped pair: `cases/cylinder-m20-park5-visc/case-none.toml` and `case-full.toml`; `make_accommodation_cases.py` writes the whole ladder. Absent `catalytic_wall` means `"none"`; `"partial"` without `catalytic_efficiency` is an error, not a default.

Limits: the blend interpolates limiting conditions rather than solving surface kinetics (Damkohler-type characterisation stands in); $\eta$ is one constant for the whole surface although real materials differ by species and move with temperature and oxidation state; the continuum criterion decides whether any wall number here means anything, and on this case they do not. The lane is laminar; turbulence does not see species fields yet.