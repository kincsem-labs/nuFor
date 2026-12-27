---
title: "Liquid injection method and literature anchor"
---

nuFor carries a Lagrangian droplet lane: droplets evaporate on the d^2-law,
break up under TAB, and exchange mass, energy and species into the gas fields.
Two committed gates close the rung (`cases/liquid-injection/`); momentum
(drag) coupling stays an open gap.

![Diameter squared against time, linear](../img/readme-d2-law.png)

## The d^2-law

A droplet in a hot gas shrinks on the square law.

$$d^2(t) = d_0^2 - K\,t$$

d square falls linear in time; K is the burning rate constant. Gated by
`cases/liquid-injection/d2-law-reference/`, not by assumption.

$$\dot{m} = -\frac{dm}{dt} = \frac{\pi}{4}\,\rho_l\,K\,d$$

Mass loss scales with diameter; the differential form the gate re-derives.

| assumption | what breaks it | lane stance |
|---|---|---|
| quasi-steady gas | fast transients, finite liquid heat-up | reference case holds gas fixed |
| spherical, isolated | dense spray, drop interaction | dilute point-particle only |
| Stefan flow exact | high blowing, strong convection | Spalding number carries it |
| constant properties | large property swings | honest limit, stated |
| Lewis near unity | preferential diffusion | honest limit, stated |

## Breakup model

Taylor Analogue Breakup (O'Rourke and Amsden TAB). Breakup fires when one
auxiliary oscillator coordinate per parcel crosses a critical value.

| number | definition | role in TAB |
|---|---|---|
| We | rho_g u_rel^2 d / sigma | drives deformation |
| Oh | mu_l / sqrt(rho_l sigma d) | damping of the oscillator |
| Re | rho_g u_rel d / mu_l | gas-side transport regime |

TAB is chosen on fit to a point-particle lane, not on validation. No breakup
gate exists yet.

## Two-way gas coupling

| exchange | gas equation | hook point | state |
|---|---|---|---|
| mass (evaporation) | rho | `combustion_viscous_axi.rs:1018` | composes |
| energy (latent + sensible) | e | `combustion_viscous_axi.rs:1019` | composes |
| species (fuel vapor) | y | `combustion_viscous_axi.rs:1025` | composes |
| momentum (drag) | mx, my | per-cell momentum rates, Schiller-Naumann | composes |
| vapor burn-out | chemistry substep | `combustion_march.rs:601` | composes |

The momentum row was the gap as of the method note. The film loop writes density, energy, and species, never the momentum slots, so a droplet drag source is a new surface, not a composition. It has since been built: the two-way coupling lane composes Schiller-Naumann drag onto the gas through per-cell momentum rates, with the closure audit in `cases/liquid-injection/engine-injection-cli/` (receipts carry the parcel-side and gas-side momentum changes; the gate re-derives that they cancel).

## The two gates

Both cases ship with negative controls that must bite.

| gate | identity re-derived | controls |
|---|---|---|
| d^2-law reference | d^2 linear, slope -K, mdot ~ d | zero injection, transient heating, K perturbation |
| engine-injection | burn-out, mass + energy deposit, inert leg | no-injection, inert droplets, frozen chemistry |

The composed case injects droplets into the settled chamber geometry and
re-derives the chamber response bitwise from receipts.

## Honest limits

| claim | status |
|---|---|
| a discrete liquid phase exists | true, `crates/nufor-core/src/spray.rs` |
| a two-way coupling surface exists | true for mass, energy, species; momentum composed since, closure-audited on the CLI lane (see the case receipts) |
| the d^2-law gate is falsifiable | true, zero-dimensional against an analytic form |
| a published K value is checked | false, this gate checks the law, not a tabulated K |
| spray marches under mpirun | true, but single-rank: the case falls to the loud rank-0 serial writer at every rank count, field byte-identical to serial, no speedup (measurement and verdict in [[research/mpi-hardening]], spray section) |

Full rows in [[research/claim-register|the register]].

## Citations

1. Godsave, "Studies of the combustion of drops in a fuel spray", Symp. (Int.) Combustion 4(1):818-830, 1953. https://doi.org/10.1016/S0082-0784(53)80107-4
2. Spalding, "The combustion of liquid fuels", Symp. (Int.) Combustion 4(1):847-864, 1953. https://doi.org/10.1016/S0082-0784(53)80110-4
3. Law, "Recent advances in droplet vaporization and combustion", Prog. Energy Combust. Sci. 8(3):171-201, 1982. https://doi.org/10.1016/0360-1285(82)90011-9
4. Faeth, "Evaporation and combustion of sprays", Prog. Energy Combust. Sci. 9(1-2):1-76, 1983. https://doi.org/10.1016/0360-1285(83)90005-9
5. Sirignano, "Fuel droplet vaporization and spray combustion theory", Prog. Energy Combust. Sci. 9(4):291-322, 1983. https://doi.org/10.1016/0360-1285(83)90011-4
6. O'Rourke, Amsden, "The TAB method for numerical calculation of spray droplet breakup", SAE 872089, 1987. https://doi.org/10.4271/872089
7. Taylor, "The shape and acceleration of a drop in a high-speed air stream", Scientific Papers Vol. 3:457-464, Cambridge UP, 1963.
8. Pilch, Erdman, "Use of breakup time data and velocity history data to predict the maximum size of stable fragments", Int. J. Multiphase Flow 13(6):741-757, 1987. https://doi.org/10.1016/0301-9322(87)90063-2