---
title: "Liquid injection method and literature anchor"
---

nuFor carries gas-phase combustion and a blown-in wall film, but no discrete liquid phase. The lane scoped here injects droplets that evaporate and break up, exchanging mass, energy, and momentum source terms into the gas Euler fields, then burns the vapor. The verdict table names what composes, what to build, and the gate that closes the rung.

## Verdict

Three buckets, each with a receipt into `crates/nufor-core/src/`. "Possible today" means the machinery ships and a droplet lane composes onto it without new solver code. No Lagrangian carrier exists in the tree; a grep for `droplet`, `spray`, and `parcel` over the crates finds only the zero-dimensional ignition schema.

| bucket | item | receipt |
|---|---|---|
| possible today | planar conservation update a source term enters | `combustion_march.rs:218-221` |
| possible today | axisymmetric conservation update, plus its p/r geometric source | `combustion_march.rs:468-471` |
| possible today | per-cell mass/energy/species source injection (the film deposit pattern) | `combustion_viscous_axi.rs:1009-1025` |
| possible today | operator-split stiff cell integrator the vapor burns through | `combustion_march.rs:601`, `chem_kernel.rs:47` |
| possible today | rank-local cell band, the MPI precedent for parcels living with cells | `combustion_march.rs:687,712`, `cutcell_combustion_mpi.rs:672` |
| possible today | species upwind transport on face mass fluxes (evaporated fuel advects) | `species_transport.rs:45` |
| possible today | closure state reads a droplet gas boundary needs (p, T, a, energy floor) | `combustion_closure.rs:55,98,106`, `chem_lane.rs:162` |
| possible today | choked injector flux and lumped tank blowdown an injector reuses | `feed_system.rs:62,94` |
| possible today | reservoir ghost carrying an injection composition over an area | `solver2d.rs:177,192`, `axi.rs:237` |
| possible today | CLI-side coupling loop: sample a field, step a lumped body, rewrite a ghost | `main.rs:1921-1930` |
| needs new code | a Lagrangian point-particle carrier (position, velocity, diameter, temperature, ODE) | none in tree; the core build |
| needs new code | droplet drag momentum source on the gas (mx, my) | deposit loop touches rho/e/y only, `combustion_viscous_axi.rs:1018-1025` |
| needs new code | a named breakup model (TAB or RKH) | none in tree |
| needs new code | parcel tracking and cell ownership under MPI | the band precedent generalizes, but no carrier to own |
| needs new physics | dilute-spray assumptions: no collision, coalescence, or turbulence modulation | out of a point-particle lane |
| needs new physics | a droplet flame-sheet structure distinct from finite-rate gas chemistry | nuFor carries gas omega only, `chem_kernel.rs:179` |

The gas side is a solved problem in nuFor. The conservation update, the per-cell source injection, the operator-split chemistry, and the rank-local band partition all ship and are gated on other cases. What is missing is the liquid phase itself: a particle carrier, its evaporation and breakup ODEs, and the drag momentum source the film loop does not carry.

## The d^2-law

A droplet in a hot gas shrinks on the square law. The classical form is due to Godsave and Spalding, and Law and Faeth review it and its limits.

$$d^2(t) = d_0^2 - K\,t$$

d square falls linear in time; K is the burning rate constant. Gated by the reference case in this note, not by any existing gate.

$$\dot{m} = -\frac{dm}{dt} = \frac{\pi}{4}\,\rho_l\,K\,d$$

mass loss scales with diameter; the differential form the gate re-derives. Gated by the reference case, not by any existing gate.

The law assumes a quasi-steady gas phase, since the regression speed is slow against the gas diffusion time. It assumes spherical symmetry and an isolated drop in quiescent or laminar gas. It holds constant properties and a Lewis number near unity, and the Spalding transfer number folds the Stefan-flow blowing correction into K.

The quantity a gate re-derives is the linearity of d^2 in time, with a constant slope equal to minus K, plus the mass-loss rate scaling with diameter. The reference experiment is single-drop burning in a stagnant oxidizer, the Godsave and Spalding setup. A published K value is a separate number gate that needs nuFor's own gas transport to be right; this gate checks the law, not a tabulated K.

| assumption | what breaks it | lane stance |
|---|---|---|
| quasi-steady gas | fast transients, finite liquid heat-up | reference case holds gas fixed |
| spherical, isolated | dense spray, drop interaction | dilute point-particle only |
| Stefan flow exact | high blowing, strong convection | Spalding number carries it |
| constant properties | large property swings across the flame | honest limit, stated |
| Lewis near unity | preferential diffusion | honest limit, stated |

## Breakup model

The named model is Taylor Analogue Breakup, the O'Rourke and Amsden TAB method. TAB fits a point-particle lane because it reduces a deforming drop to one auxiliary oscillator coordinate per parcel. Breakup fires when that coordinate crosses a critical value, a per-parcel scalar test, not an interface resolution.

The analogy is Taylor's damped spring-mass mapping for a drop in a high-speed stream. The controlling dimensionless numbers are the Weber, Ohnesorge, and Reynolds numbers of the parcel relative to the local gas. The Pilch and Erdman correlation anchors fragment size if a breakup gate is ever added.

| number | definition | role in TAB |
|---|---|---|
| We | rho_g u_rel^2 d / sigma | drives deformation |
| Oh | mu_l / sqrt(rho_l sigma d) | damping of the oscillator |
| Re | rho_g u_rel d / mu_l | gas-side transport regime |

TAB is chosen on fit to a point-particle lane, not on validation. No breakup gate exists yet, and the note claims none.

## Two-way gas coupling

A droplet exchanges three things with the gas it sits in. It gives up mass to evaporation, latent and sensible energy, and momentum through relative velocity. The droplet ODE integrates inside the cell's own gas state, read through the conserved-to-primitive map and the lane closure.

The clean existing surface for the mass, energy, and species exchange is the blown-in film deposit loop. It already builds per-cell mass, energy, and species source rates and adds them to the conserved state and the species field. A droplet evaporation source drops into the same pattern.

| exchange | gas equation | hook point | state |
|---|---|---|---|
| mass (evaporation) | rho | `combustion_viscous_axi.rs:1018` | composes |
| energy (latent + sensible) | e | `combustion_viscous_axi.rs:1019` | composes |
| species (fuel vapor) | y | `combustion_viscous_axi.rs:1025` | composes |
| momentum (drag) | mx, my | none; deposit loop carries no momentum | needs new code |
| vapor burn-out | chemistry substep | `combustion_march.rs:601` | composes |

The momentum row is the honest gap. The film loop writes density, energy, and species, never the momentum slots, so a droplet drag source is a new surface, not a composition.

The axisymmetric update already carries a geometric p/r source in the radial momentum line. The conservation update accepts a per-cell source, but no droplet-drag source exists to fill it.

Under MPI a parcel lives with the cells that hold it. The rank-local chemistry band is the model: a cell's step depends only on its own state, so each rank integrates only its own band and the merged field reproduces bitwise. No parcel crosses a rank seam mid-step.

## Gate design

The gate is a design, not an implementation. No code ships in this note. Two cases, each with negative controls that must bite.

> Implementation: the two cases below now ship as `cases/liquid-injection/d2-law-reference/` and `cases/liquid-injection/engine-injection/`, with committed gates, receipts and provenance; see the claim register's liquid-injection rows for what each gate holds.

### d^2-law reference case

A quiescent or laminar-heated gas holds a fixed state, and injected droplets evaporate against it. The gate re-derives d^2(t) linear in time from the droplet's own diameter-squared record, with a constant slope minus K, and the mass-loss rate scaling with diameter. The droplet ODE is a zero-dimensional test against an analytic closed form, so cell size does not enter and the gate is falsifiable at any grid.

| step | action | acceptance |
|---|---|---|
| 1 | hold a fixed gas state, inject one droplet | droplet ODE reads the cell gas state |
| 2 | march, record diameter-squared per step | record carries d^2(t) |
| 3 | regress d^2 against t | slope constant, minus K, residual within band |
| 4 | check mass-loss rate against diameter | dm/dt scales with d |

Negative controls, each must bite:

| control | must show |
|---|---|
| zero injection | gas march bitwise equal to the unforced field |
| transient liquid heating on | early-time d^2 deviates from linear, residual exceeds band |
| K perturbed by a stated factor | slope shifts by the same factor |

The transient-heating control is the one that proves sensitivity: a finite liquid heat-up violates the quasi-steady assumption, so the linearity residual must grow past tolerance. A gate that cannot break under that control is not falsifiable.

### Composed engine-injection case

Droplets inject into an existing combustion geometry, the chamber-throat or engine-integrated lane. The gate composes the result: droplet burn-out and the chamber response, re-derived bitwise from the marched receipts. This is the case that proves the two-way coupling closes, not just the isolated droplet law.

| step | action | acceptance |
|---|---|---|
| 1 | inject droplets into the settled chamber geometry | march runs, droplets burn out |
| 2 | gate the composed chamber response | bitwise re-derivation from receipts |
| 3 | gate droplet burn-out | total vapor equals injected liquid mass |

Negative controls, each must bite:

| control | must show |
|---|---|
| no injection leg | chamber march bitwise equal to the existing settled leg |
| inert droplets (no evaporation) | momentum-only coupling, pressure response differs from evaporating |
| chemistry frozen (react off) | vapor does not burn, isolating evaporation and transport |

Gate files are planned, named here so the design is checkable: `cases/d2-law-reference/gates.py` and `cases/engine-injection/gates.py`. Neither exists. The zero-injection and no-injection controls follow the zero-amplitude bit-identity precedent the driven combustion rung already ships.

## Honest limits

This rung claims a method and a falsifiable gate, not a result. No number here is tuned or measured. The d^2-law gate checks linearity and constant slope, not a published K value; matching a specific experiment is a separate number gate that needs nuFor's gas transport validated first.

The breakup model is chosen on fit to a point-particle lane, not validated, and no breakup gate exists. The lane is dilute point-particle: no droplet collision, coalescence, or turbulence modulation. The droplet drag momentum source is a new surface the film loop does not carry.

The claim register stays pointer-only until a gate backs a row.

| claim | status |
|---|---|
| a discrete liquid phase exists | false, no carrier in tree |
| a two-way coupling surface exists | true for mass, energy, species; false for momentum |
| the d^2-law gate is falsifiable | true, zero-dimensional against an analytic form |
| any number here is tuned or measured | false, design only |

## Citations

Every URL fetched and content-checked during this research pass. The seven doi.org resolvers answer 200; the Trinity archive link answers 200. The ScienceDirect and ResearchGate landing pages answer 403 to a bare client but were content-checked through search.

1. Godsave, G.A.E., "Studies of the combustion of drops in a fuel spray: the burning of single drops of fuel", Symposium (International) on Combustion 4(1):818-830 (1953). Primary source for the d^2-law and single-drop burning. https://doi.org/10.1016/S0082-0784(53)80107-4
2. Spalding, D.B., "The combustion of liquid fuels", Symposium (International) on Combustion 4(1):847-864 (1953). Primary source for the Spalding transfer number that carries Stefan flow into K. https://doi.org/10.1016/S0082-0784(53)80110-4
3. Law, C.K., "Recent advances in droplet vaporization and combustion", Progress in Energy and Combustion Science 8(3):171-201 (1982). Review of the classical d^2-law and its limits. https://doi.org/10.1016/0360-1285(82)90011-9
4. Faeth, G.M., "Evaporation and combustion of sprays", Progress in Energy and Combustion Science 9(1-2):1-76 (1983). Spray evaporation and the dense-spray regime this lane excludes. https://doi.org/10.1016/0360-1285(83)90005-9
5. Sirignano, W.A., "Fuel droplet vaporization and spray combustion theory", Progress in Energy and Combustion Science 9(4):291-322 (1983). Droplet vaporization theory and the quasi-steady gas phase. https://doi.org/10.1016/0360-1285(83)90011-4
6. O'Rourke, P.J., Amsden, A.A., "The TAB method for numerical calculation of spray droplet breakup", SAE Technical Paper 872089 (1987). The named breakup model, the Taylor-analogy oscillator per parcel. https://doi.org/10.4271/872089
7. Taylor, G.I., "The shape and acceleration of a drop in a high-speed air stream", in The Scientific Papers of G.I. Taylor, Vol. 3:457-464, Cambridge University Press (reprinted 1963). The spring-mass analogy TAB builds on. https://archives.trin.cam.ac.uk/index.php/the-shape-and-acceleration-of-a-drop-in-a-high-speed-air-stream
8. Pilch, M., Erdman, C.A., "Use of breakup time data and velocity history data to predict the maximum size of stable fragments for acceleration-induced breakup of a liquid drop", International Journal of Multiphase Flow 13(6):741-757 (1987). Fragment-size anchor for a future breakup gate. https://doi.org/10.1016/0301-9322(87)90063-2
