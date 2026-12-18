---
title: Research results
---

Every quantitative claim below lives in ONE place: [[research/claim-register|the claim register]], which carries the value, its source artifact, and whether it is measured, gated, or withheld. This page narrates what each campaign established and links the receipts; it deliberately restates no numbers.

## Aeroshell station sweep

Four trajectory stations at 22.5 degrees angle of attack, equilibrium air, viscous with a 300 K wall, marched to t = 15 ms: the sweep anchoring the hypersonic 2D path. Steps and wall time per station plot on [[numerics/foundations/equilibrium-air|the equilibrium-air page]]; per-station scalars live in [[research/claim-register#Aeroshell station sweep|the register]]. The rebuilt grid carries every station without clamping.

Wall heat flux comes from the march's own one-sided quadratic evaluator; run log and heartbeat read the same implementation, so nothing disagrees. Fields for all four shipped stations:

**Station 30.0 km**

![Station 30.0 km, schlieren: bow shock and wake](../img/aeroshell-h30-schlieren.png)

![Station 30.0 km, Mach field](../img/aeroshell-h30-mach.png)

![Station 30.0 km, density field](../img/aeroshell-h30-rho.png)

![Station 30.0 km, pressure field](../img/aeroshell-h30-p.png)

![Station 30.0 km, temperature field](../img/aeroshell-h30-t.png)

**Station 34.6 km**

![Station 34.6 km, schlieren view](../img/aeroshell-h34.6-schlieren.png)

![Station 34.6 km, Mach field: post-shock pocket and shoulder acceleration](../img/aeroshell-h34.6-mach.png)

![Station 34.6 km, density field](../img/aeroshell-h34.6-rho.png)

![Station 34.6 km, pressure field](../img/aeroshell-h34.6-p.png)

![Station 34.6 km, temperature field](../img/aeroshell-h34.6-t.png)

**Station 40.0 km**

![Station 40.0 km, schlieren view](../img/aeroshell-h40-schlieren.png)

![Station 40.0 km, Mach field](../img/aeroshell-h40-mach.png)

![Station 40.0 km, density field: thinner, closer shock layer at altitude](../img/aeroshell-h40-rho.png)

![Station 40.0 km, pressure field](../img/aeroshell-h40-p.png)

![Station 40.0 km, temperature field](../img/aeroshell-h40-t.png)

**Station 42.5 km**

![Station 42.5 km, schlieren view](../img/aeroshell-h42.5-schlieren.png)

![Station 42.5 km, Mach field](../img/aeroshell-h42.5-mach.png)

![Station 42.5 km, density field](../img/aeroshell-h42.5-rho.png)

![Station 42.5 km, pressure field](../img/aeroshell-h42.5-p.png)

![Station 42.5 km, temperature field](../img/aeroshell-h42.5-t.png)

## Stagnation heating gate

The Fay-Riddell case (`cases/cylinder-stagnation-fay`): Casseau Mach-20 nitrogen on a cylinder nose, 1000 K wall. The coarse grid never settled its conductor band: tangential spacing aliased the ~11 mm Hiemenz layer. A refined wall-clustered grid fixes it; the residual offset against the closed form was that form's transport property, not the solver. Bands: [[numerics/foundations/fay-riddell|Fay-Riddell]] and [[research/claim-register#Stagnation heating gate|the register]].

## Cut-cell throat refinement

The chamber throat case walked the cut-cell lane against its own staircase reference at fixed grid: the cut wall removes most of the refinement penalty, the center mask drives the error, and the solver's cut rule reads throat area near-exactly while the mask pins it low by several percent. Full numbers: [[numerics/2d/chamber-throat|the chamber-throat page]].

## Dissociating nitrogen cylinder

The park5 chemistry gate (`cases/cylinder-m20-park5`): Mach 20 pure-nitrogen cylinder, five-species finite-rate chemistry, slip walls. Two faults used to bury the declared freestream (air energy seeded into a pure-N2 march; inflow putting boundary pressure in the internal-energy slot). Both fixed, and shock-layer scalars moved less than a kilokelvin: the enthalpy was always right.

The reacting peak sits below the frozen ceiling, atomic fraction rising monotonically through the layer; the one-temperature lane dissociates faster than the two-temperature published runs. Standoff stays at the non-reacting value: a slip wall cannot reproduce the published reduction, which is a shock-layer thickening effect. Surface-integrated drag is measurement-limited here, not citable. Values: [[research/claim-register#Dissociating nitrogen cylinder|the register]]; fields: [[numerics/foundations/five-species|five-species]].

## Nozzle cold flow

Liou's CDV nozzle, axisymmetric Euler at three exit pressure ratios, deep-converged. The supersonic leg is the cleanest gate: small centerline L2, negligible mass-flux spread, exit Mach slightly under 1D because the staircase wall pinches the throat. The subsonic leg trails 1D exit Mach with transients in its window. The shock leg captures the shock early: captured, not resolved. Numbers: [[research/claim-register#Nozzle cold flow|register]]; figures: [[numerics/2d/nozzle-cold-flow|nozzle cold flow]].

## The trim anchor

The trimmed capsule (`cases/aeroshell-capsule-trim`), radiation-equilibrium wall: peak surface pressure stays inside the retired table's ceiling, so the march never needed the rebuilt grid to finish. This is the case the wake visualizations come from, including the repository front-page header render. Numbers: [[research/claim-register#Trim anchor|the register]].

## MPI scaling

Measured on the station-sweep case, 30 steps, 8-core desktop (scaling plot on [[numerics/parallel/mpi|the MPI page]]). Four ranks do not beat two on this grid: per-rank slabs get too narrow before halo and body-gather costs stop dominating. The march scales to two ranks on entry-capsule grids and needs wider slabs before more ranks pay. Parity discipline behind every rank count: exact zero for body-free cases, worst relative difference bounded for the capsule body case ([[numerics/parallel/mpi|parity gates]]).

## Shared-memory threading (prior result)

Thread-sharded 2D step measured pre-scaling: speedup plateaus with physical cores and backslides under hyperthread oversubscription; the step is memory-bound, so the plateau tracks bandwidth rather than core count. Full table: [[numerics/parallel/threading|the threading page]].

## Catalytic wall accommodation

The park5 accommodation ladder (`cases/cylinder-m20-park5-visc`), non-catalytic to fully catalytic, all legs clean at t = 3 ms. Peak fluxes are withheld: the wall flow is out of the continuum range there. Response is flat until a quarter accommodation, then steepens; endpoints reproduce the committed pair exactly. Two earlier explanations of the peak are withdrawn in the register.

The real mechanism shows in the composition fields: atomic nitrogen collapses toward the wall in the fully catalytic run while the shock-layer core is unchanged, and

$$q_{cat} = \sum_s h^0_s\, J_{s,wall}$$

carries recombination formation enthalpy into the wall. Series table and figure set: [[numerics/foundations/catalytic-walls|the catalytic walls page]]; claim states: [[research/claim-register#Catalytic wall accommodation|the register]].
