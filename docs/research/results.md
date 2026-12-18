---
title: Research results
---

Quantitative claims live in [[research/claim-register|the register]] (value + artifact + state). This page narrates what each campaign established and links receipts; restates no numbers.

## Aeroshell station sweep

4 stations, 22.5° AoA, eqair, viscous, 300 K wall, t=15 ms — the sweep anchoring the hypersonic 2D path. Steps/wall time: [[numerics/foundations/equilibrium-air|eqair page]]; scalars: [[research/claim-register|register]]. Rebuilt grid carries all without clamping.

Heat flux from march's own one-sided quadratic evaluator; run log + heartbeat share it (nothing disagrees). Fields:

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

`cases/cylinder-stagnation-fay`: Casseau M20 N2, cylinder nose, 1000 K wall. Coarse grid aliased ~11 mm Hiemenz layer → conductor band unsettled; refined wall-clustered grid fixes it. Residual vs closed form = that form's transport prop, not solver. Bands: [[numerics/foundations/fay-riddell|Fay-Riddell]], [[research/claim-register|register]].

## Cut-cell throat refinement

Throat case: cut-cell lane vs staircase ref at fixed grid. Cut wall removes refinement penalty; center mask drives error; cut rule reads area near-exact vs mask's multi-% low. Numbers: [[numerics/2d/chamber-throat|chamber-throat]].

## Dissociating nitrogen cylinder

`cases/cylinder-m20-park5`: M20 pure-N2, 5-species finite-rate, slip walls. Two former faults (air energy seeded into N2; inflow boundary p in e-slot) both fixed; shock scalars moved <1 kK — enthalpy always right. Reacting peak below frozen ceiling; atomic fraction rises monotonically through layer; 1-T lane dissociates faster than 2-T published runs. Standoff unchanged (slip wall can't reproduce published thickening reduction). Drag measurement-limited, not citable. Values: [[research/claim-register|register]]; fields: [[numerics/foundations/five-species|five-species]].

## Nozzle cold flow

Liou CDV nozzle, axisym Euler, 3 exit pressure ratios, deep-converged. Supersonic leg cleanest (small centerline L2, negligible mass-flux spread; exit M slightly <1D from staircase pinch). Subsonic leg trails 1D M w/ transients. Shock leg captures early (captured ≠ resolved). Numbers: [[research/claim-register|register]]; figures: [[numerics/2d/nozzle-cold-flow|nozzle]].

## The trim anchor

Trimmed capsule (`cases/aeroshell-capsule-trim`), rad-equiv wall: peak p inside retired table ceiling → never needed rebuilt grid. Source of wake visualizations incl. front-page render. Numbers: [[research/claim-register|register]].

## MPI scaling

Station-sweep, 30 steps, 8-core desktop (plot: [[numerics/parallel/mpi|MPI]]). 4 ranks don't beat 2 on this grid: slabs too narrow before halo+gather stop dominating. Scales to 2 ranks on entry-capsule; needs wider slabs for more. Parity: exact zero body-free, bounded rel-diff capsule ([[numerics/parallel/mpi|gates]]).

## Shared-memory threading (prior result)

Thread-sharded 2D step: speedup plateaus at physical cores, backslides under HT oversubscription — memory-bound, plateau tracks bandwidth not core count. Table: [[numerics/parallel/threading|threading]].

## Catalytic wall accommodation

Accommodation ladder (`cases/cylinder-m20-park5-visc`), η=0..1, all legs clean at t=3 ms. Peaks WITHHELD (wall flow outside continuum). Response flat until ~η¼ then steepens; endpoints reproduce committed pair. Two prior peak explanations withdrawn in register.

The real mechanism shows in the composition fields: atomic nitrogen collapses toward the wall in the fully catalytic run while the shock-layer core is unchanged, and

$$q_{cat} = \sum_s h^0_s\, J_{s,wall}$$

carries recombination formation enthalpy into the wall. Series table and figure set: [[numerics/foundations/catalytic-walls|the catalytic walls page]]; claim states: [[research/claim-register|the register]].
