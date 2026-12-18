---
title: Five-species finite-rate chemistry (Park)
---

The equilibrium closure relaxes composition instantly; the two-temperature model carries vibrational lag with frozen chemistry. This page adds the chemistry itself: five species, six reactions, finite rates, composition advected by the flow and rewritten by reactions.

## The model

Species mass fractions $Y_s$ (N2, O2, NO, N, O), one field per species per cell, advected with HLLC face mass fluxes:

$$\frac{\partial \rho Y_s}{\partial t} + \nabla \cdot (\rho Y_s \mathbf{u}) = \dot{\omega}_s$$

with upwind $Y_s$ at each face — contact-preserving: the mass flux knows which side of a contact the face sits on, so composition rides it exactly and a uniform field stays uniform to roundoff.

The reaction set is the Park (1990) five-reaction air model:

| reaction | forward $A$, $\eta$, $T_d$ | collider |
|---|---|---|
| N2 + M -> 2N + M | 7.0e15, -1.6, 113200 K | M = N2, O2, NO |
| N2 + M -> 2N + M | 3.0e16, -1.6, 113200 K | M = N, O |
| O2 + M -> 2O + M | 2.0e15, -1.5, 59400 K | all |
| NO + M -> N + O + M | 5.0e9, -1.0, 75500 K | all |
| N2 + O -> NO + N | 6.4e11, -1.0, 38370 K | Zeldovich |
| NO + O -> O2 + N | 8.4e6, 0, 19450 K | Zeldovich |

Rate constants are SI ($k_f$ in $m^3/mol/s$ shape); several published tables print CGS under an SI header, so values follow Park's book conventions and the equilibrium constants cross-check against dissociation energies, catching any unit slip.

Backward rates come from the equilibrium constants:

$$k_b = \frac{k_f(T)}{K_c(T)}$$

with $K_c$ from Park's 1985 five-coefficient curve fits (companions to these forward rates):

$$\ln K_c = B_1 + B_2 \ln Z + B_3 Z + B_4 Z^2 + B_5 Z^3, \qquad Z = \frac{10000}{T}$$

$K_c$ carries $mol/cm^3$ units for dissociation reactions (mole-count change +1), dimensionless for exchange reactions; fit values convert to SI once at load. The N2 dissociation reaction splits by collider, each branch carrying its own backward rate through the same $K_c$ — detailed balance stays exact per branch.

## Thermodynamics

Each species is calorically perfect on the frozen-vibration convention used throughout the solver: $c_{v,s} = 5R_s/2$ for molecules (translation + rotation), $3R_s/2$ for atoms. One formation enthalpy per species on the 0 K atom-positive convention: atoms carry the dissociation energy (N: 33.6 MJ/kg, O: 15.4), NO the Hess-cycle residual, ground-state molecules zero. Internal energy per mass:

$$e = \sum_s Y_s \left( c_{v,s} T + h^0_s \right)$$

Dissociation draws from the thermal pool (products carry more formation energy), recombination returns it. Energy conserves by construction: the conserved state never changes during the substep, only $Y$ does, and temperature re-solves from the same $e$ at the new composition.

Mixture closure: $R_{mix} = (\sum Y_s/M_s)^{-1}$, $c_{v,mix} = \sum Y_s c_{v,s}$, $p = \rho R_{mix} T$, $a = \sqrt{\gamma_{mix} p / \rho}$ with $\gamma_{mix} = 1 + R_{mix}/c_{v,mix}$. All quantities per-cell: flux functions see composition through face-pair closure states, so a composition contact bends wave speeds honestly.

## March structure

One RK2 step per flow update, then the operator-split chemistry substep: explicit local ODE per cell, sub-step set by a fifth of the fastest species' rate scale (capped at 64 sub-steps), temperature re-solving from conserved energy after each sub-step, composition renormalized to sum one. Dissociation cooling feeds the next flow step's sound speed: a hot cell that dissociates slows its own waves.

## Validation

Unit level: equilibrium constants reproduce the verified TP-2867 table values; the exchange cycle $K(N_2+O) = K(N_2)/K(NO)$ closes to 2% across 4-15 kK; closed-form equilibrium composition nulls the source term; the Hess cycle on dissociation energies pins formation enthalpies.

External gate: Casseau Mach-20 nitrogen cylinder, inviscid 400x200. Reacting run peaks 2.0 kK below the frozen ceiling (dissociation cooling); atomic fraction rises monotonically through the shock layer; stagnation-line temperature/composition land in or above published bands for the right physical reason (one-temperature rates dissociate faster than the published two-temperature runs). Numbers: [[research/results|results]].

The run flies the named state (220 K, 0.89 Pa, Mach 20); the case-directory gate holds the far field within 2% and shock-layer scalars to a few percent. Two fixes were needed: the uniform seed used the air mixture's energy inside a pure-nitrogen march, and the supersonic inflow handed boundary pressure to the internal-energy slot, pinning the far field to the 50 K floor. Shock-layer scalars survived both faults because the enthalpy did — the family agreed with references while flying a stream the case never asked for.

Three views of the run: shock-layer panels pair temperature rise with atomic nitrogen fraction; the stagnation line plots temperature and composition against wall-normal distance; the field map shows the hot region wrapping the nose:

![Shock-layer atomic nitrogen mass fraction](../../img/cyl-park5-yn.png)

![Stagnation-line temperature and composition](cyl-park5-stagline.png)

![Temperature field, Mach 20 nitrogen over the cylinder (400x200): the hot stagnation region wrapping the nose](../../img/cyl-park5-t.png)

![Same run, schlieren: the detached bow shock standing off ahead of the stagnation point](../../img/cyl-park5-schlieren.png)
The same run in its other fields:

![Mach field, same run](../../img/cyl-park5-mach.png)

![Density field, same run](../../img/cyl-park5-rho.png)

![Pressure field, same run](../../img/cyl-park5-p.png)

Standoff sits at the non-reacting value, not the published reacting one: the published reduction comes from shock-layer thinning the cool recombining wall drives, which an inviscid slip wall does not carry. Peak temperature and composition are the scalars that transfer cleanly at this resolution.

## Using it

Set `physics.eos = "park5"` on an `euler_2d` case, with `gas`
picking the freestream composition:

```toml
[physics]
equations = "euler_2d"
gamma = 1.4
gas_constant = 296.8
eos = "park5"
gas = "n2"
```

`gas = "air"` seeds standard air (0.767 N2 / 0.233 O2 by mass); `gas = "n2"` seeds pure nitrogen for dissociation gates. The snapshot writer adds the five mass-fraction fields (`y_N2`..`y_O`) and computes p, T, mach through the species closure.

A park5 case with `physics.mu > 0` leaves the inviscid lane for the species viscous march: Wilke mixture transport, effective-binary diffusion, isothermal wall with catalytic condition. That lane and its wall-heating series: [[numerics/foundations/catalytic-walls|catalytic walls]]. Curvilinear, cut-cell, and unstructured marches still reject `park5` loudly (invalid-arguments at startup) rather than silently running frozen; wiring species fields through them is future work.
