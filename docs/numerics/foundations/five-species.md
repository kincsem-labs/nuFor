---
title: Five-species finite-rate chemistry (Park)
---

Eqair = instant composition; 2T = vibrational lag + frozen chem. Here: 5 species, 6 rxns, finite rates; composition advected + rewritten.

## The model

Species mass fractions $Y_s$ (N2, O2, NO, N, O), one field per species per cell, advected with HLLC face mass fluxes:

$$\frac{\partial \rho Y_s}{\partial t} + \nabla \cdot (\rho Y_s \mathbf{u}) = \dot{\omega}_s$$

Upwind $Y_s$ at faces → contact-preserving (mass flux knows contact side; composition rides exactly; uniform stays uniform to roundoff).

The reaction set is the Park (1990) five-reaction air model:

| reaction | forward $A$, $\eta$, $T_d$ | collider |
|---|---|---|
| N2 + M -> 2N + M | 7.0e15, -1.6, 113200 K | M = N2, O2, NO |
| N2 + M -> 2N + M | 3.0e16, -1.6, 113200 K | M = N, O |
| O2 + M -> 2O + M | 2.0e15, -1.5, 59400 K | all |
| NO + M -> N + O + M | 5.0e9, -1.0, 75500 K | all |
| N2 + O -> NO + N | 6.4e11, -1.0, 38370 K | Zeldovich |
| NO + O -> O2 + N | 8.4e6, 0, 19450 K | Zeldovich |

SI units ($k_f$ m³/mol/s); some published tables mix CGS under SI header → values follow Park's book; K_c cross-checked vs dissociation energies (catches unit slips).

Backward rates come from the equilibrium constants:

$$k_b = \frac{k_f(T)}{K_c(T)}$$

$K_c$ from Park 1985 5-coeff curves:

$$\ln K_c = B_1 + B_2 \ln Z + B_3 Z + B_4 Z^2 + B_5 Z^3, \qquad Z = \frac{10000}{T}$$

$K_c$: mol/cm³ for dissociation (Δn=+1), dimensionless for exchange; converts to SI at load. N2 dissoc splits by collider; each branch → own backward rate via same K_c (detailed balance exact per branch).

## Thermodynamics

Calorically perfect, frozen-vib: $c_v = 5R_s/2$ molecules, $3R_s/2$ atoms. Formation enthalpy (0 K atom-positive): atoms = dissociation energy (N 33.6, O 15.4 MJ/kg), NO = Hess residual, diatomics = 0. Per-mass e:

$$e = \sum_s Y_s \left( c_{v,s} T + h^0_s \right)$$

Dissoc draws thermal pool (products carry more formation E); recomb returns it. Energy conserves by construction: conserved state unchanged during substep (only Y changes); T re-solves from same e at new composition.

Closure: $R_{mix}=(\sum Y_s/M_s)^{-1}$, $c_{v,mix}=\sum Y_s c_{v,s}$, $p=\rho R_{mix}T$, $a=\sqrt{\gamma_{mix}p/\rho}$, $\gamma_{mix}=1+R_{mix}/c_{v,mix}$. Per-cell; flux sees composition via face-pair closure → composition contact bends wave speeds honestly.

## March structure

Per flow update: RK2 → operator-split chem substep (explicit local ODE/cell; Δt = ⅕ fastest rate scale, cap 64; T re-solves from conserved e after each; Y renormalized to 1). Dissoc cooling feeds next step's sound speed (hot dissociating cell slows own waves).

## Validation

Unit: K_c reproduces TP-2867; exchange cycle K(N₂+O)=K(N₂)/K(NO) closes 2% (4-15 kK); eqilium comp nulls source; Hess cycle pins h⁰.

Gate: Casseau M20 N2 cyl, inviscid 400×200. Reacting peak −2.0 kK vs frozen (dissoc cooling); atomic frac ↑ monotonic through layer; stagnation T/comp in-or-above published bands (1T rates dissociate faster than 2T refs). Numbers: [[research/results]].

Run flies named state (220 K, 0.89 Pa, M20); gate holds far field <2%, shock scalars few %. Two former faults: seed used air energy in N2 march; inflow put boundary p in e-slot (far field pinned 50 K floor). Shock scalars survived (enthalpy always right).

Shock-layer panels (T + Y_N), stagnation-line (T/comp vs wall-normal dist), field maps:

![Shock-layer atomic nitrogen mass fraction](../../img/cyl-park5-yn.png)

![Stagnation-line temperature and composition](cyl-park5-stagline.png)

![Temperature field, Mach 20 nitrogen over the cylinder (400x200): the hot stagnation region wrapping the nose](../../img/cyl-park5-t.png)

![Same run, schlieren: the detached bow shock standing off ahead of the stagnation point](../../img/cyl-park5-schlieren.png)
The same run in its other fields:

![Mach field, same run](../../img/cyl-park5-mach.png)

![Density field, same run](../../img/cyl-park5-rho.png)

![Pressure field, same run](../../img/cyl-park5-p.png)

Standoff = non-reacting value (published reduction needs cool recombining wall → inviscid slip can't carry). Peak T + composition transfer cleanly at this resolution.

## Using it

Set `eos = "park5"` on `euler_2d`; `gas` picks freestream:

```toml
[physics]
equations = "euler_2d"
gamma = 1.4
gas_constant = 296.8
eos = "park5"
gas = "n2"
```

`gas = "air"` (0.767/0.233 N2/O2) or `"n2"` (pure, for dissociation gates). Snapshot writer adds y_N2..y_O + computes p/T/mach via closure.

`mu > 0` → species viscous march (Wilke transport, eff-binary diffusion, isothermal catalytic wall): [[numerics/foundations/catalytic-walls|catalytic walls]]. Curvilinear/cut-cell/unstructured still reject park5 loudly (future work).
