---
title: H2/O2 combustion
---

The nine-species hydrogen/oxygen lane: finite-rate mechanism coupled to the Euler march through a species field, with a closure turning conserved state into face pressures and sound speeds. Numbers live in `crates/nufor-core/src/combustion.rs` and `combustion_thermo.rs`, the closure `combustion_closure.rs`, the march `combustion_march.rs`, the species transport shared with park5 in `species_transport.rs`, and the CEA gates in `combustion_cea_gates.rs`.

## What it is

`combustion` models a reacting hydrogen/oxygen mixture in nine species (H2, O2, H2O, OH, H, O, HO2, H2O2, N2), evolved by the 19-reaction mechanism of Li et al. (2004). Where park5 models air dissociation for reentry, this lane models a rocket combustor: a fuel-oxidizer mix that enters unburned, ignites on its own reaction heat, and relaxes toward equilibrium while it advects. A case selects the lane with `eos = "combustion"` under `equations = "euler_2d"`; the initial fill is stoichiometric unburned H2/O2 by mass (2.016/18.016 H2, 16.0/18.016 O2), set by the march. `chemistry = "off"` freezes the composition and turns the lane into a multispecies transport test of the same machinery.

## The mechanism

Li/Zhao/Kazakov/Dryer (2004) set: seven H2/O2 chain reactions, four dissociation-recombination, plus HO2/H2O2 peninsulas. Forward rate modified Arrhenius:

$$k_f = A\,T^n \exp(-E / R T)$$

A, n, E triplets transcribed from the mechanism table in SI units, third-body efficiencies folded in, duplicates summed. Reverse rates come over each reaction's equilibrium constant from the same NASA-7 polynomial fits that supply the thermodynamics, so forward and reverse are consistent by construction. Each species' enthalpy and specific heat are the NASA-7 polynomials: the standard 200 K to 6000 K curve fits with formation enthalpy baked into the low-temperature intercept. The fits clamp below 200 K and the closure matches that clamp exactly — an energy inversion that ignores the clamp turns non-monotone below the floor, and the bisection then walks off its bracket.

## The closure

Conserved state carries total energy; march subtracts kinetic part, hands internal energy + nine mass fractions to closure. Closure answers three quantities every face needs:

$$p = \rho R_{mix} T, \quad a = \sqrt{\gamma_s p / \rho}, \quad \gamma_s = c_p / (c_p - R_{mix})$$

with $R_{mix}$ the mass-weighted mixture gas constant and $c_p$ the mass-weighted NASA-7 specific heat, both evaluated at the temperature solved from the energy. That inversion is a Newton iteration on the energy curve with the analytic derivative (the mixture $c_v$), falling back to bisection inside the 200 K to 6000 K fit window when Newton stalls. The frozen sound speed (composition held fixed through the wave) is the honest acoustic closure for a finite-rate gas: equilibrium sound speed would need the composition derivative through the mechanism, which the frozen form deliberately avoids.

The internal energy carries the formation offset, so an unburned fill's specific internal energy at 298 K sits near minus 206 kJ/kg relative to the elements' zero. That offset is exactly the reaction heat: burning the mix at fixed energy converts the offset into temperature, and nothing else in the march needs to know a flame exists. It also sets the positivity-guard floor. The guard compares the cell's internal energy against the composition's energy at the fits' lower temperature bound, not against zero: a burned gas sits millions of joules per kilogram below zero before it does anything wrong, and a guard testing zero brakes the flow on every step. The floor moves with the composition, so a cell that dissociates as it cools keeps its own bound. Only the reacting lane has such a floor; a hypersonic flow's internal energy is negative by construction, and a floor of zero would stop it dead on the first step. The other lanes carry no guard at all.

## The march

The step mirrors the park5 lane: a Heun two-stage update of the conserved state with the species transported on the same face mass fluxes, then the reaction source as an operator-split substep at the post-step state. Species advection is the upwind-on-HLLC transport the park lane uses, generalized to any species count; the chemistry substep adapts its internal substep to the fastest reaction timescale and caps the substep count per step, which keeps the stiff ignition transient inside the step budget. One limitation is honest: the near-face cell feeds itself back through an inflow unless the case says otherwise. The `[physics.injection]` block names the species mass fractions the case injects, and an inflow face carries those fractions instead of the near-face cell. The block also sets the initial state, so a chamber running on burned gas starts at that composition's own energy rather than the premix's. A case with no injection block runs the stoichiometric unburned fill.

## Verification

Three gates run in the library against NASA CEA 2024 reference points, banked from real CEA runs of the same reactant basis (1 mol H2 + 0.5 mol O2 at 70 bar):

1. The flame point. Seeded with CEA's equilibrium composition at its adiabatic flame temperature (3676.53 K at 70 bar), a short reaction burst barely moves the composition and the closure round-trips the flame energy to the anchor temperature within 15 K. A cold start from a chamber-temperature premix is a separate question, answered by the induction measurement below.
2. The equilibrium composition at fixed (T, p). From the unburned fill at 70 bar the mechanism relaxes to its fixed point and the mass fractions compare against CEA's at 3000 K and 3400 K. The water branch carries the known mechanism-versus-CEA gap (the formation-data vintage of the OH fit dominates), so its tolerance is 0.10 in mass fraction and the radical branches get a looser band.
3. The chamber contract. At CEA's chamber state (70 bar, 3676.53 K, 3.612 kg/m3) the closure reproduces the banked chamber pressure within 2 percent and the sound speed within 5 percent of CEA's 1480.49 m/s, which is what a throat expansion consumes downstream.

The case-level gate is the combustor duct: a planar constant-area channel with the unburned mix entering at chamber pressure (70 bar) and a stated inlet temperature, reacting through its own heat release, steady exit compared against the CEA equilibrium at the same station:

| exit state | measured | CEA at 70 bar | difference |
| --- | --- | --- | --- |
| temperature | 3803 K | 3676.53 K | +3.4% |
| water fraction | 0.719 | 0.7086 | +1.5% |
| hydrogen fraction | 0.024 | 0.1149 | -79% |

Hydrogen reads low because the mix has nearly finished burning by the exit while CEA's throat composition still holds hydrogen at the burned state; oxygen reads high for the same reason. Temperature and water fraction are the two that matter, and both sit inside the mechanism's tolerance.

## The induction limit

A premix's chain reaction has a sharp temperature floor. Measured on the mechanism in this repo, integrating the composition alone at 70 bar:

| inlet temperature | induction | state after 20 ms |
| --- | --- | --- |
| 800 K | no ignition in 20 s | frozen, 0% burned |
| 1000 K | no ignition in 0.2 s | frozen, 0.001% burned |
| 1200 K | 10.0 ms | 99.9% burned |
| 1600 K | 272 us | 99.9% burned |
| 2000 K | 7.6 us | 99.9% burned |

The hydrogen consumption rate climbs five orders of magnitude between 800 K and 1200 K, so the premix's own gas constant puts an unburned fill at 70 bar right on the wrong side of the floor. A case that wants the mix to burn therefore states the temperature it starts at, on both the fill and the inflow:

```toml
[initial_condition]
type = "uniform"
rho = 12.64
u = 100.0
p = 7.0e6
t = 1600.0

[boundaries.inflow_state]
rho = 12.64
u = 100.0
v = 0.0
p = 7.0e6
t = 1600.0
```

A real chamber carries a pilot or a spark for the same reason. This solver has neither, so the stated temperature stands in for the ignition source. Leave it out and the mix sits frozen at its own temperature however long the march runs, which looks like a working case and measures nothing.

## Walls and transport

With `physics.mu` set, the lane carries molecular transport: momentum shear, heat conduction, and species diffusion. Per-species data is the GRI-Mech 3.0 transport database (Lennard-Jones pairs), viscosity by the Chapman-Enskog form with the Neufeld collision integrals, conductivity by the Eucken correlation, and mixtures by the Wilke rules — the same mixture-averaged fidelity class as the air lane's RP-1232 fits. Binary diffusivities use the classic Bird-Stewart-Lightfoot form; the H2 pair's known 35-50 percent overprediction of light-gas diffusivities is a documented property of the database pair, carried rather than patched.

A no-slip isothermal wall (`wall_temperature` set) carries one-sided quadratic shear, Fourier conduction at the wall temperature, and zero-gradient species (a non-catalytic wall). Two limits are honest here: the wall flux sits at the resolution of the first cell, so a thermal boundary layer much thinner than the near-wall cell barely moves the mean field (the cooled-wall bracket at 70 bar with 1.5 mm by 2.5 mm cells cools the first cell by degrees per flow-through, not hundreds of kelvin); and the film-cooling enthalpy-injection wall rides the same species-plus-enthalpy flux machinery the transport already carries, with no separate model.