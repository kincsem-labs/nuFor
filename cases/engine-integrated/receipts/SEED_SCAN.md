# Seed scan — P4 open item 1, resolved by measurement

P4 (cases/engine-clustered-pilot) left the injector seed contradictory.
The precedent-ratio seed, the committed chamber-throat pair scaled by this
grid's throat ratio, is 6.982337e-4 m^2. A first-principles flux match
wants ~1.331e-3 m^2. The two differ ~1.9x. This receipt marches both and
reports what the choice moves.

## The two readings

Precedent-ratio. 7.0146e-4 * (1.330257 / 1.336404) = 6.982337e-4 m^2.
Keeps the committed chamber-throat injector/throat pair on this grid's
measured throat.

Flux-match. The reservoir BC passes G(p_chamber) * A (axi.rs
injector_mass_flow). At the 7 MPa chamber state the tank ratio is 0.583,
the injector exit runs mach 0.969 subsonic, G ~ 5585 kg/(s m^2). Matching
the choked-throat capacity G_choked * At = 7.436 kg/s needs
A = 1.331e-3 m^2.

## Measured, 400 steps, this exact grid

| seed | state | steps | rho_max | p_max [Pa] |
|---|---|---|---|---|
| precedent 6.98e-4 | finished | 400 | 3.61147 | 7147106.6 |
| flux-match 1.331e-3 | finished | 400 | 3.61147 | 7147106.6 |

Domain peaks identical to print precision. Settle detector qualified at
step 52 under both (report-only runs).

## Measured, settled field at step 52

| quantity | precedent | flux-match | delta |
|---|---|---|---|
| sonic mass flow [kg/s] | 4.375984 | 4.375984 | 0.000000 |
| domain peak p [Pa] | 7032506.0 | 7032506.0 | 0.000000 |
| domain peak rho [kg/m^3] | 3.61147 | 3.61147 | 0.000000 |

The primary fields agree to the last printed digit. Only trace radical
mass fractions move, largest absolute 0.0067 (y_OH), 0.0049 (y_H2O). No
gated quantity reads a radical fraction.

## Why the precedent ships anyway

The march's own settled flow is 4.376 kg/s. The precedent seed's analytic
reservoir feed (G * A at the chamber state) is 3.90 kg/s, 11% below the
measured flow. The flux-match feed is 7.43 kg/s, 70% above it. The march
never reaches the ideal choked number the flux-match seed targets, because
the subsonic-outflow domain sets its own balance rather than the injector
choking at the throat. The measurement-supported choice is the precedent
seed, so that is what case.toml carries.

## Residual, logged not hidden

The flux-match reading is not wrong arithmetic. It answers a different
question (what area would choke an ideal throat at the tank's capacity).
The march answers another (what flow the domain actually passes once the
outflow sets the balance). Both readings stay on record. The contradiction
is honest residue between two flux models, and it moves no gated
conclusion: every contract in gates.py holds identically under either
seed.