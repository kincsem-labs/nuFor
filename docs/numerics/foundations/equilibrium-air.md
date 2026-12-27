---
title: Equilibrium air
---

The equilibrium-air closure: what it models, where its numbers come
from, and how a case selects it.

## What it is

Above ~800 K air stops being calorically perfect. Energy that would raise temperature goes into breaking molecules, which changes post-shock temperature, the density jump across a strong shock, sound speed, and effective gamma.

| threshold | process |
|---|---|
| ~800 K | vibrational modes excite |
| ~2500 K | O2 dissociates |
| ~4500 K | N2 dissociates |
| higher | ionization |

Effective gamma falls from 1.4 to about 1.1 dissociated.

The `eqair` closure models this as thermodynamic equilibrium air: composition at each (density, internal energy) minimizing free energy, folded into two functions:

$$p = p(\rho, e), \qquad a = a(\rho, e)$$

Pressure and sound speed from the same conserved-variable inputs, no species, no reaction rates, no extra transport equations: composition relaxes instantly. A good model for a reentry capsule's shock layer where flow time is slow compared to chemistry.

## The curve fits

Functions from the Srinivasan-Tannehill-Weilmuenster fits of NASA RP-1181 (1987), TGAS1 form of the accompanying FORTRAN listing (NASA CR-181245): 12 piecewise polynomial blocks over

$$Y = \log_{10}(\rho / 1.292), \qquad Z = \log_{10}(e / 78408.4)$$

rho in kg/m^3, e in m^2/s^2. Three density regions (Y <= -4.5, -4.5 < Y <= -0.5, Y > -0.5), each cut in Z, with a Grabau-type sigmoid blending the high-temperature transition per block. Fits reproduce the equilibrium-air tables to a stated 7.6% worst-case in pressure over 250-15000 K. Coefficients in `nufor-core/src/eqair.rs` transcribed from the CR-181245 listing, every block audited against its derivative identities. Two acceptance gates pin the implementation:

- cold air at sea level returns p within 0.31 percent of 101325 Pa
  (the gate measures 0.3008 percent) and a ~ 340 m/s
- a Mach 22 normal shock compresses 16.3x, past the perfect-gas
  ceiling of 6x, with a subsonic post-shock state

Both are enforced in `crates/nufor-core/tests/eqair.rs`.

## The CEA grid behind the 2D march

The planar and axisymmetric 2D marches close from a tabulated grid instead of the fits: `nufor-core/data/cea_eqair_table.tsv`.

| element | value |
|---|---|
| generator | NASA CEA release 2024, Gibbs free-energy minimization over N2/O2/NO/N/O |
| grid | 101 pressures (0.01 Pa to 10.1 MPa) x 30 temperatures (200-30000 K), inverted onto a uniform 40x60 grid in (log10 rho, log10 e) |
| energy axis | sensible internal energy: CEA's `u` shifted by its 298.15 K reference (+299.6 kJ/kg), so the table reads the march's conserved variable `e = p/((gamma-1) rho)` |
| march use | bilinear interpolation (rho, e) -> (p, T) per cell and face state; sound speed from finite differences on the same grid |
| parity gates | `crates/nufor-core/tests/mpi_parity.rs`: Fortran and Rust readers identical (sod/uniform exact, capsule-body 4e-15 relative) |

## Selecting it in a case

```toml
[physics]
equations = "euler_axi"
eos = "eqair"
```

Default is `eos = "perfect"`. Under `eqair`:

- the case's initial/inflow pressures invert to internal energies through the fits
- the march closes p and a per cell (and face state) from (rho, e); HLLC wave speeds use the closure's own sound speed
- `gamma` stays as the perfect-gas fallback for degenerate cells; the fits carry the real gamma

Shipped example: `cases/capsule-reentry-eqair`, sphere-cone capsule at Mach 22 in 40 km air (rho = 0.004 kg/m^3, p = 287 Pa), axisymmetric.

| quantity | eqair | perfect gas |
|---|---|---|
| bow shock standoff | closer (colder denser layer thinner) | farther |
| shock density jump (320x160) | 10.7x | 6x cap |

Jump = ratio between the two cells straddling the shock. The local gate (`crates/nufor-cli/tests/capsule_eqair_artifact.rs`) reads the case's snapshot and holds it inside the measured band (the gate needs that snapshot on disk).

## A way to run viscous

A planar 2D case with `physics.mu > 0` runs the laminar viscous march (`advance2d_model_visc_rk2`). Per-cell viscosity from Sutherland's law against cell temperature (air: 273.15 K, S = 110.4 K); conductivity $k = \mu c_p / \mathrm{Pr}$ with $c_p = \gamma R/(\gamma-1)$; dimensional state, real units W/m/K. Under `eqair` wall, bow shock, and shear layer all heat with the real-gas pressure relation.

```toml
[physics]
equations = "euler_2d"
eos = "eqair"
mu = 1.8e-5
wall_temperature = 1200.0
```

`wall_temperature` (K): 0/absent = adiabatic, positive = isothermal wall (the cold wall Fay-Riddell correlations pose at).

## Where the perfect gas remains

1D and 3D marches still run perfect gas; planar/axisymmetric 2D (the hypersonic entry paths) are closure-aware. Built on top: two-temperature vibration ([[numerics/foundations/two-temperature|two-temperature]]) and five-species chemistry ([[numerics/foundations/five-species|five-species]]) are the next steps past equilibrium.

![March steps and wall time per trajectory station](station-sweep.png)

![Capsule reentry under the eqair closure, 640x320: density with the detached bow shock](../../img/capsule-eqair-fine-rho.png)

![Same run, temperature: the heated shock layer wrapped around the nose](../../img/capsule-eqair-fine-t.png)

![Same run, Mach number: subsonic pocket behind the bow shock, supersonic shoulders](../../img/capsule-eqair-fine-mach.png)
The same run in its other fields:

![Pressure field, same run](../../img/capsule-eqair-fine-p.png)

