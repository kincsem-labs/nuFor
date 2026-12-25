# nuFor

![Supersonic wake behind an aeroshell, density field from nuFor](docs/img/wake-16x9.jpg)

CPU-first CFD in Rust and Fortran: compressible Euler and Navier-Stokes on
structured grids (1D/2D/3D), an axisymmetric form, an equilibrium-air closure,
an MPI Fortran march.

> Roadmap: [docs/roadmap.md](docs/roadmap.md). Every number re-derives from a
> committed receipt.

## How a run works

```mermaid
graph LR
    CASE[case.toml] --> MARCH[nufor run]
    MARCH --> EXTRACT[extract.py]
    EXTRACT --> POST[thrust.py, wall-duty.py]
    POST --> GATE[gates.py]
    GATE --> RECEIPTS[receipts + md5]
```

Every gate carries negative controls that bite.

## The engine end-state

One integrated march: injector, chamber, converging, throat and a Rao bell on a
clustered cut-cell grid, stopped by a settle detector at step 53. Nine-species
H2/O2, 400 K radiating wall.

![Sonic mass flow against step, qualified window shaded](docs/img/readme-engine-settle.png)

$$F = \dot m\, v_e + (p_e - p_a)\, A_e$$

| quantity | value |
|---|---|
| thrust | 11788 N |
| thrust coefficient | 1.2419 |
| specific impulse | 278.3 s |
| wall duty | 1.008 MW |

`cases/engine-integrated-legs/receipts/`

![Temperature against axial station, sonic station marked](docs/img/readme-engine-profile.png)

## The four lanes

```mermaid
graph TD
    ENGINE[engine end-state] --> STAB[combustion stability]
    ENGINE --> RAMJET[ramjet duct]
    ENGINE --> INJECT[liquid injection]
    ENGINE --> SWEEP[design-loop sweep]
```

### Combustion stability

The settled chamber is driven at its ring frequency; the throat response stays
at the chamber's own broadband level, so the resonant gain and n-tau pair stay
withheld.

| check | value |
|---|---|
| settle, unforced leg | step 52 |
| driven response band | 0.944..1.003 of baseline |
| growth-rate sign | decay, 1.05 sigma |
| sweep verdict | unresolved, best SNR 0.56 vs 2.0 |

`cases/combustion-stability/`

![Throat mass flow against time, drive window shaded](docs/img/readme-stability-driven.png)

### Ramjet duct

A supersonic reacting duct, marched hot. It settles at 2166 K and the energy
ledger closes. A bare constant-area duct carries net drag, because heating
decelerates a supersonic flow toward Mach 1.

| quantity | value |
|---|---|
| settled temperature | 2166 K |
| energy ledger closure | 2.8e-5 |
| net thrust | -1894 N |
| wall heat flux | 0 W/m2 |

`cases/ramjet-duct/receipts/`

![Temperature against axial station, the heated duct](docs/img/readme-ramjet-profile.png)

### Liquid injection

A Lagrangian droplet lane. The d^2-law gate checks evaporation against an
independent transcription; the composed case re-derives the burn-out and
deposit identities.

$$d^2(t) = d_0^2 - K\,t$$

| identity | re-derivation |
|---|---|
| d^2 linearity | slope -K, residual 6.5e-22 m^2 |
| burn-out | vapor = injected, remaining 0 |
| mass + energy deposit | closes to march round-off |
| inert leg | bitwise equal to no-injection |

`cases/liquid-injection/`

![Diameter squared against time, linear](docs/img/readme-d2-law.png)

### Design-loop sweep

The first gated geometry sweep: the Rao bell expansion ratio against marched
thrust and wall duty. The design expected Cf to rise with eps; the measurement
falsifies that at this ambient, because over-expansion dominates. Two points
carry an honest settle FAIL.

![Cf and wall duty against expansion ratio](docs/img/readme-eps-trade.png)

| eps | status | thrust N | Cf | wall duty MW |
|---|---|---|---|---|
| 3.5 | PASS | 12598.8 | 1.3269 | 0.969 |
| 4.0 | PASS | 11788.0 | 1.2419 | 1.008 |
| 6.0 | FAIL | 11251.3 | 1.1861 | 0.986 |
| 8.0 | PASS | 10197.4 | 1.0758 | 1.099 |
| 10.0 | FAIL | 9481.7 | 0.9936 | 1.212 |

`cases/design-loop-seed/sweep/legs-eps/`. The eps=4.0 row re-derives the
committed case byte-for-byte.

## Testing

```
cargo test --workspace
cargo fmt --check
cargo clippy --workspace --all-targets -- -D warnings
```

## License

GPL-3.0-only. See `LICENSE`.