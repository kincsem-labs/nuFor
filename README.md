# nuFor

![Supersonic wake behind an aeroshell, density field from nuFor](docs/img/wake-16x9.jpg)

CPU-first CFD in Rust and Fortran: compressible Euler and Navier-Stokes on
structured grids, an axisymmetric form, equilibrium-air and multi-species
chemistry, an MPI Fortran march. Every number re-derives from a committed
receipt.

## What nuFor solves

- Compressible Euler and viscous Navier-Stokes, Spalart-Allmaras RANS
- Structured 1D/2D/3D grids, an axisymmetric annular solver, unstructured 2D
  triangles
- Equilibrium air, Park two-temperature nonequilibrium, five-species and
  GRI-Mech 3.0 combustion
- Cut cells and immersed bodies, catalytic walls with an accommodation
  coefficient
- Three-level adaptive mesh refinement
- An MPI Fortran march at bit parity with serial
- Case receipts: thrust, wall duty, settle verdicts, gates with negative
  controls

## How a run works

```mermaid
graph LR
    CASE[case.toml] --> MARCH[nufor run]
    MARCH --> EXTRACT[extract.py]
    EXTRACT --> POST[thrust.py, wall-duty.py]
    POST --> GATE[gates.py]
    GATE --> RECEIPTS[receipts + md5]
```

Each gate includes negative controls; a doctored input must fail the gate.

## Where the detail lives

Start with [getting started](docs/getting-started.md): clean checkout to
solved case, minutes.

| topic | page |
|---|---|
| solver capability and sequence | [roadmap](docs/roadmap.md) |
| quantitative claims, value + receipt | [claim register](docs/research/claim-register.md) |
| campaign narratives and figures | [research results](docs/research/results.md) |
| case.toml schema | [case format](docs/formats/case-toml.md) |
| verification suite | [verification index](docs/verification/) |

## Testing

```
cargo test --workspace
cargo fmt --check
cargo clippy --workspace --all-targets -- -D warnings
```

## License

GPL-3.0-only. See `LICENSE`.