# nuFor

![Supersonic wake behind an aeroshell, density field from nuFor](docs/img/wake-16x9.jpg)

A CPU-first computational fluid dynamics research code built in Rust and Fortran.

> **Work in progress.** Solvers, chemistry, mesh adaptivity, and the
> parallel march are gated and passing. What ships next is on the
> [roadmap](docs/roadmap.md); every quantitative claim is sourced in the
> [claim register](docs/research/claim-register.md).

## Summary

nuFor solves the compressible Euler and Navier-Stokes equations on structured
grids in one, two, and three dimensions, with an axisymmetric form, a
tabulated equilibrium-air closure for hypersonic flows, and an MPI-parallel
Fortran march. A Rust application
layer handles the CLI, the web UI, and case orchestration, while Fortran owns
the numerical kernels across a narrow C ABI. Python is used for reference
solutions and verification, never the hot path. It builds with cargo, requires
gfortran and CMake (HDF5 optional; OpenMPI for the parallel path), and runs on
Linux.

## Cut cells vs staircase walls

Same NACA 2412 at 12 deg, same first-order scheme; only the wall treatment
differs.

![Mach and temperature around the converged cut-cell run](docs/img/naca2412-cut-converged-21x9.png)

| wall | h (µm) | C_D | C_L | L/D | result |
|---|---|---|---|---|---|
| cut | 100 | 0.182 | 1.186 | 6.53 | converged |
| cut | 200 | 0.115 | 0.953 | 8.33 | converged |
| cut | 400 | 0.175 | 1.091 | 6.24 | converged |
| staircase | 200 | - | - | - | residual stuck at 118-221 |
| staircase | 400 | - | - | - | C_L goes negative |

![Cut-cell residuals fall below target; staircase residuals oscillate above it, and lift drifts negative](docs/img/cutcell-vs-staircase-convergence.png)

Cut cells settle. Staircases never do. Step-induced separation keeps
re-energizing the flow. Numbers are first-order; compare within one scheme.
No validation data attached.

## Coverage

Twelve domains, all CI-gated.

![Capability board](docs/img/capability-board.png)

## Project structure

```
nuFor/
├── crates/       Rust workspace (nufor-core, nufor-config, nufor-cli)
├── fortran/      Fortran numerical kernels, built via CMake from build.rs
├── cases/        runnable case files (case.toml + meshes)
├── docs/         this documentation site, built with Quartz
├── docs-site/    Quartz tooling and config
└── .github/      CI workflows
```

## Architecture

```mermaid
graph TD
    UI[Browser / web UI] -->|HTTP| RUST[Rust app layer]
    RUST[CLI, web API, config, case management]
    RUST -->|stable FFI boundary| FTN[Fortran numerical layer]
    FTN[EOS, fluxes, reconstruction, Riemann solvers, viscous terms]
    FTN --> CPU[CPU]
```

The Rust layer is the front door. It reads the case file, builds the mesh, and
drives the solve. The Fortran layer owns the physics. They cross a C-compatible
ABI of contiguous arrays, explicit lengths, and structured error codes.

## Testing

```
cargo test --workspace
```

This builds the Fortran kernels, links them, and runs the verification suite,
which includes shock tubes, oblique and reflected shocks, channel flow, and a
regression gate. Format and lint checks run the same way:

```
cargo fmt --check
cargo clippy --workspace --all-targets -- -D warnings
```

## Contributing

Branch off `main`, keep commits small and self-contained, and open a PR so CI
runs before merge. Code is lowercase single-sentence comments, snake_case
names, and LF line endings.

## License

GPL-3.0-only. See `LICENSE`.