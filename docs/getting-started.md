---
title: Getting started
---

Clean checkout → solved case, minutes.

## Prerequisites

- **Rust** (1.74+) and **cargo**
- **gfortran** (GCC 14) and **CMake** to build the Fortran kernels
- Optional: **HDF5** for the self-describing binary output

## Build and test

```bash
git clone https://github.com/kincsem-labs/nuFor.git
cd nuFor
cargo test --workspace
```

`cargo test` builds Fortran kernels via CMake, links, runs verification suite. Clean run = all shock tubes/wedge/channel/regression pass.

## Run a case

One `case.toml` per run:

```bash
cargo run --release --bin nufor -- init case.toml     # write a template
cargo run --release --bin nufor -- run  case.toml     # solve it
```

Template = 1D Sod. Set `equations` to `euler_2d`/`euler_3d` + mesh dims → same `run` solves higher-D. Output: CSV, VTK, PNG (2D) beside case file.

Each run also writes `run-log.txt` (human summary: grid, steps, wall clock, freestream, peak p/T) + `run-log.csv` (one row/run for diffing). Non-finite march → divergence on stderr (no panic); log skips peak rather than reporting garbage-cell values.

| What you want | Key fields to change |
|---|---|
| A 2D/3D blast | `equations = "euler_2d"` or `"euler_3d"`, add `mesh.ny`/`nz`, `initial_condition.type = "blast"` |
| A custom mesh | `mesh.source = "file"` + `mesh.path` to a mesh file |
| A wall-clustered mesh | `mesh.source = "clustered"` + `first_cell`/`growth` (`cluster = "wall"`, `"channel"`, `"midplane"`, or `"top"`) |
| A boundary-layer inflow | `profile_inflow` + `[boundaries.inflow_profile]`: built-in Blasius layer, or `y u v` table |
| A different end time | `time.final_time` |
| More resolution | `mesh.nx` (and `ny`/`nz`) |

Full schema: [[formats/case-toml]].

2D cases (eqair or perfect-gas) run multi-rank under `mpirun` (OpenMPI):

```bash
mpirun -np 4 nufor run case.toml
```

np=1 same code path → identical results. Scaling + parity: [[numerics/parallel/mpi]].

## Watch it run

Console boots every run; viewer link prints before step 1:

```bash
nufor run case.toml
# viewer: http://127.0.0.1:8062/  (live case console)
```

Link opens live console: readout (step/time/dt/residual), force coefficients converging, post-march field figures (rho/M/p/T/schlieren) + mesh. Finished-case console w/o rerun:

```bash
nufor watch case.toml 8061
```

Layout/API: [[numerics/tools/web-ui]]. Post-run: standalone HTML report (everything inlined, no server) beside case.

Console may read half-written fields during march: bad read refused, run continues (viewer glitch ≠ march failure).

## Bring your own mesh

2D/3D structured mesh: `mesh.source = "file"` + `mesh.path` → ascii VTK `RECTILINEAR_GRID`/`STRUCTURED_POINTS` or plain `coordinates` file (face coord/line; `#`/blank between groups). Non-uniform spacing OK ("stretched"); mesh overlay renders faithfully:

```
[mesh]
source = "file"
path = "grid.vtk"     # or "coords.txt"
```

Solver runs on grid; mesh tab renders non-uniform faces over field.

Inline clustered: `source = "clustered"` + `first_cell` + `growth`; optional `cluster = "wall"|"channel"|"midplane"|"top"`. Midplane: smallest cells at center face, `growth` = max ratio. Flat-plate case uses this for BL grid.

Gmsh `.msh` v2.2 ascii (tri/quad) → cell-centered unstructured grid, `advance_ugrid`. Auto-routes from `source = "file"` + `path = "mesh.msh"`.

## Next

Layers: [[architecture]]; solvers 1D→2D→3D: [[numerics/1d/euler]], [[numerics/2d/euler]], [[numerics/3d/solver]]; spec: [[formats/case-toml]].