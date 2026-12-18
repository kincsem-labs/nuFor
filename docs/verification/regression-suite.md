---
title: Regression suite
---

Rule: every change must reproduce yesterday's answers. nuFor's regression check = the automated test suite itself, one gate.

## The gate

    tools/regression.sh

runs, in order:

1. `cargo fmt --check` -- formatting is part of the contract,
2. `cargo clippy --workspace --all-targets -- -D warnings` -- no warnings means
   no footguns,
3. `cargo test --workspace` -- every suite must pass,
4. the MPI parity gates, each in its own process so one gate's collective
   state cannot bleed into the next,
5. a hygiene check -- a clean tree and the path rules in
   `tools/repo_hygiene.py`.

All groups run even on earlier failure (one invocation = full report); script exits non-zero on any failure.

Same rules in CI: `.github/workflows/ci.yml` builds Linux+Windows, clippy, tests, `repo_hygiene.py`. Local script ≡ CI → agreed 'green'.

Heavy gates local only: tests marching real fields for 10k+ steps are `#[ignore]`d (never consume CI minutes); run explicitly when their physics path changes:

    cargo test --release -- --ignored

22 ignored gates / 13 source files: combustor ignition ×2, injector chamber, throat, eqair capsule artifact, GRI-Mech ignition, body-wall ×2, aeroshell peak-q ×3, SA correlation + threaded-speedup, MPI parity/restart ×9. Script runs MPI ones one-per-process (no collective-state bleed).

## Counts

Latest `cargo test --workspace` (exit 0): 78 executables (76 bin + 2 doctest), 541 pass, 22 ignored (= the heavy gates above; 563 total `#[test]`; 541+22 reconciles). Numbers read from a fresh run keep this honest as suite grows.

## What the suites anchor

Headline anchors per-case tests lock:

- the Sod tube density field against the exact Riemann solution (L1 error
  shrinking as the mesh refines),
- the Lax shock tube staying positive and converging,
- the 2D HLLC cell matching the 1D reference along a plane,
- the oblique shock holding the exact post-shock state (the wedge),
- the sphere-cone geometry reproducing the trade-study dimensions and
  the polygon body reproducing the cylinder bow shock,
- the axisymmetric sphere standoff at 1.2 percent of the
  Ambrosio-Wortman correlation, the case that proves the geometric
  source terms are present,
- the two-shock regular reflection against its analytic triple,
- Poiseuille's parabola held by the viscous channel flow,
- the 3D channel slab holding the same parabola across the span,
- the square duct holding its four-wall series solution,
- the 3D viscous operator draining a y-shear exactly like the z-shear,
- the threaded 2D step being bit-identical to the serial one,
- the HDF5 and restart writers round-tripping exactly.

Drift → gate red; renumber = signal a change moved a verified number, not license to patch around.

## Case numbers

Solver tests covered above; case campaigns have own gates regenerating published numbers. Campaign tables: [[research/results|results]]; worked config→gate→tolerance example: [[numerics/2d/nozzle-cold-flow|nozzle]].

3 campaigns ship a gate: station (`cases/aeroshell-station/gates.py`), N2 cylinder (`cases/cylinder-m20-park5/gates.py`), stagnation (`cases/cylinder-stagnation-fay/gates.py`). Each reads its run record, measures published quantities, holds written tolerance. Stagnation reads committed chunk table + series; dissociation reads `samples.csv` (from `samples.py`) → both CI-runnable (drift fails build). Station reads marched field → runs where campaign marched; script skips unmarched cases, fails marched-and-drifted ones.

## See also

- [[verification/index|Verification ladder]]
- [[numerics/2d/euler|2D Euler solver]]
- [[numerics/3d/solver|3D solver]]
