---
title: Gate A - 1D Euler milestone closed
---

The one-dimensional Euler milestone is declared closed on evidence, not
claims: every line below is either a checked-in regression test or a recorded
measurement with its receipt path. This page is the sign-off record; the
evidence lives on the cited pages and tests.

## What shipped

- Finite-volume solver: HLL flux with Davis wave speeds, CFL step control,
  reflective and transmissive ghost boundaries, residual and per-step log
  ([[numerics/1d/euler|1D Euler]], [[numerics/fluxes/hll|HLL]]).
- Ideal-gas closure with physical-validity rejection
  ([[numerics/foundations/eos|EOS]]).
- Structured output: CSV history, VTK, HDF5, bit-exact binary restart
  ([[numerics/foundations/output|output]], [[numerics/foundations/hdf5|hdf5]],
  [[numerics/foundations/restart|restart]]).
- CLI driver (`nufor run | mesh | inspect | export | history | benchmark |
  watch`) and the live case console ([[numerics/tools/web-ui|case console]]).
- Diagnostics: explicit termination reasons, physical-validity scan catching
  NaN and negative pressure mid-run
  ([[numerics/foundations/diagnostics|diagnostics]]).

## Verification evidence

| claim | receipt | state |
|---|---|---|
| exact Riemann solver matches the published Sod star state | `crates/nufor-core/src/exact.rs riemann`, exercised by `tests/sod.rs` | gated |
| Sod density L1 error shrinks under refinement (first order), positivity holds | `tests/sod.rs`: L1 < 0.03 at the shipped mesh, coarse > fine asserted | gated |
| Lax strong tube stays positive and converges | `tests/lax.rs`: density positive, L1 < 0.06, coarse > fine | gated |
| ladder: constant state, uniform advection, stationary shock, isentropic expansion | `tests/ladder.rs` | gated |
| conservation to machine precision on a closed/reflective run | `tests/euler.rs`: relative mass and energy drift < 1e-10 | gated |

Numbers above are the tests' own assertion bands; the gates re-measure them
on every run, so the table cannot drift from the code silently.

## Performance evidence

Single-core baseline and its working-set characterization live in the
[[performance/optimization-ledger|optimization ledger]]; this page carries no
perf numbers of its own (the roadmap makes the same vow).

## Sign-off

All regression suites pass; `cargo clippy -D warnings` and
`cargo fmt --check` clean; every change shipped with its docs in the same
commit. The next milestone extends this state, grid, and solver into two
dimensions ([[numerics/2d/euler|2D Euler]]).

## See also

- [[verification/index|Verification ladder]]
- [[numerics/1d/sod|Sod verification]]
