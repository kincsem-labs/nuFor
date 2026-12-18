---
title: Gate A - 1D Euler milestone closed
---

The one-dimensional Euler milestone is closed on evidence: every line below
is a checked-in regression test or a recorded measurement with its receipt
path.

## What shipped

- FV solver: HLL flux, Davis speeds, CFL control, ghost boundaries, residual
  log ([[numerics/1d/euler|1D Euler]], [[numerics/fluxes/hll|HLL]]).
- Ideal-gas closure with validity rejection
  ([[numerics/foundations/eos|EOS]]).
- CSV / VTK / HDF5 output, bit-exact restart
  ([[numerics/foundations/output|output]], [[numerics/foundations/restart|restart]]).
- CLI driver and live case console ([[numerics/tools/web-ui|console]]).
- Diagnostics: termination reasons, mid-run NaN / negative-pressure scan
  ([[numerics/foundations/diagnostics|diagnostics]]).

## Verification evidence

| claim | receipt | state |
|---|---|---|
| exact Riemann solver matches published Sod star state | `src/exact.rs`, exercised by `tests/sod.rs` | gated |
| Sod L1 shrinks under refinement, positive | `tests/sod.rs`: L1 < 0.03, coarse > fine | gated |
| Lax tube positive, converging | `tests/lax.rs`: L1 < 0.06 | gated |
| ladder: constant / advection / stationary shock / expansion | `tests/ladder.rs` | gated |
| conservation, reflective run | `tests/euler.rs`: drift < 1e-10 | gated |

Bands are the tests' own assertions; gates re-measure them every run.

## Performance

Baseline and characterization live in the
[[performance/optimization-ledger|optimization ledger]]; this page carries no
perf numbers.

## Sign-off

Suites pass, clippy and fmt clean, docs shipped with every change. Next:
[[numerics/2d/euler|2D Euler]].

## See also

- [[verification/index|Verification ladder]]
- [[numerics/1d/sod|Sod verification]]
