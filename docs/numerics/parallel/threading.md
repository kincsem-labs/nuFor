---
title: Shared-memory threading
---

2D FV step = embarrassingly parallel (row/column strips depend only on own cells + BC). `std::thread::scope` gives shared-memory parallelism w/ compile-time race safety. Every shipped planar lane sharded this way; all reproduce serial bit-for-bit at any thread count — schedule changes, arithmetic doesn't.

## The lanes that shard

Four production planar marches (`numerics.threads`):

- **Euler**: x-face rows + y-face cols in separate thread groups → per-cell divergence in cell order.
- **Viscous**: x/y-face viscous fluxes over disjoint face sets; y-face loop shards contiguous col blocks (keeps slices contiguous); viscosity+conduction applied in canonical order.
- **SA**: transport RHS = single closure over disjoint cell slabs; `nu_tilde` update + positivity clamp after, in cell order.
- **Body-masked**: wall-flux pass shards x-rows / y-cols; each worker owns disjoint faces; mirror reads step-entry state only.

Pattern (all four): read-only stencil in parallel → scratch; fixed-order second pass applies results. Second pass = bit identity. Parallel reduction / in-place update would change summation order + answer.

## Measured scaling

Release, 384², 40 steps, EqAir, best-of-3, 8 logical CPUs.

Euler:

| threads | time | speedup |
|--------:|------|--------:|
| 1 | 7.92 s | 1.00 |
| 2 | 5.95 s | 1.33 |
| 3 | 5.85 s | 1.35 |
| 4 | 5.57 s | 1.42 |
| 5 | 5.10 s | 1.55 |
| 6 | 4.95 s | 1.60 |
| 7 | 4.77 s | 1.66 |
| 8 | 5.20 s | 1.52 |

Laminar viscous:

| threads | time | speedup |
|--------:|------|--------:|
| 1 | 10.75 s | 1.00 |
| 2 | 8.41 s | 1.28 |
| 3 | 7.54 s | 1.43 |
| 4 | 7.49 s | 1.44 |
| 5 | 7.01 s | 1.53 |
| 6 | 6.69 s | 1.61 |
| 7 | 6.74 s | 1.60 |
| 8 | 7.27 s | 1.48 |

SA coupled:

| threads | time | speedup |
|--------:|------|--------:|
| 1 | 32.24 s | 1.00 |
| 2 | 29.15 s | 1.11 |
| 3 | 27.74 s | 1.16 |
| 4 | 27.17 s | 1.19 |
| 5 | 28.97 s | 1.11 |
| 6 | 28.70 s | 1.12 |
| 7 | 28.82 s | 1.12 |
| 8 | 29.24 s | 1.10 |

Body-masked Euler:

| threads | time | speedup |
|--------:|------|--------:|
| 1 | 9.63 s | 1.00 |
| 2 | 6.73 s | 1.43 |
| 3 | 6.49 s | 1.49 |
| 4 | 6.10 s | 1.58 |
| 5 | 5.80 s | 1.66 |
| 6 | 5.69 s | 1.69 |
| 7 | 5.45 s | 1.77 |
| 8 | 5.32 s | 1.81 |

Gains flatten ~4-6 threads (physical cores). Body-masked climbs to 8 (wall-flux = most distributable work). SA gains least (closure between transport steps unsharded). Timings noisy near saturation: idle box, best-of-3; table measured 2026-12-01.

Reproduce the table with:

```
nufor bench-threads --nx 384 --ny 384 --steps 40 --threads 1,2,3,4,5,6,7,8 --repeats 3
```

Harness prints parity column (final field vs 1T run, exact bits): `DIFFERS` = lost FP identity. All 32 rows above = `exact` (bit-identical).

## The parity gate

Gate: `crates/nufor-core/tests/parallel_planar.rs`, one per lane. Marches at 1/2/4/8 threads, asserts conserved + SA fields bitwise-match 1T. CI-blocking; local regression + CI mirror also run them.
