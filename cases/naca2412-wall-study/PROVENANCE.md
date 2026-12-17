# Provenance - NACA 2412 wall-treatment study

Frozen receipts for the README cut-cell-vs-staircase section. The campaigns
themselves live under `plans/showcase-naca768/` which is gitignored; this
directory holds the durable subset (series + verdict lines) so the published
numbers stay checkable without the campaign tree.

## What each file is

- `settled.csv` - final settled coefficients per lane, copied from each lane's
  last `series.csv` row plus its campaign-ledger verdict line. Verdict
  `converged-strict-dual-gate` means the driver logged CONVERGED: residual held
  <= 30 through a 500-step streak AND |dC_D|, |dC_L| < 2% across the chunk
  boundary. Staircase lanes never reached that verdict.
- `h50-series.csv` - byte-faithful copy of the marquee lane's full residual and
  coefficient history (34 chunks).

## Campaign facts (from campaign-ledger.md, 2026-12-16/17)

- h50 cut lane: invocation 1 ran 2026-12-16 22:59 to 2026-12-17 09:24 EST,
  34 chunks, 37469 s wall, 2572x876 = 2,253,072 cells, target-t window
  2.3002e-3 s ended early at t=8.55e-4 s on the dual gate. Converged-field
  snapshot: `plans/showcase-naca768/steady-attempt-h50-cut/converged-20261217T0923/`
  (VTK md5 c76705b114aadffa818e53b82f0954b6, 180 MB, not committed).
- Binary used end-to-end: `target/release/nufor` md5
  c3e950f2bc9d1b0dffe7bc914a56470c, verified unchanged before and after the run.
- Scheme: first_order reconstruction, HLLC flux, cfl 0.4, perfect gas gamma 1.4,
  mu 1.716e-5 kg/(m s), cut-cell embedded polygon body (case.toml in the
  campaign dir). All lanes share this recipe; only mesh and wall treatment vary.
- Meshes: graded bisection refinement of the original generator coords (the
  h100 generator script is lost off-disk; endpoints and monotonicity were
  preserved, min spacing exactly 5e-5 m at h50). Mesh files ~1 MB each, left
  uncommitted; regenerate from `mesh-h50.coords` lineage if ever needed.
- Caveat carried in the README: first-order settled magnitudes shift with grid
  (C_D 0.182/0.115/0.175/0.181 across h100/h200/h400/h50); compare like-for-like
  within one scheme only. No experimental validation data attached.
