# P4 reach re-measurement — clusters-contour pilot

Re-measures the pooled-tail reach of the engine-cut lane's burned-gas source
redistribution (`srd_redistribute`, `cutcell_combustion.rs`) on:

1. the COMMITTED uniform geometry (`cases/chamber-throat/case.toml`), and
2. this pilot's wall-clustered grid carrying the Rao parabolic bell polygon
   (`cases/engine-clustered-pilot/case.toml`).

Method: `reach_probe.rs` (this directory; copy to
`crates/nufor-core/examples/` and `cargo run --release -p nufor-core
--example engine_cluster_reach_probe -- <case.toml>`). It loads the case
through the CLI's typed reader, builds the grid through the SAME builder the
axi runner uses (`stretched_grid2d` for clustered / `grid2d` for uniform),
dissects the polygon with `AxiCutGeom::from_sdf`, then walks nine body
placements against the fixed grid with a VERBATIM replica of the campaign
ring-walk in `crates/nufor-core/tests/engine_pool_reach.rs`. The one stated
deviation: pool targets are each cell's own-row full volume (`dxs[i]*dys[j]`,
what the kernel marches) instead of the campaign test's scale-free constant —
identical on a uniform grid (both reproduce the campaign numbers exactly),
not identical on a graded axis, so the kernel's question is the one asked.

## Reach table (probe output, verbatim)

### Uniform committed case (chamber-throat, 110x40, dx=0.0015 dy=0.0025)

```
placement          cut  maxReach  maxRings  overshoot
committed           159         9         9       6.39
shift +1 col        131         1         1       6.39
shift -1 col        159         1         1       6.76
shift +2 col        130         1         1       6.39
shift -2 col        158         1         1       6.76
shift +1 row        148         9         9       6.40
shift -1 row        159         5         5       8.93
shift +half col     135         1         1       6.50
shift diagonal      238         1         1       7.49
worst reach 9 cells (domain bound 110), worst overshoot 8.93x, spread [9, 1, 1, 1, 1, 9, 5, 1, 1]
```

This reproduces the committed campaign's published numbers exactly (reach
1-9 cells across placements, worst overshoot 8.93x): the replica is faithful
on the geometry it was calibrated on.

### Clustered pilot case (engine-clustered-pilot, 110x60, dy first 0.0002 / last 0.002626, growth 1.08, cluster = wall)

```
placement          cut  maxReach  maxRings  overshoot
committed           136         1         1       6.58
shift +1 col        135         1         1       6.58
shift -1 col        135         1         1       6.58
shift +2 col        134         1         1       6.58
shift -2 col        134         1         1       6.58
shift +1 row        137         1         1       6.54
shift -1 row        238        15        15       6.74
shift +half col     145         1         1       6.55
shift diagonal      242        15        15       6.66
worst reach 15 cells (domain bound 110), worst overshoot 6.74x, spread [1, 1, 1, 1, 1, 1, 15, 1, 15]
```

Reading of the shift, stated as measurement not taste:

- Seven of nine placements pool within ONE ring; the two upward-slab
  placements (shift -1 row, shift diagonal) drive the reach to 15 cells. On
  the uniform case those same placements reach 5 and 1.
- Worst overshoot DROPS (8.93x -> 6.74x) while worst reach RISES (9 -> 15).
  That combination is what clustering does to the pooling target: the finest
  rows near the wall (first_cell 0.0002 m) make the per-cell target small,
  so membership sweeps more rings before the pool clears its target, but each
  ring adds proportionally smaller annular volumes, so the final overfill
  ratio falls.
- Reach 15 stays far inside the domain bound (110 columns; 60 rows). Nothing
  here approaches the fixed-halo failure mode gap1 warned about; the halo
  remains data-dependent and must stay measured, not assumed.
- Geometry census at the committed placement: uniform 159 cut cells / 44
  slivers / beta_min 0.00384; clustered 136 cut cells / 32 slivers /
  beta_min 0.00375. Comparable texture, slightly fewer slivers despite the
  finer wall rows.
- dt input check (the kernel floors global dt on `g.dx.min(g.dy)`): uniform
  floor 0.0015 m; clustered floor 0.0002 m — the global dt is ~7.5x tighter
  because one fine row sets the floor even though most of the field stays
  coarse. This is the dominant march-cost consequence of `cluster = "wall"`
  as implemented today (the kernel reads scalar min-width scalars, not
  per-row widths, for its stability estimate); flagged for P5, not changed
  here.

## Reproduction

Probes were run from this worktree at commit base f9e18c0 with toolchain
1.100.0 (fmt/clippy/test green on the same tree; see PR body). Full stdout of
both probe runs lives in the PR description; the throat-zone slices are
committed as `throat_profile_uniform.csv` and `throat_profile_clustered.csv`.
No engine march was run; no bench claims are made or implied.