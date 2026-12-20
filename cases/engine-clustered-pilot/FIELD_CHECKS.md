# P4 field checks — throat texture, census, seed ledger

All numbers from `reach_probe.rs` runs at base f9e18c0 (uniform committed
case + this pilot case); raw stdout quoted inline where it matters. The axial
column-area slices around each throat are committed as the two
`throat_profile_*.csv` files (probe stdout verbatim).

## Throat area step profile (sawtooth check)

Minimum column flow area per grid column (`AxiCutGeom::column_area`), slice
around the throat, step = |A_i - A_{i-1}| / max(A_i, A_{i-1}).

| quantity | uniform committed (chamber-throat) | clustered pilot (this case) |
| --- | --- | --- |
| throat column index | 97 | 77 |
| throat x [m] | 0.146250 | 0.148496 |
| min column area [m^2] | 1.336404e-3 | 1.330257e-3 |
| analytic pi*Rt^2 [m^2] | 1.333814e-3 | 1.333814e-3 |
| error vs analytic | +0.19% | -0.27% |
| worst step inside throat zone (+/-8 cols) | 0.105186 | 0.091941 |
| worst step over whole run (exit face excluded) | 0.105186 | 0.118194 |
| cut cells / slivers / beta_min (committed placement) | 159 / 44 / 0.00384 | 136 / 32 / 0.00375 |

Observations:

- Both grids resolve the neck to better than +/-0.3% of the analytic throat
  area; the clustered grid lands slightly UNDER the contour circle while the
  uniform staircase lands OVER it. For reference, the committed-case doc
  (`docs/numerics/2d/chamber-throat.md`) measures its own staircase throat at
  1.2566e-3 m^2 with the polygon body — the difference is representation
  (cut columns integrate the true curved boundary here), not geometry drift.
- Sawtooth texture does not worsen under clustering: the worst axial step in
  the throat zone DROPS from 0.1052 to 0.0919 even though dx grows 27.7%
  (0.0015 -> 0.001916 m), because the graded rows sharpen the wall crossing.
  No single-column spike dominates the profile; steps vary smoothly by ~2x
  across the zone, which is normal for a sloped wall sampled at column
  spacing, not a checkerboard signature.
- The clustered grid's whole-run worst step (0.1182) sits outside the throat
  zone; nothing anomalous was observed there beyond exit-plane closure
  effects the probe excludes by construction.

## Wall-duty CSV — NOT RUN, deliberately

The commission lists a wall-duty csv among field checks, but a duty record is
a function of time-integrated wall heat flux over a SETTLED march, and the
brief's hard requirement 6 forbids running a full engine march or rebuilding
the marquee binary in P4. There is no legitimate way to produce wall-duty
numbers without those; fabricating placeholder columns would poison whatever
schema P5 inherits, so the receipt omits them instead. The gap is declared
here, in PROVENANCE.md (open items) and in the PR body. First settle-qualified
march on this case (P5) should emit it.

## Injector-seed ledger (gap1 failure mode 4)

Precedent (`cases/chamber-throat/case.toml`): injector 7.0146e-4 m^2 pairs
with a grid min-column throat of 1.336404e-3 m^2, ratio 0.5248858; that pair
is the one the committed records ran.

This pilot (cut-lane throat 1.330257e-3 m^2, measured):

- **Shipped seed:** precedent-ratio scaled,
  7.0146e-4 * (1.330257 / 1.336404) = **6.982337e-4 m^2** (in case.toml).
  This keeps whatever the reservoir BC + stable march jointly validated; the
  geometry adjustment is only -0.46%.
- **First-principles alternative (NOT shipped):** choking the feed against the
  grid's throat capacity with gamma = 1.2 frozen chemistry gives
  G_choked ~= 5589.9 kg/(s m^2) and mdot ~= 7.436 kg/s at At = 1.330257e-3;
  divided by the 7 MPa unchoked supply flux (~5585.1) that implies an injector
  of ~1.331e-3 m^2 — about 1.9x the precedent seed. Since the PRECEDENT pair
  is known-stable and does NOT satisfy that formula, the discrepancy lives in
  the reservoir/inflow BC model, not in the arithmetic, and resolving it
  requires reading how `reservoir_inflow` converts (p0, A_inj) to mass flux.
  Recorded as P5 open item #1 in PROVENANCE.md rather than silently picking a
  third number.
- The sizing decision is flagged in case.toml comments at the knob itself, so
  a future reader cannot mistake either choice for derived-from-first-
  principles truth.

## Clustering-knob wiring evidence (the STOP gate result)

Wired end-to-end; see PROVENANCE.md section "Clustering-knob verification"
for the chain read-out. Empirical confirmation from this directory's probes:
the pilot case loads through the CLI's typed config reader, builds via
`stretched_grid2d`, and dissects through `AxiCutGeom::from_sdf` producing
finite volumes with the expected graded-row signature (dy first 0.0002 m ->
last 0.002626 m, growth 1.08, 60 rows; 9 rows fully below throat radius at
the wall side). One unrelated defect surfaced during verification
(`cluster = "top"` mirror order breaks `rectilinear_grid2d`'s monotonicity
check); noted in PROVENANCE.md, untouched here.