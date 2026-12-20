# P4 provenance — clusters-contour pilot

Deliverable class: receipts only. No gate entry, no solver edits, no schema
changes, no bench claims. The pilot case (`case.toml`) is a measurement
fixture, not a gated record; committing a settled record beside a gate is P5.

## Contour source class: Rao parabolic bell approximation

Construction (all radii relative to the throat radius Rt, angles from the
local arc frame):

- Exit radius: `Re = sqrt(eps) * Rt`.
- Bell length: `LN = L_frac * (sqrt(eps) - 1) * Rt / tan(15 deg)`, with
  `L_frac = 0.8` (an 80% bell).
- Throat entrant arc: radius `1.5 Rt`, swept `-135 deg -> -90 deg`.
- Post-throat circular entrance section: radius `0.382 Rt`, swept
  `-90 deg -> (theta_n - 90) deg`; its endpoint is the inflection point N.
- From N to the exit E: a single **canted (skewed) parabola**, tangent to the
  entrance-section arc at N, leaving at wall angle `theta_n` and arriving at
  `theta_e`. (SP-8120 calls this family the "canted-parabola contour"; Rao's
  tangent-graphic construction gives the same curve.)
- Chamber end: flat chamber at the committed case radius, cubic-Hermite
  descent blended into the entrant arc tip so the polygon starts horizontal.

### Design point (this pilot)

| quantity | value |
| --- | --- |
| eps = Ae/At | 4.0 (exact by construction) |
| throat radius Rt | 0.020605 m at x = 0.149250 m (committed chamber anchors) |
| exit radius Re | 0.041210 m at x = 0.210769 m |
| bell length | 0.061519 m (conical equivalent 0.076899 m, 80%) |
| theta_n (inflection) | 23.8781 deg |
| theta_e (exit) | 15.3383 deg |
| entrant arc start | -135 deg |
| meridian points emitted | 817 (`meridian.csv`) |
| polygon verts | 67 incl. closure (`verts.toml`) |

Angle tables: `rao_gen.py` embeds the theta_n/theta_e-vs-epsilon digitizations
that back the SP-8120 design chart (page 15 of the monograph), interpolated in
log(eps) and log(L_frac). Cross-checks performed while writing it: linear
interpolation of the same tables reproduces theta_n = 23.8785 deg /
theta_e = 15.3382 deg at (eps = 4, 80%), matching the embedded-table values to
0.0004 deg; endpoint slopes of the generated parabola equal tan(theta_n) and
tan(theta_e) numerically; the throat minimum and exit radius land on target
within 2e-3 m assertions.

Mass-flow statement at the design point (frozen chemistry, gamma = 1.2, the
same gas law the committed case runs): the expansion ratio is 4.0 exactly;
isentropic supersonic branch gives exit Mach 2.6194, pe/p0 = 4.3513e-2;
ideal vacuum thrust coefficient (momentum + pressure term) = 1.607 vs the
equivalent 15-deg conical nozzle's cosine-limited <= 1.580. Choked mass flux
at the committed inlet state (rho_t = 6.191099 kg/m^3, T0 = 3676.53 K,
gamma = 1.2) is G = 5589.9 kg/(s m^2); at fixed throat area and chamber state
mdot is independent of eps, so the bell's gain is in CF, not feed.

### Citations

Verifiable primary/secondary sources actually used:

1. NASA SP-8120, "Liquid Rocket Engine Nozzles" (Space Vehicle Design
   Criteria, Chemical Propulsion, July 1976) — the theta_n/theta_e design
   charts and the canted-parabola recommendation (sec. 2.1.2.1.1 / Fig. 5).
   https://ntrs.nasa.gov/citations/19770009165
2. G. V. R. Rao, "Exhaust Nozzle Contour for Optimum Thrust," Jet Propulsion
   28(6):377-382, June 1958. doi:10.2514/8.7324 — the variational optimum the
   parabolic family approximates.
3. G. V. R. Rao, "Approximation of Optimum Thrust Nozzle Contour," J. Amer.
   Rocket Soc. (received Jan 4 1959; commonly cited as 1960) — the tangent
   construction for the parabolic bell (entrant arcs + skewed parabola).
4. NASA CR-3646, "Perfect bell nozzle parametric and optimization curves"
   (1983) — gamma = 1.2 parametric family (citation 10 of
   `cases/engine-roadmap-gaps/citations.md`).
5. Secondary cross-checks used while validating the construction: Seitzman,
   AE6450 "Rocket Nozzle Geometries" notes (1.5 Rt / 0.382 Rt arcs, slope-
   matched parabola); Reaction Research Society, "Making Correct Parabolic
   Nozzles" (2023), which traces the arc-frame equations Eqs. 2-6 above.

Citation-discipline note: the commission memo also named "Rao 1949" and
"Babu 1989" as pattern citations. Neither could be located in any reachable
bibliography during preparation; the verifiable Rao parabolic-bell sources
are 1958 (optimum theory) and 1959/1960 (approximation paper). They are cited
here instead rather than repeating unverifiable attributions.

## Generator and outputs

- `rao_gen.py` — deterministic (stdlib-only, offline). Prints the
  eps/throat/exit summary above; writes `meridian.csv` (dense 817-point
  meridian, x/r in metres) and `verts.toml` (the body polygon). Regenerating
  is reproducible: the `verts` line byte-matches the polygon embedded in
  `case.toml` (checked mechanically, see REACH.md toolchain note).
- Pattern follows `cases/nozzle-cdv/mesh_gen.py`: generator beside the case,
  tabulated outputs committed beside it.

## Clustering-knob verification (the STOP gate)

Finding: **the `source = "clustered"` knob IS wired for the axi cut lane.**
Chain, read end to end:

1. `crates/nufor-config/src/schema.rs` parses `[mesh] source = "clustered"`
   with `first_cell` / optional `growth` / optional `cluster` (wall, channel,
   midplane, top); `validate.rs` enforces `first_cell` presence and the mode
   enum.
2. `crates/nufor-cli/src/main.rs:769-814` (`build_2d_mesh_in`): the
   clustered branch builds `nufor_core::Clustering { first_cell, growth }`
   and dispatches on the mode; `"wall"` calls `stretched_grid2d`, whose
   graded y-faces become `Grid2d.dys` (per-row widths).
3. The axi cut lane consumes those per-cell widths: `AxiCutGeom::from_sdf`
   takes the `Grid2d` with its `dxs`/`dys` arrays and computes volumes, band
   heights and column areas per cell (PR #51 made cut volumes and face areas
   read them). The probe in this directory dissects the pilot polygon through
   that exact path and the numbers come out finite and sane (REACH.md).

Observations recorded, not acted on (out of P4 scope, no patches shipped):

- `cluster = "top"` looks miswired: it mirrors the bottom-clustered face list
  about ymid and feeds it to `rectilinear_grid2d`, which requires strictly
  increasing faces — a mirror reverses order, so the call should always fail
  with `InvalidArgs`. No test exercises "top" (repo grep shows only the
  enum/validation site). Not touched here; flag for whoever owns mesh knobs.
- The probe replicates the engine_pool_reach ring-walk with per-cell pool
  targets (what the kernel marches); the committed test folds the target to a
  constant because on a uniform grid the two are identical. On a graded axis
  they are not the same question, so the deviation is stated in
  `reach_probe.rs`'s header and REACH.md rather than hidden.

## Files added (before -> after shape)

- `cases/engine-clustered-pilot/rao_gen.py` — NEW. Analytic contour
  generator (was: nothing; nearest prior art `cases/nozzle-cdv/mesh_gen.py`
  cosine-area-law pattern).
- `cases/engine-clustered-pilot/meridian.csv` — NEW. Dense (x, r) table,
  817 rows (was: none for this contour).
- `cases/engine-clustered-pilot/verts.toml` — NEW. Body polygon, 67 verts
  incl. closure (was: committed polygon lives inline in each case.toml).
- `cases/engine-clustered-pilot/case.toml` — NEW. Pilot case: the same
  physics/boundaries block shape as `cases/chamber-throat/case.toml`, with
  `mesh.source = "clustered"`, `first_cell = 0.0002`, `growth = 1.08`,
  `cluster = "wall"`, `nx = 110, ny = 60, x1 = 0.210769`, and the Rao body
  polygon. Not a gate: no workflow references it.
- `cases/engine-clustered-pilot/reach_probe.rs` — NEW. Standalone measurement
  binary (grid builder + verbatim ring-walk replica + throat census). Kept
  out of `crates/nufor-core/examples/` so the delivery adds no compiled
  surface; copy it there to run (usage in its header).
- `cases/engine-clustered-pilot/REACH.md` — NEW. Reach re-measurement tables.
- `cases/engine-clustered-pilot/FIELD_CHECKS.md` — NEW. Throat-area step
  profiles, census, seed-sizing ledger.
- `cases/engine-clustered-pilot/throat_profile_uniform.csv`,
  `throat_profile_clustered.csv` — NEW. Axial column-area profiles around the
  throat (probe stdout, verbatim).
- `cases/engine-clustered-pilot/PROVENANCE.md` — this file.

## Sites refused to touch (and why)

- Solver/P3 files (`convergence.rs`, `termination.rs`, `schema.rs`,
  `main.rs` core changes) — P3 in flight on another branch; editing them here
  would collide and violates "NO solver edits".
- Gates, tests, fixtures (`.github/workflows/*`, `crates/*/tests/*`,
  committed case records) — brief hard requirements 2/4; the new case.toml is
  referenced by nothing executable.
- Shared tree `/home/ebarleb/Bots/nuFor` — read-only by protocol.
- Marquee binary rebuild, full engine march — brief hard requirement 6.
- The `"top"` cluster mode bug above — noted, not patched (scope).

## Open items handed to P5

1. Injector-seed semantics. The pilot scales the committed precedent seed by
   the grid-throat ratio (see FIELD_CHECKS.md). First-principles flux matching
   disagrees with the committed pair by a factor ~1.9; the reservoir boundary
   condition's flux model decides which is right, and that must be resolved
   BEFORE a settle-qualified march picks a seed.
2. Larger-eps variants: this pilot deliberately stays at eps = 4 so the
   chamber + bell fit the committed domain (y1 = 0.1 m, x1 = 0.2108 m). The
   generator takes eps as a constant; larger eps needs a longer domain or a
   smaller chamber radius decision.
3. Wall-duty receipts need a settled march (P5); P4 cannot produce them
   without violating the no-march rule (see FIELD_CHECKS.md).