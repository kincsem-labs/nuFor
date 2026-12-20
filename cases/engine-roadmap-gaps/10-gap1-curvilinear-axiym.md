---
title: Gap 1 - curvilinear axiym scoping for engine contours
---

Question: what does it take to march real ENGINE CONTOURS (converging section,
throat, bell expansion) rather than the geometry the engine lane marches today?
This file maps what exists, then scopes options with parity risk against the
byte-reproduction gates. Every file:line ref is at base e2363ee258ca
(origin/main tip at study time; PR #46 landed mid-study and shifted some line
numbers - refs below were re-verified AFTER the fast-forward). External methods
carry numbered citations resolved in `citations.md`; projections are labeled.
Nothing here was benched.

## First, a correction with receipts

The brief framed today's geometry as "simplified". The engine lane is not
shapeless: `cases/chamber-throat/case.toml:60` carries a 112-vertex polygon
running the chamber wall (r ~= 0.099995 at x = 0.00075) down a converging
contour to the throat at (0.14925, 0.020605), then expanding through a bell to
r = 0.028974 at x = 0.16425 before the exit face. That is a real
converging-diverging meridian; modeled exit area ratio eps ~= 2
((0.028974/0.020605)^2 = 1.98). The cut-cell lane consumes it exactly:
`SolidPolygon::signed_distance` is exact Euclidean distance to the
piecewise-linear surface (`crates/nufor-core/src/body.rs:332`), and
`AxiCutGeom::from_sdf` (`crates/nufor-core/src/cutcell_axi_geom.rs:115`)
dissects every cell against that SDF on a 16x16 sub-lattice
(`NSUB = 16`, `cutcell_axi_geom.rs:45`; its doc comment states sixteen
resolves the wall angle to a few degrees, where coarser lattices put a STEP
between adjacent faces - a flux discontinuity in disguise).

So the contour EXISTS and is represented exactly to its own polygon. The gap
to "engine contours" is four specific classes, not existence:

1. contour SOURCE fidelity: hand-sampled verts at 1.5 mm axial spacing vs an
   analytic meridian (Rao optimum contour, MOC output, parabolic bell). The
   polygon is the bottleneck, not the cut machinery.
2. expansion ratio and domain scale: eps ~= 2 today; production bells run
   much larger ratios - NASA's perfect-bell curve family spans eps 10 to 6100
   at gamma = 1.2 (citation 10), the same gamma the chamber case runs
   (`case.toml` physics block: `gamma = 1.2`) - needing longer domains and
   wall-normal resolution through the expansion.
3. wall-normal resolution control: the committed chamber mesh is uniformly
   spaced (`[mesh] nx/ny/x0/x1/y0/y1`, `case.toml:26-32`, i.e. the default
   `source = "uniform"` path, `crates/nufor-config/src/schema.rs:450-459`).
   Per-axis face lists ARE supported: `rectilinear_grid2d` builds
   `Grid2d.dxs/dys` from arbitrary strictly-increasing face arrays
   (`crates/nufor-core/src/rectilinear.rs:18`, fields at `grid2d.rs:29,31`),
   and the axiym updates consume them (`axi.rs:1277` divides by `g.dxs[i]`).
   Boundary layers and the throat gradient want clustered rows; the committed
   case gets uniform ones. (One non-uniform committed precedent exists, but on
   the file-mesh path: `cases/cylinder-stagnation-fay`.)
4. wall CONDITION surface: the five-leg wall bracket
   (`cases/engine-wall-bracket/`) rides the same polygon through the
   `wall_representation = "cut"` paths (`crates/nufor-cli/src/main.rs:1607`,
   guarded again at `:1639`). Any geometry upgrade must keep those legs
   runnable.

One more locate result, stated plainly because the brief guessed differently:
Fay-Riddell does not feed the engine lane. `fay_riddell_q` / `fay_riddell_q_2d`
(`crates/nufor-core/src/fay_riddell.rs:76,92`) back the ENTRY-side stagnation
heating comparison in `cases/cylinder-stagnation-fay` (closed-form value
carried in its `reference.json`: 8.48 W/cm^2 vs marched mean 10.87), and the
CLI touches the module only for the `mu_n2` viscosity fallback
(`main.rs:4841`). Engine wall heating is measured directly from the marched
field at `WALL_DUTY_STRIDE = 50` (`main.rs:51`, sampled root-only at
`main.rs:1970`). There is no engine-side FR leg to preserve or upgrade.

## Current capability map (what exists, where)

| surface | what it covers | refs |
|---|---|---|
| rectilinear axiym march | annular 1/r treatment: radial momentum source, radius-weighted faces, per-cell widths consumed in updates | `crates/nufor-core/src/axi.rs:1277` `advance2d_axi`, rk2 wrapper `:2785` |
| non-uniform rectilinear grids | per-axis face lists -> `Grid2d.dxs/dys`; strict-increase validation | `rectilinear.rs:18`, `grid2d.rs:29,31` |
| cut-cell axiym geometry | annular fluid volumes, radius-weighted face apertures, telescoping fluxes, column flow area | `cutcell_axi_geom.rs:52,85,115,450,456,462` (`vol` field `:56`) |
| engine cut lane (serial) | combustion eos + nine-species Li2004 + cut wall, one kernel (`advance2d_combustion_axi_cut`, rk2 wrapper `:912`) | `crates/nufor-core/src/cutcell_combustion.rs:228`; dt/pooling refs below |
| engine cut lane (MPI) | windowed HALF A, byte-only MERGE 1, replicated tail, HALF B, MERGE 2, rank-local chemistry bands (#46) | `cutcell_combustion_mpi.rs:562` step fn, merges at `:449-472,520-535`, chem merge call `:649` |
| body-fitted curvilinear O-grid | mapped cells carry centroid/area; faces carry midpoint r, length, outward normal; face-frame HLLC; closed-polygon exact radial source; tanh wall clustering | `curvilinear.rs:27,40,55,115,238,249` |
| curvilinear source identity | face annular areas `sa = 2pi r len` at `:565-568`; source `src_y = p * 2pi * A / vol`, `A = a_T - a_B + a_R - a_L`, `a_f = r_f len_f nr_f` (`:583-608`); exact for any quad; the x-face terms are required where the grid curves - dropping them poisoned the nose seam (comments at `:585-601` record that failure and cure) | `curvilinear.rs:561-608` |
| curvilinear lane limits | hardcoded sphere-cone body (`body_point` `:80`, runner demands `[body] sphere_cone`, `main.rs:2240-2258`); species lane refused at TWO sites (`unreachable!("species lane rejected before the curvilinear march")` at `:401` and `:656`); thermos closure threaded through `face_prim` at `:396` | as listed |
| unstructured triangles | planar only: zero `axi` matches in `solver_u.rs` | `crates/nufor-core/src/solver_u.rs` |
| AMR | planar only: zero `axi` matches in the march driver | `crates/nufor-core/src/amr2d_march.rs` |

## Effect on the 1/r source treatment, per option

The rectilinear lanes carry the source as an explicit pointwise term
(`p/r_c` momentum source plus `(1/r) d(r f_r)/dr` differencing, documented in
the `axi.rs` header and implemented at `:1277`). The curvilinear lane carries
it as a geometric identity instead: the closed-polygon area weighted by face
annular areas gives `p * 2pi * A / vol` (`curvilinear.rs:583-608`). That is
Gauss's theorem applied to the annulus, discrete-exact for ANY quadrilateral
regardless of curvature - which is why it survives the nose cap where a
y-faces-only approximation failed (same comments; the residue scaled like
1/vol on tiny pole cells).

Any option that keeps SOME structured cell whose faces carry (midpoint r,
length, normal) reuses the closed-polygon source unchanged. Any option that
moves to per-cell Jacobian tensors imports the full metric-consistency
discipline: strong conservation form (Vinokur, citation 1), conservative/curl
metric evaluation (Thomas-Lombard class, citation 2; modern optimized variant,
citation 6), GCL obligations when meshes move or metrics interact with motion
(citation 2; the Julia package literature frames the same discipline, citation
5), and freestream-preservation checks, since inconsistent metrics corrupt a
uniform flow (citation 6's whole subject).

## Options

### Option A - wall-clustered non-uniform cut-cell engine case (SURVIVES, minimum viable)

Mechanism. Keep the rectilinear x-slab decomposition, the SDF cut and the
whole engine-cut kernel. Change the BACKGROUND GRID: build per-axis face lists
clustering radial rows toward the contour and (optionally) axial columns
toward the throat, carried through the existing `source = "file"` coordinates
path (schema dialect keys at `schema.rs:450-459`; `rectilinear.rs:18` already
builds `dxs/dys` from face positions). Add an analytic contour GENERATOR in
python beside `cases/nozzle-cdv/mesh_gen.py`, which already demonstrates the
pattern end to end: cosine-area-law radius generator emitting both a dense
contour table and the 61-vert body polygon (`mesh_gen.py`, Liou CDV nozzle,
AIAA 87-0355). Extend it to Rao/parabolic meridians at whatever vertex
spacing the case wants; the bell-endpoint construction standard for such
contours is tabulated in NASA SP-8120 (citations 9, 10).

Blocker found by audit (this is a FINDING, not a design-around): the cut
geometry and cut-kernel volume paths assume UNIFORM spacing. Verified:
`cutcell_axi_geom.rs` contains ZERO `dxs`/`dys` references; its ClosedFace
areas hardcode the constant width (`cutcell_axi_geom.rs:396,417`:
`2 pi r g.dx`), and the kernel's fluid-volume math uses constants too
(`cutcell_combustion.rs:653` `v_fluid = beta*pi*(rp^2-rm^2)*g.dx`, `:730`
`vfull_cell = g.dx*g.dy`, test helper `:1436`) while its dt scaling DOES go
per-cell (`:178,:187,:495,:502` use `g.dys[j]`/`g.dxs[i]`; dt itself at `:273`
takes `g.dx.min(g.dy)`). Under a clustered grid the constants are wrong in
exactly the cells that matter most. The fix is an index-generic audit:
replace constant-width reads with per-cell widths. On uniform grids
`dxs[i] == dx` elementwise (`grid2d.rs:79-80` fills them from the scalar), so
the replacement is bit-neutral and every existing gate absorbs it unchanged.

Effect on 1/r treatment: none in FORM. The annular measure (volume weights by
r, apertures weighted by radius) is already radius-aware; only the CELL WIDTH
inputs change from constant to per-cell.

Parity risk vs gates: LOW, additive. The byte gate
`engine_cut_merges_notice_free_and_reproduces_the_serial_bytes`
(`crates/nufor-cli/tests/mpi_cli_engine_cut.rs:225`) runs the committed
110x40 UNIFORM fixture (embedded `final_time = 1.0e30`, cap-only stop,
`mpi_cli_engine_cut.rs:116`); a per-cell-width refactor that is bit-neutral on
uniform grids cannot move its bytes. Gate contract needs NO versioning. New
behavior rides new case files; their receipts get frozen only when a case
commission decides to gate them.

Complexity class: MEDIUM, rust-only, one lane. Files touched (class-level):
`cutcell_axi_geom.rs` (width reads, ClosedFace areas),
`cutcell_combustion.rs` (three volume sites), possibly
`cutcell_combustion_mpi.rs` if window slicing touches widths (windows slice
columns of a rectilinear grid; likely clean, must be checked against #46's
band layout - see Gap 2 for the band code location), and `nufor-config`
schema ONLY if a clustering knob is declared in TOML (else the coordinates
file carries it). No Fortran, no kernel surgery, no restart-format change.
Tests: existing gates must stay byte-identical (regression detector), plus
unit tests for the width-audited geometry on a two-spacing grid, plus a
pool-reach re-measurement (failure mode 1).

Failure modes.
1. Sliver concentration: clustering puts more cuts into smaller cells. The
   SRD pooling walk's reach is PLACEMENT-dependent, not flow-data-dependent -
   measured across 9 placements on the committed geometry: reach 1-9 cells,
   ring overshoot <= 1 ring past target, worst overshoot 8.93x
   (`docs/research/engine-cut-mpi-diagnosis.md` Correction 1, `:21-37`;
   campaign test `crates/nufor-core/tests/engine_pool_reach.rs`). Clustered
   placements shift that distribution. The pooled tail still bounds cell size
   correctly (that is its job), but the reach measurement must be re-run on
   the clustered contour before trusting halo reasoning. PROJECTED, UNMEASURED.
2. dt collapse: `beta_min` picks the smallest pooled target volume
   (`cutcell_combustion.rs:260-273`) and dt scales with `g.dx.min(g.dy)`
   (`:273`); aggressive clustering shrinks both and slows the march. Tune
   cluster strength against measured dt, not taste.
3. Area-step flux texture: adjacent-face open fractions already step -
   max column jump 26.6% staircase vs 11.8/8.9/6.5% cut-cell at successive
   refinements (`docs/numerics/2d/chamber-throat.md:59`). Non-uniform seams
   add another step source. Watch the throat station profile for sawtooth
   pressure.
4. Seed mismatch recurrence: the chamber injector area was sized against the
   GRID's throat; a contour-sized seed over-drove 4% and the throat never
   settled, while the grid-sized seed held flux from step 1
   (`docs/numerics/2d/chamber-throat.md:22`). Any new grid re-derives that
   balance; the trap is documented, not solved. Related known-open item: the
   converging-section loss attributed to wall REPRESENTATION rather than
   fineness (`chamber-throat.md:156`) is what a contour-following upgrade
   would attack - and quantifying the improvement is part of the payoff.

### Option B - curvilinear O-grid extended to combustion closures (SURVIVES, later phase)

Mechanism. Generalize `curvilinear.rs` past the hardcoded sphere-cone:
replace `body_point`/normal logic (`curvilinear.rs:80-110`) with a profile
sampler over an arbitrary meridian ((x, r) points plus tangents - Rao/parabolic
output from the citation-9/10 families, or an MOC contour), keep transfinite
interpolation and tanh clustering (`wall_cluster`, `:238`), and wire the
combustion closure into `face_prim` (`:396` region; today both species paths
hit `unreachable!` at `:401` and `:656`). The wall becomes the j=0 mesh
surface (slip/adiabatic plumbing already exists in the face loop,
`curvilinear.rs:506-534`), so wall-bracket conditions plug into the same face
loop. No cut cells: the wall is in the mesh, clusterable by construction.
Precedent that this class solves real nozzle problems: axisymmetric
body-fitted Euler solvers on wall-clustered curvilinear grids with throat
clustering ran realistic nozzle configurations two decades ago (citation 7);
NASA ran reacting full-nozzle flowfields on body-fitted coordinates for the
SSME (citation 13).

Effect on 1/r treatment: the closed-polygon identity already handles curved
cells exactly; annular face areas `sa_f = 2pi r_f len_f` are already there
(`:565-568`). Nothing new for straight-ish meridians. Sharp throat curvature
is the risk: mapped rows converge near high curvature; need a
minimum-radius/negative-volume check at build time (the pole clamp at `:558-560`
is the existing pattern for degenerate first-row cells).

Parity risk vs gates: the curvilinear lane is a DIFFERENT runner
(`run_case_axi_curv`, `main.rs:2240`), so engine-cut byte gates are untouched.
But it has NO parity infrastructure of its own: the MPI diagnosis explicitly
lists "Uncovered: curvilinear axiym (non-root guard, no gate)"
(`docs/research/engine-cut-mpi-diagnosis.md:53`). An MPI curvilinear engine
lane would need a NEW serial-twin byte-gate pair; the window-copy premise
(windows are column windows sliced verbatim from a rectilinear grid) does NOT
transfer to mapped grids without fresh design. Gate contract: additive (new
gate family), no versioning of existing ones.

Complexity class: MEDIUM-LARGE. Files: `curvilinear.rs` (profile sampler,
closure branch), CLI body-section + runner, wall-condition plumbing, new
tests/gates. The closure wiring is plumbing, not kernel surgery: the Li2004
arm is pure rust (`chem_kernel.rs:169` `li_arm`), Fortran untouched, and the
nine-species closure functions take (rho, e_int, y) per cell
(`combustion_closure.rs:43-106`).

Failure modes.
1. FacePrim construction for combustion must evaluate EXACTLY what
   `closure9` evaluates or the serial twin diverges by construction;
   mitigation: ship the serial twin FIRST, MPI never in the same commission.
2. Transfinite interpolation quality at the chamber-throat inflection and at
   the bell knee; algebraic clustering can overshoot on concave meridians.
   Citation 7's grids used exponential stretching scaled by LOCAL nozzle
   radius - a workable recipe to copy, not invent.
3. Losing cut-cell exactness: the mapped wall is faceted at node spacing
   anyway, so the fidelity gain over Option A comes from CLUSTERING and wall
   alignment, not exotic geometry.
4. No MPI story yet; a single-rank long bell march is slow (scale the #33
   fixture times to bigger grids - PROJECTED, UNMEASURED).

### Option C - full non-orthogonal curvilinear FV with per-cell metric tensors (KILLED for now)

Mechanism. General (xi, eta) mapping with forward/inverse Jacobians stored
cell- and edge-centered, consistent interpolation between the two, gradient
reconstruction through inverse metrics (Modified Green-Gauss class, citation
4), conservative/curl metric discretization preserving freestream (citations
2, 6), GCL-checked when anything moves (citation 2; package rationale,
citation 5). Strong conservation form in general curvilinear coordinates is
classic (citation 1).

Why killed, in writing. (1) It buys nothing the engine class needs that
Option B does not cover: nuFor bodies are STATIC (no moving-mesh GCL term;
citation 2's core scenario does not arise), the meridian is a graph over x
(single-valued profile; no multi-block necessity), and `curvilinear.rs` ALREADY
stores the metric-equivalent data (face normals, lengths, areas) and evaluates
the source through the exact closed-polygon identity rather than pointwise
Jacobian arithmetic. (2) Cost class is XL: new grid object, reconstruction
rewrite everywhere, metric-consistency machinery, and a validation burden
(freestream-preservation checks per citation 6 - inconsistent metrics leave
spurious source terms and can destabilize) disproportionate to payoff. (3)
The literature flags the failure mode we would import: analytic or averaged
metrics violate the discrete identities; only conservative forms differenced
with the scheme's own operators do (citations 2, 6). Revisit ONLY if a future
commission needs moving/deforming meshes or multi-block topology. Negative
result recorded with the reason intact.

### Option D - piecewise-conical cells with analytic cone metrics (KILLED, dominated)

The idea: describe the bell as N conical frusta and give each cell analytic
cone metrics. Killed because the existing representation consumes the SAME
information exactly: the polygon IS a faceted meridian,
`SolidPolygon::signed_distance` is exact to it (`body.rs:332`), and the cut
dissection samples that exact SDF at 16^2 sub-points (`cutcell_axi_geom.rs:45`,
`:115`). Discretization error lives in (a) polygon vertex density and (b)
background-grid alignment/clustering - both of which Option A fixes directly.
Option D adds a parallel geometry vocabulary with no fidelity advantage.
Dominated by Option A at lower complexity.

### Option E - route engine geometry through the unstructured triangle lane (KILLED)

Killed: zero axisymmetric handling in `solver_u.rs` (verified by search), so
the annular source, radius-weighted faces and the whole 1/r discipline would
be written from scratch on a lane with NO axiym history, while delivering less
wall alignment control than Option B and none of Option A's gate absorption.

## Survey rows (method -> applicability -> verdict)

| # | method | citation | applicability | verdict |
|---|---|---|---|---|
| 1 | static body-fitted mapped FV, closed-polygon radial source | in-repo: `curvilinear.rs:583-608`; identity is Gauss thm on the annulus | proven exact on curved quads in-tree (nose-cap lesson) | KEEP as the source treatment for Option B |
| 2 | strong conservation form in curvilinear coords | Vinokur 1974 (citation 1) | governs any Option C; validates that Option B's identity route is a sound special case of transformed conservation | REFERENCE for C kill rationale |
| 3 | conservative/curl metric terms, GCL | Thomas-Lombard 1979 (citation 2); optimized-metrics successor (citation 6); CurvilinearGrids.jl (citation 5) | obligation imported by Option C; motivates keeping B metric-light | KILL driver for C |
| 4 | modified Green-Gauss gradient reconstruction on non-orthogonal meshes | Deka et al., JCP 422:108325 (2020) (citation 4) | Option C machinery; consistent on large-curvature/high-aspect meshes but iterative cost grows with non-orthogonality | REFERENCE only |
| 5 | body-fitted grid generation for arbitrary boundaries | Thompson-Thames-Mastin 1974 (citation 3) | grid-generation background; not needed while meridians stay graphs over x | REFERENCE only |
| 6 | axisymmetric nozzle Euler on wall-clustered body-fitted grids, throat clustering | Azevedo-Fico, ICAS-92-4.1.2 (citation 7) | direct precedent: realistic CDV nozzle configurations solved on clustered curvilinear grids; gives a concrete clustering recipe (exponential stretching scaled by local radius) for Option B | KEEP as feasibility anchor |
| 7 | source-term FV on orthogonal grids, torus cells, upwinded cylindrical source | Bernard-Champmartin et al., Comput. & Fluids 83:170 (2013) (citation 8) | validates the repo's explicit-source rectilinear treatment as mainstream; notes upwinding requirements at the axis | SUPPORTS status quo |
| 8 | NASA bell-contour practice: SP-8120 design monograph; theta_n/theta_e tables | citations 9, 10 | the analytic meridians Option A's generator should emit; eps ranges and gamma=1.2 curve family | KEEP as contour source class |
| 9 | NASA structured-solver engine/nozzle validation targets | Wind-US PAW conical-nozzle results, NPR 1.4-7.0 Cd/Cv (citation 11); three-stream plug-nozzle Euler/quasi-1D validation (citation 12); SSME reacting nozzle on body-fitted coords (citation 13) | the integrated engine case eventually wants Cd/Cv-style wall quantities; shows structured multi-zone axi grids at 1e-4-inch wall spacing are the practice level | KEEP as fidelity target class |

## Findings carried forward (stop-line compliant)

- The `dxs` audit is the one concrete prerequisite nobody has scoped; it is a
  Rust-only index-generic change inside two files. No kernel-internal surgery
  is required by any surviving option.
- The curvilinear lane's species refusal is a two-site `unreachable!` plus
  closure threading, not an architectural wall.
- AMR cannot substitute for throat refinement today (planar only).
- The wall-bracket legs must keep running under any geometry option; they are
  the committed-gate surface (`cases/engine-wall-bracket/`) and share the
  polygon body definition.