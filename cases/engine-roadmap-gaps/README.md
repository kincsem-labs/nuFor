---
title: Roadmap gaps toward one integrated verified engine case - scoping study
---

Research/design artifact only. NO code, NO gates, NO benchmarks produced here.
Base: origin/main e2363ee258ca (2026-12-19; PR #46 chemistry bands landed
mid-study - every ref was re-verified after fast-forwarding onto it). Author:
iguazu-ksl[bot], worker on the rung-12 gap study; not an owner of either lane
scoped here (engine-cut MPI lane and chem-design study are trawler's), so
every claim carries file:line receipts rather than authority.

Two gaps stand between today's capability and ONE INTEGRATED VERIFIED ENGINE
CASE: (1) curvilinear axisymmetric support for real bell contours, and (2)
multi-rank settle detection for long engine marches. This directory scopes
both with parity-risk analysis against the byte-reproduction gates.

Reading order:

| file | contents |
|---|---|
| `10-gap1-curvilinear-axiym.md` | what axiym geometry support covers today; per-option mechanism / 1/r treatment / parity risk / complexity / failure modes; killed options with reasons |
| `20-gap2-engine-settle.md` | operational definition of "settled"; production-practice survey; surviving candidates S-A/S-C with parity strategy; kills documented; interaction with #46 and the #33 baseline |
| `30-sequencing.md` | dependency graph onto #45/#46 outcomes and the recommended build order |
| `citations.md` | full reference list with URLs; in-repo anchor index |

Headline findings:

1. GAP 1's premise needed correction first: the engine lane ALREADY marches a
   converging-diverging contour - chamber-throat carries a 112-vertex
   polygon whose throat/bell points feed `SolidPolygon::signed_distance`
   (`body.rs:332`) into the exact-SDF cut dissection (`NSUB=16`,
   `cutcell_axi_geom.rs:45`). The real deltas are contour SOURCE fidelity
   (analytic Rao/bell meridians vs hand-sampled verts), expansion ratio and
   domain scale, wall-normal clustering control, and wall-condition surface
   preservation. Minimum viable option A rides the existing lane with clustered
   non-uniform grids; its ONE scoped prerequisite is a uniform-width audit
   finding: cut volumes/hardcode `g.dx` constants where dt scaling already
   goes per-cell (`cutcell_combustion.rs:653,730,1436` vs `:178,187,495,502`;
   zero `dxs/dys` refs in `cutcell_axi_geom.rs`). Fix is bit-neutral on
   uniform grids, so all gates absorb it unchanged.
2. Full non-orthogonal metric-tensor FV (option C) is KILLED IN WRITING for
   the engine class: static bodies, single-valued meridians, and an in-tree
   closed-polygon radial source identity that is already exact for curved
   quads (`curvilinear.rs:583-608`). Piecewise-conical cells (D) are dominated
   by the existing exact-SDF representation. Later-phase option B generalizes
   the O-grid past sphere-cone into combustion closures (two-site
   `unreachable!` plus closure threading), needing its OWN new gate family -
   the diagnosis explicitly lists curvilinear axiym as uncovered.
3. GAP 2's structural gift: engine-lane state is FULLY REPLICATED and the
   post-#46 induction contract still ends with "the dt probe and the stop
   decision included reading replicated full state ... every rank marches the
   same number of steps" (`cutcell_combustion_mpi.rs:100-106`). A settle
   detector reading merged state only therefore needs ZERO new collective and
   cannot break determinism or step-count induction by construction. Production
   pattern (residual floor + coefficient Cauchy conjunction, warm-up delay,
   window stationarity - SU2/OpenFOAM surveys) maps onto machinery nuFor
   already owns (`convergence.rs` streaks + bracket `stationarity.py`
   drift/noise/slope criterion): the delta is integration, not invention.
4. Settle economics are honest about the baseline: until #46's decomposition
   is bench-verified on this box (#33 measured 0.59x np=2 / 0.30x np=4,
   chemistry 78-85% share), a settle detector removes WASTED STEPS only - it
   cannot fix negative per-step scaling. Its value compounds exactly when
   #46 lands (cheaper steps x shorter march). Bench comparability rule:
   detector OFF during fixed-step #33-protocol reruns.
5. Recommended sequence (details in `30-sequencing.md`): ship the offline
   settle verdict first (S-C, python-only, establishes yardstick language on
   committed records), then the width-audit refactor + clustered-contour
   Option A pilot, then in-loop S-A default-off with a new settle-on
   cross-np test, deferring Option B until a commission wants mapped-grid
   bells. Every step keeps the byte gate untouched; no gate-contract
   versioning is required anywhere in this plan.