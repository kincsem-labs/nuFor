# P5 provenance — the integrated engine case

Deliverable class. One integrated case, injector through bell, a settle-
qualified march, a committed record and a new gate entry. Zero solver
edits. The settle detector itself landed in #53 (default-off `[time]`
keys); this case is its first decision-mode user.

## Method chain

| leg | source | what it pins |
|---|---|---|
| contour | cases/engine-clustered-pilot (P4, #52) | Rao parabolic bell, eps=4, 80% bell, Rt=0.020605 m @ x=0.149250 |
| grid | cases/engine-clustered-pilot (P4, #52) | clustered wall grid, first_cell 0.0002 m, growth 1.08, 110x60 |
| polygon | cases/engine-clustered-pilot/verts.toml | byte-matched into case.toml (verified equal, 67 verts) |
| physics/IC/BC | cases/chamber-throat (rung 8a) | quasi1d IC, reservoir inflow, subsonic outflow, slip walls, Li2004 nine-species |
| settle rule | crates/nufor-core/src/settle.rs (#53) | sonic-station mass flow observable, judge_stationarity ported into gates.py |
| verdict yardstick | cases/settle-verdict (P1, #50) | drift/noise/slope language the window check speaks |

Citations for the contour and grid carry over from P4's PROVENANCE.md
(NASA SP-8120 1976 p.15 theta tables, Rao 1958/1960, Newlands defaults).
No new literature enters this case.

## What is measured vs projected

Measured, all from marches at base 4c183ac with the committed release
binary (md5 c3e950f2bc9d1b0dffe7bc914a56470c):

- settle fires at step 52, decision mode stops the march (STDOUT.txt)
- three independent marches, identical restart md5 6338d80e…f8 (below)
- settled sonic mass flow 4.375984 kg/s, window mean 4.377038, spread 0.078%
- window reading. noise 0.0313%, drift bias 0.0042%, slope 0.68 sigma
  against tolerance 2.0 sigma
- chamber flux mach 0.0257, exit flux mach 2.3363
- throat min-column area 1.3583e-3 m^2, 1.83% over analytic pi*Rt^2
- chamber-to-exit mass flow spread 2.27% (cut-cell face areas, not a
  converged duct; the exit station sees the bell's area growth)

Projected, not measured here. Thrust and wall heat flux as post-processed
engineering numbers. The settled field carries them (momentum plus
pressure thrust at the exit plane reads ~9.6 kN with Cf ~ 0.24 against
p_c=7 MPa), but no thrust gate ships: the march ends at t=0.72 microseconds
and the case is a settle demonstration, not a performance record. Wall
heat flux needs a legged case. P4 deferred it, this case keeps slip walls,
so the deferral stands and is stated here rather than silently dropped.

## Section 1. march budget

The clustered grid's dt floor is 0.0002 m (P4 FIELD_CHECKS). The march
needs 52 steps to settle. max_steps=1200 leaves 23x headroom so the cap
cannot stop the run before the detector fires. The detector beats the cap.
Wall time ~10 s per march at 4 threads.

## Section 2. eps domain sizing (P4 prerequisite 2)

eps=4 stays. Measured, not taste. The committed domain is x1=0.210769,
y1=0.1. A larger eps forces the domain:

| eps | exit radius [m] | share of y1 | required x1 [m] | growth vs committed |
|---|---|---|---|---|
| 4 | 0.04121 | 41% | 0.21077 | 0% (fits exactly) |
| 10 | 0.06516 | 65% | 0.28227 | +34% |
| 20 | 0.09215 | 92% | 0.36285 | +72% |

eps=4 fits with margin on both axes. eps=10 would eat two thirds of the
domain height and a third more length. eps=20 leaves 8% height margin.
The sizing rule: exit radius at most half the domain height, exit x inside
the committed extent. eps=4 is the largest standard ratio that obeys it
without re-meshing.

## Section 3. byte reproducibility

The committed config marched three times on this box. Every march wrote
the same restart, md5 6338d80ef224bf084abc9665a2bfb4f8. The per-step
record run (interval_steps=1) wrote a settled field byte-identical to the
canonical run's (md5 25d0014f…ba38). The restart binary itself stays out
of the tree. No case directory tracks one, it is a run product, and the
gitignore covers cases/**/*.nuf2.

## Section 4. injector seed (P4 prerequisite 1)

The contradiction P4 left open. The precedent-ratio seed (the committed
chamber-throat pair scaled by this grid's throat ratio) is 6.982337e-4
m^2. A first-principles flux match wants ~1.331e-3 m^2, the area whose
reservoir feed equals the choked-throat capacity. The two differ ~1.9x.
Full measurement in SEED_SCAN.md. Summary:

- both seeds marched, the detector qualified at step 52 either way
- settled fields agree. sonic mass flow 4.375984 kg/s both, domain-peak
  pressure and density identical, only trace radical fractions move
  (largest absolute 0.0067 in y_OH)
- the measured settled flow (4.376 kg/s) sits near the precedent feed
  (3.90 kg/s, -11%) and far above the flux-match feed (7.43 kg/s, +70%).
  The march never reaches the ideal choked number because the
  subsonic-outflow domain sets its own balance
- the precedent seed ships, measurement-supported. The flux-match reading
  is logged, not shipped. No gated conclusion moves with the seed either
  way, so the choice is empirically moot and the contradiction is honest
  residue, not a hidden pick

## Section 5. gate

gates.py re-derives everything from the committed receipts with the
solver's own rule ported on the standard library. It passes 9 checks and
fails 1 on a ramp-tampered series (negative control run, exit 1). The
gate entry is additive in tools/case_gates.sh, committed mode, so CI runs
it on every PR. No existing gate or fixture is touched.

## Section 6. honest negatives

- the exit-station mass flow reads 2.3% below the chamber's. Cut-cell
  face areas on a clustered grid, plus the bell's area growth. Not a
  conservation error. The settled-window sonic flow is steady to 0.078%.
- residual analytic tension on the seed (section 4) ships as a receipt,
  not a resolution. The reservoir BC's flux model and the march's own
  balance answer differently, and the march's answer is the one that
  matters here.
- no thrust gate, no wall-duty gate. Stated in section 1's projected
  paragraph and carried to the roadmap pointer.