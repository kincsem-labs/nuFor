# engine-integrated

The integrated engine case. Injector, chamber, converging section, throat,
Rao bell, one settle-qualified march, committed record, gated. This is the
dependency-graph terminal node of cases/engine-roadmap-gaps/30-sequencing.md
(P5). Zero solver edits. The settle detector (#53) runs in decision mode
for the first time here.

## What the case is

A Rao parabolic bell (eps=4, 80% bell) on the clustered wall grid from the
P4 pilot, cut-cell wall representation, nine-species Li2004 H2/O2
chemistry, reservoir inflow, subsonic outflow, slip walls. The physics,
initial condition and boundary pattern follow cases/chamber-throat; the
contour and grid follow cases/engine-clustered-pilot; the settle keys are
the default-off `[time]` keys #53 added, switched on.

## Run it

```
nufor run cases/engine-integrated/case.toml
```

The march stops when the detector's window qualifies. It fires at step 52
(window 12, warm-up 40, tolerance 2.0 sigma), decision mode, ~10 s wall.
max_steps=1200 is 23x the fire step, so the cap cannot stop the run first.

## Gate it

```
python3 cases/engine-integrated/gates.py
```

Nine checks, all re-derived from the committed receipts with the solver's
own stationarity rule ported on the standard library: the detector fired,
the window qualifies, the re-derived fire step equals the recorded one,
throat area holds near analytic, chamber subsonic, exit supersonic, settled
mass flow steady chamber-to-exit, pressures ordered. Negative control: a
ramp-tampered series fails with exit 1.

## Receipts

| file | what it is |
|---|---|
| receipts/history.csv | per-step sonic mass flow, 52 rows |
| receipts/profile.csv | settled column states, area/mach/mdot/p/T |
| receipts/settled.json | settled-state summary the gate reads |
| receipts/STDOUT.txt | the march's verdict line, verbatim |
| receipts/SEED_SCAN.md | P4 seed contradiction, resolved by measurement |
| receipts/SOURCES.md5 | md5 manifest of everything committed |
| receipts/integrated-final.nuf2 | restart binary, gitignored, md5 in PROVENANCE |

## Provenance

PROVENANCE.md carries the method chain, the measured-vs-projected split,
the eps domain sizing, the seed resolution and the honest negatives. The
docs page is docs/numerics/2d/engine-integrated.md.