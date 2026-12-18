---
title: Roadmap
---

Each milestone is a validated solver capability with its analytic gates,
landing when its gates pass. Focus is 2D.planar and axisymmetric. No dates.

Every quantitative value lives in the [claim register](research/claim-register.md)
and the research pages; this file tracks sequence, not numbers.

## Where we are

Shipped and gated. 1D/2D Euler, viscous Navier-Stokes, Spalart-Allmaras RANS
(HLLC, MUSCL, two-stage Heun, local time stepping, threading); axisymmetric
annular solver with O-grid and curvilinear marches; equilibrium air (CEA
table + TGAS1 face fits); Park two-temperature nonequilibrium with
Millikan-White relaxation; five-species Park chemistry; GRI-Mech 3.0
combustion matching Cantera (zero-dim parcel and spatial field); catalytic
walls with accommodation coefficient and an explicit continuum cutoff; cut
cells with the supersonic wall pump fixed; three-level AMR with hysteretic
regridding consumed by the march loop; unstructured 2D triangles with second
order and viscous duals; MPI Fortran core at bit parity with serial np=1..5
for euler, viscous, SA, species, combustion lanes and cut-cell bodies; Fay-Riddell
stagnation-heating gate making wall heat flux citable; Bird-Knudsen
continuum probes; CDV nozzle cold flow in three pressure-ratio regimes; the
axisymmetric engine lane (nine-species H2/O2, injector, chamber, throat,
bell, thrust statement, five-leg wall bracket); tank-feed coupling; case
console with live frames and schlieren; restart chaining; VTK/CSV/HDF5
export.

Performance. Static body classification cached, closure passes threaded;
the 1280x640 anchor runs ~8x faster than the serial march (3.96 h for
11,549 steps on desktop).

## The ladder

```mermaid
flowchart LR
    A["1D Euler"] --> B["2D Euler<br/>viscous, SA RANS"]
    B --> C["MPI Fortran<br/>core (F1-F3)"]
    A --> D["masked bodies"]
    D --> E["axisymmetric<br/>solver"]
    E --> F["equilibrium air<br/>CEA + TGAS1"]
    F --> G["Park 2T<br/>nonequilibrium"]
    F --> H["Fay-Riddell<br/>heating gate"]
    H --> I["species continuity<br/>(Park 5)"]

    I --> K["catalytic walls<br/>AMR, unstructured"]
    I --> J["engine lane<br/>chamber + nozzle"]
    G --> I
    E --> H
```

| # | rung | status | evidence |
|---|---|---|---|
| 1 | masked bodies (analytic, polygon, signed-distance, sphere-cone) | done | cylinder bow shock, trade-study geometry |
| 2 | axisymmetric solver | done | Ambrosio-Wortman standoff; capsule Cp vs modified-Newtonian |
| 3 | equilibrium air | done | four-station sweep at 320x176, anchor at 1280x640 |
| 4 | Park 2T nonequilibrium | done | Landau-Teller decay box, energy conservation, M20 nitrogen cylinder |
| 5 | Fay-Riddell heating gate | done | conductor converges to 10.7-11.2 W/cm2; within 5% of CEA-transport closed form |
| 6 | continuum-validity probe | done | gradient-length Kn logged every run; breakdown cells named |
| 6a | CDV nozzle cold flow | done | exit p to 1.8%, choked mass flux to 0.07%, shock position captured |
| 7 | species continuity (Park 5) | done | equilibrium constants, exchange cycle, nulled sources, M20 anchor |
| 8 | catalytic walls | closed by cutoff | peak withheld. Wall flow is out of continuum (Kn peaks 937); amplification 1.31 reported as sensitivity shape |
| 8a | combustion (H2/O2 + GRI-Mech 3.0) | done | parcel matches Cantera reactor to 0.0001 K; 53-species net rates match; thrust Cf 1.102 posted |
| 8b | engine wall conditions | closed | five gated legs; adiabatic leg exchanges zero; film booking exact to 1e-15; two settlement cautions recorded |
| 9 | AMR | closed | 3.4x cell saving; Sod/mass/end-state gates; hysteresis cuts churn 4482->2579; regrid drift 0.0023 |
| 10 | unstructured triangles | closed | star plateau 0.414 vs 0.426 analytic; viscous duals conservative; quarter-annulus curved validation |
| 11 | cut cells | closed | wall-pump ratio fixed to exactly 1.0 at every Mach; M22 capsule stagnation ratio 1.32 vs ~2 before |
| 12 | MPI Fortran core | phases 1-3 landed | bit parity at np=1..5 across lanes including the windowed-slab cut-cell lane (#24); restart reproduces uninterrupted march exactly; perfect-gas, 2T, Park-5, combustion all MPI-native; axisymmetric engine runs fall back loudly to rank 0 instead of duplicating the march (#25) |

Phase notes for rung 12 worth keeping. Bitwise parity required pinning
`-ffp-contract=off` and seeding closures in calm regimes; carrying the SA
turbulence plane in restart was load-bearing (rank-seam drift of 1.4e-2
without it); the launcher probe originally tested rank count instead of
launcher presence, silently mixing Rust and Fortran lanes in comparisons.
The combustion-lane mx discrepancy of 4.05 at the Sod column is reconstruction
across the discontinuity itself, documented rather than fitted away.

## What we deliberately do not borrow

- MHD.no magnetic interaction in the aeroshell trajectory.
- DSMC / hybrid CFD-DSMC.below 43 km the flow is continuum by orders of Knudsen.
- Ionized-air species and electron modes. Ionization negligible below ~9.5 km/s here.
- k-epsilon/SST. SA exists; the entry regime does not need a model zoo.
- The OpenFOAM framework itself. Build/runtime dependency from another era; nuFor stays self-contained.

## Open research items

Worked when they block a milestone, not on a schedule:

- Near-wall u+ odd-even checkerboard from the grid-convergence study (quantified
  by the `uplus_metric` second-difference score) — identified artifact, gated
  fix now landed: a self-sustaining parity-selective discrete mode of the
  collocated centered scheme in the log layer, resonantly forced by its own
  production sampling; reconstruction, limiters, diffusion stability, and wall
  treatment excluded by measurement. Diagnosis, repro, and before/after table
  in `docs/research/uplus-checkerboard.md`. Commissioned 2026-12-17 as a gated
  fix behind a default-off case option, accepted on measured `uplus_metric`
  gain plus zero gate regressions; that bar is met — the opt-in even-odd
  production-shear filter (`[physics.turbulence] sa_production_filter =
  "even_odd"`, default off, bit-exact against every prior march when off)
  suppresses the saturated band ~10x on the canonical plate scenario; see
  [[numerics/2d/sa-model|the sa model page]]. Serial-rust lane only, mpi
  refused loudly on non-default. Experimental cross-check (analysis-only,
  frozen receipts in `cases/uplus-validation/`): at t = 6 the unfiltered
  downstream profile is physically inadmissible (30% u overshoot, negative
  momentum thickness), while the filtered arm holds admissible columns at all
  three stations and clusters 11-22% above ITTC-57; filtering therefore moves
  cf out of artifact-driven scatter rather than toward a proved experiment —
  no staged reference reaches this Re_theta band as fully turbulent ZPG, so
  absolute level stays open pending a higher-Re march or a low-Re turbulent
  reference set. See the research note's cross-check section and claim
  register.
- Engine cycle and turbomachinery. Absent from the engine lane by choice.

Closed since last revision. Feed-system tanks (`physics.tank_feed`, gated
against an independent replay of the discharge law). Near-wall attribution
withdrawals and corrections are logged in the claim register.

## Case workflow

1. **Mesh in.** STL watertight body or analytic body, inside a control volume sized in the case file.
2. **Set the flow.** Mark inflow/outflow/wall faces, set state. Everything is a case.toml save file.
3. **Run.** Server-side march with checkpoints; UI shows live frames.
4. **See results.** Field views, surface tables, integrated forces. Streamlines/particles are a later nicety.
5. **Keep it.** Save case plus results; export any view as PNG or PDF.

## Aeroshell work

Four-station sweep at alpha 22.5, validated at 320x176. L/D 0.318-0.341,
flat within 7% across altitudes; peak shock-layer temperatures 5.1-14.7 kK;
peak pressures to 1.09 MPa read off the rebuilt CEA grid. Wall heat flux is
citable output since the Fay-Riddell gate. Quasi-steady band mean 10.9,
spread 7.4-14.0 W/cm2 against the planar closed form's 8.5. Defensible
posture. Newtonian numbers stay the design basis; the CFD sweep is the
confirmatory run with a limitations paragraph. Figures and full tables on
[[research/results|the station sweep page]].

## Rocket engine CFD

Cold flow came first (CDV nozzle, above). Behind it sits the axisymmetric
combustion lane. Nine-species H2/O2 closure over CEA anchors, injector,
burned-gas chamber, converging section, throat, bell. Settled contracts:

| contract | tolerance | measured |
| --- | --- | --- |
| the throat chokes | flux mach crosses 1 | it does |
| sonic temperature | within 5% of CEA | -0.39% |
| sonic pressure | within 12% of CEA | -7.53% |
| mass flow conserved | within 8% | -0.28% |
| chamber subsonic | mach below 0.1 | 0.0022 |
| exit supersonic | flux mach above 1 | 1.677 |
| gas agrees with CEA | within 1% | 0.28% |
| march agrees with its gas | within 10% | -7.27% |
| deficit shrinks radially | finer spacing improves it | it does |
| reference does not drift | gas within 1% of CEA per level | 0.93% |

The marched throat misses CEA by ~7%, and the cause was wall representation,
not grid fineness. The staircase quantises the throat radius to whole radial
rows (-5.79% area on three grids alike), while a cut-cell march reading the
signed-distance contour holds the area to +/-0.2% at every level. Residual
pressure error on the shipped mesh is discretisation, not the wall rule.
Thrust posts from the settled profile. 9791 N at Cf 1.102, Isp 264 s.

Gates run in CI.a rust audit recomputes the frozen isentrope from the
crate's thermochemistry and checks the committed record; the case gate holds
the contracts above and checks the page publishes them. Closure gates
(70-bar flame temperature, adiabatic round trip, chamber sound speed) run
there too.

## See also

- [[architecture|Architecture]]
- [[verification/index|Verification]]
- [[verification/regression-suite|Regression suite]]
- [[numerics/foundations/equilibrium-air|Equilibrium air]]