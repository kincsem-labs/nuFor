---
title: Roadmap
---

Each milestone is a validated solver capability with its analytic gates,
landing when its gates pass. Focus is 2D.planar and axisymmetric. No dates.

Every quantitative value lives in the [claim register](research/claim-register.md)
and the research pages; this file tracks sequence, not numbers.

## Where we are

Shipped and gated:

- 1D/2D Euler, viscous Navier-Stokes, Spalart-Allmaras RANS (HLLC, MUSCL,
  two-stage Heun, local time stepping, threading);
- axisymmetric annular solver with O-grid and curvilinear marches;
- equilibrium air (CEA table + TGAS1 face fits); Park two-temperature
  nonequilibrium with Millikan-White relaxation; five-species Park chemistry;
  GRI-Mech 3.0 combustion matching Cantera (zero-dim parcel and spatial field);
- catalytic walls with accommodation coefficient and an explicit continuum cutoff;
- cut cells with the supersonic wall pump fixed;
- three-level AMR with hysteretic regridding consumed by the march loop;
- unstructured 2D triangles with second order and viscous duals;
- MPI Fortran core at bit parity with serial np=1..5 across euler, viscous, SA,
  species, combustion lanes and cut-cell bodies;
- Fay-Riddell stagnation-heating gate making wall heat flux citable;
  Bird-Knudsen continuum probes; CDV nozzle cold flow in three
  pressure-ratio regimes;
- the axisymmetric engine lane (nine-species H2/O2, injector, chamber, throat,
  bell, thrust statement, five-leg wall bracket); tank-feed coupling; case
  console with live frames and schlieren; restart chaining; VTK/CSV/HDF5 export.

Performance: static body classification cached, closure passes threaded; the
large anchor mesh runs several times faster than the serial march (wall-clock
receipts in [[performance/optimization-ledger|the optimization ledger]]).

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

| # | rung | status | evidence home |
|---|---|---|---|
| 1 | masked bodies (analytic, polygon, signed-distance, sphere-cone) | done | cylinder bow shock, trade-study geometry |
| 2 | axisymmetric solver | done | Ambrosio-Wortman standoff; capsule Cp vs modified-Newtonian |
| 3 | equilibrium air | done | four-station sweep, anchor at the large grid |
| 4 | Park 2T nonequilibrium | done | Landau-Teller decay box, energy conservation, M20 nitrogen cylinder |
| 5 | Fay-Riddell heating gate | done | conductor band vs CEA-transport closed form ([[research/claim-register|register]]) |
| 6 | continuum-validity probe | done | gradient-length Kn logged every run; breakdown cells named |
| 6a | CDV nozzle cold flow | done | exit p, choked mass flux, shock position gated |
| 7 | species continuity (Park 5) | done | equilibrium constants, exchange cycle, nulled sources, M20 anchor |
| 8 | catalytic walls | closed by cutoff | peak withheld; wall flow out of continuum, amplification reported as sensitivity shape |
| 8a | combustion (H2/O2 + GRI-Mech 3.0) | done | parcel matches Cantera reactor; net rates match; thrust statement posted |
| 8b | engine wall conditions | closed | five gated legs; adiabatic leg exchanges zero; film booking exact |
| 9 | AMR | closed | cell-saving, Sod/mass/end-state gates, hysteresis churn cut, regrid drift small |
| 10 | unstructured triangles | closed | star plateau near analytic; viscous duals conservative; curved validation |
| 11 | cut cells | closed | wall-pump ratio fixed to exactly 1.0 at every Mach; M22 capsule stagnation ratio down to ~1.3 from ~2 |
| 12 | MPI Fortran core | phases 1-3 landed | see phase notes below |

Phase notes for rung 12, as bullets:

- bitwise parity required pinning `-ffp-contract=off` and seeding closures in calm regimes;
- carrying the SA turbulence plane in restart was load-bearing (rank-seam drift without it);
- the launcher probe originally tested rank count instead of launcher presence, silently mixing Rust and Fortran lanes in comparisons;
- the combustion-lane mx discrepancy at the Sod column is reconstruction across the discontinuity itself, documented rather than fitted away.

Receipt paths for every rung number live in [[research/claim-register|the claim register]].

## What we deliberately do not borrow

- MHD. No magnetic interaction in the aeroshell trajectory.
- DSMC / hybrid CFD-DSMC. Below 43 km the flow is continuum by orders of Knudsen.
- Ionized-air species and electron modes. Ionization negligible below ~9.5 km/s here.
- k-epsilon/SST. SA exists; the entry regime does not need a model zoo.
- The OpenFOAM framework itself. Build/runtime dependency from another era; nuFor stays self-contained.

## Open research items

Worked when they block a milestone, not on a schedule:

- **Near-wall u+ odd-even checkerboard.** Identified artifact, gated fix now
  landed. Mechanism: a self-sustaining parity-selective discrete mode of the
  collocated centered scheme in the log layer, resonantly forced by its own
  production sampling; reconstruction, limiters, diffusion stability, and wall
  treatment excluded by measurement. Diagnosis, repro, and before/after table:
  [[research/uplus-checkerboard|the research note]]. The commissioned bar is
  met: the opt-in even-odd production-shear filter
  (`[physics.turbulence] sa_production_filter = "even_odd"`, default off,
  bit-exact against every prior march when off) suppresses the saturated band
  roughly tenfold on the canonical plate scenario. Serial-rust lane only; mpi
  refused loudly on non-default. The experimental cross-check
  ([[research/uplus-checkerboard|note]], frozen receipts under
  `cases/uplus-validation/`) shows the unfiltered downstream profile physically
  inadmissible at t = 6 while the filtered arm holds admissible columns at all
  three stations; absolute cf level stays open pending a higher-Re march or a
  low-Re turbulent reference set. Filter mechanics themselves:
  [[numerics/2d/sa-model|the SA model page]].
- **Engine cycle and turbomachinery.** Absent from the engine lane by choice.

Closed since last revision: feed-system tanks (`physics.tank_feed`, gated
against an independent replay of the discharge law). Near-wall attribution
withdrawals and corrections are logged in the claim register.

## Case workflow

1. **Mesh in.** STL watertight body or analytic body, inside a control volume sized in the case file.
2. **Set the flow.** Mark inflow/outflow/wall faces, set state. Everything is a case.toml save file.
3. **Run.** Server-side march with checkpoints; UI shows live frames.
4. **See results.** Field views, surface tables, integrated forces. Streamlines/particles are a later nicety.
5. **Keep it.** Save case plus results; export any view as PNG or PDF.

## Aeroshell work

Four-station sweep at alpha 22.5, validated on the station grids; figures and
full tables on [[research/results|the station sweep page]], per-station values
in [[research/claim-register|the register]]. Defensible posture: Newtonian
numbers stay the design basis; the CFD sweep is the confirmatory run with a
limitations paragraph. Wall heat flux is citable output since the Fay-Riddell
gate; quasi-steady band mean sits between the planar closed form's value and
the swept envelope (both registered).

## Rocket engine CFD

Cold flow came first (CDV nozzle, above). Behind it sits the axisymmetric
combustion lane: nine-species H2/O2 closure over CEA anchors, injector,
burned-gas chamber, converging section, throat, bell. The settled contracts
are gated in the case directory and their current values live in
[[research/claim-register|the claim register]]; this page carries none of them.

The marched throat misses CEA by a few percent, and the cause was wall
representation, not grid fineness: the staircase quantises the throat radius
to whole radial rows, while a cut-cell march reading the signed-distance
contour holds the area tightly at every level (staircase-vs-cut contrast and
residual error decomposition on [[numerics/2d/chamber-throat|the chamber page]]).
Thrust posts from the settled profile.

Gates run in CI: a rust audit recomputes the frozen isentrope from the crate's
thermochemistry and checks the committed record; the case gate holds the
contracts above and checks the page publishes them. Closure gates (flame
temperature, adiabatic round trip, chamber sound speed) run there too.

## See also

- [[architecture|Architecture]]
- [[verification/index|Verification]]
- [[verification/regression-suite|Regression suite]]
- [[numerics/foundations/equilibrium-air|Equilibrium air]]
