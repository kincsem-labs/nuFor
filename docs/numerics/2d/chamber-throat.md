---
title: Chamber to throat
---

Axiym combustion verification: injector → converging → throat → bell → exit p_back. Throat must choke at eqilibrium state.

```mermaid
flowchart LR
  tank["reservoir 12 MPa"] --> inj["injector 7.0146e-4 m2"]
  inj --> chamber["chamber 7 MPa, 3689 K"]
  chamber --> conv["converging section"]
  conv --> throat["throat 1.3338e-3 m2 on the contour, mach 1"]
  throat --> bell["bell"]
  bell --> exit["exit, flux mach 1.6769"]
  exit -. back pressure 542900 Pa .-> outlet
```

## The case

`case.toml`: 110×40 (0.165×0.1 m), R=0.1→0.0206@x=0.14925. euler_axi, combustion eos, li2004-h2 (9sp), chem on; chamber 7 MPa/3676.53 K; reservoir 12 MPa/6.191 kg/m³ → 7.0146e-4 m² injector; p_back=542900 Pa; 4223 steps, HLLC+MUSCL, CFL 0.3, 4 threads.

Injector sized vs GRID throat (staircase plateau 9 cells, 5.8% < contour): contour-sized feed over-drives 4%, throat never settles. Seed built on grid's per-col area → uniform flux from step 1; contour-built seed → 1-col sonic point on 9-col mesh, mass flux ±23%, never settles.

## The settled state

Sonic point ≠ narrowest col: 9-cell plateau, sonic at upstream edge, p falls across. Narrowest-col measurement reads 3.3% low (old 11% CEA gap claim). Sonic located via FLUX mach (mass-weighted, monotone, 1 crossing, interpolated). Mixed-mach swings 0.53-1.09 across throat cols → unreliable. All numbers = flux mach, mean±spread over last 8:

| quantity | measured | band | CEA equilibrium | gap |
| --- | --- | --- | --- | --- |
| sonic pressure | 3.7483 MPa | 0.0256 MPa | 4.0535 MPa | -7.5 percent |
| sonic temperature | 3488.2903 K | 6.4 K | 3501.98 K | -0.4 percent |
| throat mass flow | 3.7896 kg/s | 0.0254 kg/s | 3.80 kg/s | -0.3 percent |
| chamber pressure | 7.0673 MPa | 0.0061 MPa | 7.0 MPa | +1.0 percent |
| chamber temperature | 3688.6 K | 2.0 K | 3676.53 K | +0.3 percent |
| exit flux mach | 1.6769 | | 1 | |

![the throat chokes and the flows balance](chamber-throat-settling.png)

![the duct's axial state](chamber-throat-profile.png)

## What the gap is made of

Inlet gas frozen (H2O/OH/O2 hold across converging; adiabatic). NASA-7 props: M̄=18.559, R=448, cp=3262 @3688.6 K, γ=1.159. Frozen isentrope from chamber stag → p_sonic 4.0422 MPa (0.28% off CEA 4.0535). Gas/chem/ref all excluded:

| reference | throat pressure |
| --- | --- |
| the marched gas's own isentrope | 4.0422 MPa |
| cea's equilibrium throat | 4.0535 MPa |
| the march | 3.7483 MPa |

Left = march itself. Audit from last subsonic station (x=135.8 mm, M=0.61): −9% vs own thermo, growing inward (`isentrope.csv`): −2.8% @137.25, −5.9 @140.25, −10.4 @141.75, −11.6 @147.75 mm. Not physical (chem done, wall adiabatic). = numerical dissipation (M 0.6→1 across 13 cols + sudden area step near 141 mm).

![the marched pressure against the gas's own isentrope](chamber-throat-isentrope-loss.png)

p_throat low ≠ late chem / wrong closure. Low because marched GEOMETRY wrong; cure = geometry, not gas.

## Why the wall's representation is the loss

Wall = polygon → staircase (fluid iff centre outside body). Neck r=20.605 mm, rows 2.5 mm, boundary 20.000. Staircase area 1.2566e-3 vs contour 1.3338e-3 (−5.79%); flow pays in p₀ (stag decay 1.0018→0.955). Same shortfall on 165×60/220×80 (neck divides identically). Grid-wall alignment matters (scans: 0.13% by luck, one +2.2%) — trap: phase-dependent result. Area steps: max col-jump 26.6% stair vs 11.8/8.9/6.5% cut-cell (falls w/ refinement).

Axial refine (radial fixed) ≈ no gain; 2× radial → 2-4 pts recovery. Fingerprint → fix direction (`resolution.csv`):

| grid | radial spacing | sonic pressure | isentrope | deficit |
| --- | --- | --- | --- | --- |
| 110x40 | 2.50 mm | 3.7483 MPa | 4.0422 MPa | -7.27 percent |
| 220x40 | 2.50 mm | 3.7275 MPa | 4.0310 MPa | -7.60 percent |
| 165x60 | 1.67 mm | 3.7972 MPa | 4.0364 MPa | -5.93 percent |
| 110x80 | 1.25 mm | 3.8189 MPa | 4.0253 MPa | -5.14 percent |

Pairs: same radial ≠ only 0.33 pts (110v220×40); same axial ≠ 2.13 pts (110×40 v 110×80). Old table (3.7110/3.7745/3.8397) WITHDRAWN (mixed-Mach artifact). CFL 0.15 → 3.6839 (worse; ≠ time error). Contour seed → −0.1% shift (march relaxes to discretised geom; inception washes).

![the resolution sweep: the deficit follows radial spacing, not axial refinement](chamber-throat-resolution.png)

## Cutting the cells instead of stepping them

Machinery existed: SDF-cut cell → fluid vol frac + face apertures; flux×aperture / vol = no whole-row quantum. Added to reacting axi lane. Share flux/recon/limiter/HLLC w/ staircase; differ only geometry. Species aperture-weighted (same wall rule as momentum).

Geometry correct, bounded not trending (ray integral through contour):

| grid | staircase area | cut-cell area | vs contour |
| --- | --- | --- | --- |
| 110x40 | 1.256637e-3 m2 | 1.336404e-3 m2 | +0.19 percent |
| 165x60 | 1.256637e-3 m2 | 1.336404e-3 m2 | +0.19 percent |
| 220x80 | 1.256637e-3 m2 | 1.336404e-3 m2 | +0.19 percent |

Staircase −5.79% every grid; cut identical 14 digits (wall inside cell, not on boundary). Independent Python repros both (measure property, not cached). +0.19% bias = ray crosses curved wall vs follows it.

Cut march survives full horizon (step 4582, ρ_min 0.53, T 2980-3710 K, p_max 7.04 MPa, no floors); state redistribution over ring-grown hoods (PG march scheme). `wall_representation = "cut"` selects; staircase numbers unchanged.

## The gate

Gate: `chamber_throat_thermo.rs` (walks gas isentrope, checks record); `gates.py` (contracts + page-vs-record). CI runs both; 30-min march gate local:

```bash
cargo test -p nufor-cli --test chamber_throat_thermo
cd cases/chamber-throat && python3 gates.py
cargo test -p nufor-cli --test chamber_throat_gate --release -- --ignored --nocapture
```

| contract | tolerance | measured |
| --- | --- | --- |
| the throat chokes | the flux mach crosses 1 | it does |
| the sonic temperature | within 5 percent of CEA | -0.39 percent |
| the sonic pressure | within 12 percent of CEA | -7.53 percent |
| the mass flow is conserved | within 8 percent | -0.28 percent |
| the chamber runs subsonic | mach below 0.1 | 0.0022 |
| the exit runs supersonic | flux mach above 1 | 1.677 |
| the gas agrees with CEA | within 1 percent | 0.28 percent |
| the march agrees with its gas | within 10 percent | -7.27 percent |
| the deficit shrinks radially | a finer radial spacing improves it | it does |
| the reference does not drift | the gas stays within 1 percent of CEA on every level | 0.93 percent |

![contract margins against tolerance](chamber-throat-contracts.png)

<!-- receipt: cases/chamber-throat/settled/settled.json + thermo_result.csv -->

Key contracts: gas-vs-CEA (closure change can't redefine measurement); march-vs-gas (bounds march error); deficit-shrinks-radially (holds picture). Sonic col at choke point (geometric col beside → gap visible).

## Running it

```bash
nufor run cases/chamber-throat/case.toml
python3 cases/chamber-throat/distill.py <run-dir>     # -> settled/{history,profile,stations,thermo_inputs}.csv
python3 cases/chamber-throat/figures.py cases/chamber-throat/settled docs/numerics/2d
python3 cases/chamber-throat/resolution.py --write \
  cases/chamber-throat/settled/resolution.csv <record dirs>   # cross-grid summary
```

Rust audit adds `thermo_result.csv`/`isentrope.csv`; walked field out of repo (gate rechecks if present locally). Resolution studies write outside case dir (can't overwrite record).

## Picking the mechanism

```toml
[physics]
eos = "combustion"
chemistry = "on"
mechanism = "li2004-h2"   # or "gri30"; gri30 without combustion eos is a config error
```

Lane width = mechanism species count (not file-fixed): composition/flux/inlet/snapshot all read that width (9 on li2004, 53 on CH4). `cases/chamber-throat-gri30`: same duct, stoich CH4-air; H2O+CO2 form; `recorded-run.json`.

## More than one core

Chem substep shards cells (disjoint windows per species row): split changes position, not arithmetic. 40-step hashes identical @ 1/4/8T, match pre-migration (`bit-identity.json`):

| threads | wall seconds |
| --- | --- |
| 1 | 49.7 |
| 4 | 19.5 |
| 8 | 16.9 |

4T = 2.5×, 8T = 2.9× (margin narrows: slowest-sibling waits).

## What is not settled

Open: converging-section loss (7% from staircase = wall REPRESENTATION, not fineness). Cut cells answer; contract 8 verifies. Quantization (1.2566e-3 across 55×20..220×80, neck same frac row) removed by cut. Reacting noise: stiff finite-rate → p_sonic ±0.7% settled; gate bands cover (don't pretend away).