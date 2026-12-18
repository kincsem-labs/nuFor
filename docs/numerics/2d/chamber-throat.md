---
title: Chamber to throat
---

The axisymmetric combustion lane's verification case: burned gas behind an injector, converging section, throat, bell, exit back pressure. The throat must choke and land on the equilibrium throat state for the chamber.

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

`cases/chamber-throat/case.toml`: 110x40 grid over 0.165 x 0.1 m, chamber radius 0.1 m necking to 0.0206 m at x = 0.14925 m into a bell. `euler_axi`, `eos = "combustion"`, nine species on `li2004-h2`, chemistry on; chamber 7.0 MPa, 3676.53 K; reservoir 12.0 MPa, 6.191 kg/m3 through the 7.0146e-4 m2 injector; back pressure 542900 Pa; 0.0005 s in 4223 steps, hllc + muscl, cfl 0.3, four threads.

The injector area is sized against the GRID's throat, not the contour's. The grid throat is a staircase plateau nine cells wide whose area sits 5.8 percent under the contour's; a contour-sized feed over-drives it by four percent and the throat never settles.

The seed rides the grid too. Built on the grid's per-column flow area, mass flux is uniform from step one and the choked capacity is the grid's. A contour-built seed put a one-column-wide sonic point on a nine-column mesh; the marched mass flux wandered 23 percent along the duct and settling never fixed it.

## The settled state

On this mesh the sonic point is not the narrowest column. The throat is a nine-cell plateau, sound speed is reached at its upstream edge, and pressure keeps falling across the plateau. Measuring at the narrowest column reads 3.3 percent low, which is how this case once claimed an eleven percent gap to CEA.

The sonic point is found with the FLUX mach (mass-weighted, monotone through the throat, one crossing per run, interpolated between straddling columns). The mixed mach squares speeds and divides by reciprocals inside mixed cells; across neighbouring throat columns it swings 0.53, 0.32, 0.90, 1.09 and once selected a column past the throat. Every number here comes from the flux mach. Values are means over the last eight samples with their spread:

| quantity | measured | band | CEA equilibrium | gap |
| --- | --- | --- | --- | --- |
| sonic pressure | 3.7483 MPa | 0.0256 MPa | 4.0535 MPa | -7.5 percent |
| sonic temperature | 3488.2903 K | 6.4 K | 3501.98 K | -0.4 percent |
| throat mass flow | 3.7896 kg/s | 0.0254 kg/s | 3.80 kg/s | -0.3 percent |
| chamber pressure | 7.0673 MPa | 0.0061 MPa | 7.0 MPa | +1.0 percent |
| chamber temperature | 3688.6 K | 2.0 K | 3676.53 K | +0.3 percent |
| exit flux mach | 1.6769 | | 1 | |

Mass flow and temperature land on CEA almost exactly; pressure does not, and the next section says why.

![the throat chokes and the flows balance](chamber-throat-settling.png)

![the duct's axial state](chamber-throat-profile.png)

## What the gap is made of

The injector's gas is frozen by the duct inlet: mass-flux-weighted composition holds across the converging section (0.77 H2O, 0.11 OH, 0.07 O2), adiabatic wall. Gas properties come from the crate's nasa-7 polynomials: mean molar mass 18.559 g/mol, R 448.0 J/(kg K), cp 3262 J/(kg K) at 3688.6 K, gamma 1.159. Walking that gas's own frozen isentrope from chamber stagnation puts the sonic pressure at 4.0422 MPa, 0.28 percent from CEA's 4.0535. The gas, the chemistry, and the reference are all excluded:

| reference | throat pressure |
| --- | --- |
| the marched gas's own isentrope | 4.0422 MPa |
| cea's equilibrium throat | 4.0535 MPa |
| the march | 3.7483 MPa |

What is left is the march itself. Audited from the last subsonic station (x = 135.8 mm, flux mach 0.61), the section runs nine percent short of its own thermodynamics, and the shortage grows on the way in (`settled/isentrope.csv` carries the full curve): -2.8 percent at 137.25 mm, -5.9 at 140.25, -10.4 at 141.75, -11.6 at 147.75. Nothing physical takes the pressure out: chemistry finished, wall non-conducting, isentrope says it should still be there. It is numerical dissipation: mach 0.6 to 1 across thirteen columns and a sudden area step, mostly where the area steps into the plateau near 141 mm.

![the marched pressure against the gas's own isentrope](chamber-throat-isentrope-loss.png)

So the throat pressure is not low because chemistry is late or the closure is wrong. It is low because the geometry the flow marches on is wrong; the cure is geometry, not gas.

## Why the wall's representation is the loss

The wall is a polygon marched as a staircase (fluid cell iff centre outside the body). The throat is narrower than a grid row is tall: polygon neck at r = 20.605 mm, rows 2.5 mm thick, nearest boundary 20.000 mm. Staircase throat area 1.256637e-3 m2 vs contour 1.333814e-3, a 5.79 percent shortfall the flow pays in total pressure (stagnation decays 1.0018 to 0.955 across the throat). The same shortfall falls out on 165x60 and 220x80 because the neck divides identically; refinement does not fix it. Where the wall lands against the grid DOES matter (scans found grids within 0.13 percent of the contour by alignment luck, one 2.2 percent over), which is the trap: picking such a grid posts a number depending on wall phase, not physics. Area STEPS matter too: largest neighbouring-column jump 26.6 percent on the 110x40 staircase, 11.8 / 8.9 / 6.5 percent cut-cell on 110x40 / 165x60 / 220x80, so the step falls with refinement instead of being permanent.

Refining axially with radial spacing fixed buys almost nothing; doubling radial spacing buys two to four points of deficit. That fingerprint settled the fix direction (`settled/resolution.csv`):

| grid | radial spacing | sonic pressure | isentrope | deficit |
| --- | --- | --- | --- | --- |
| 110x40 | 2.50 mm | 3.7483 MPa | 4.0422 MPa | -7.27 percent |
| 220x40 | 2.50 mm | 3.7275 MPa | 4.0310 MPa | -7.60 percent |
| 165x60 | 1.67 mm | 3.7972 MPa | 4.0364 MPa | -5.93 percent |
| 110x80 | 1.25 mm | 3.8189 MPa | 4.0253 MPa | -5.14 percent |

Paired runs make the point: same radial spacing differs 0.33 points of deficit (110x40 vs 220x40); same axial spacing differs 2.13 points (110x40 vs 110x80). An earlier table reporting 3.7110/3.7745/3.8397 MPa is withdrawn: those came from the mixed-Mach detector. Halving CFL changes nothing (0.15 gives 3.6839 MPa, deficit widens to 8.68 percent: not time-integration error). Seeding from the contour's smooth areas instead of the annular ones moves the deficit 0.1 percent (-7.27 to -7.36): the march relaxes onto whatever geometry it discretises, so inception washes out.

![the resolution sweep: the deficit follows radial spacing, not axial refinement](chamber-throat-resolution.png)

## Cutting the cells instead of stepping them

The repo already carries the machinery: a cell cut against the body's signed distance function carries fluid volume fraction and per-face apertures; weighting face flux by aperture and dividing increments by fluid volume leaves no whole-row quantum. Adding it to the reacting axisymmetric lane was this section's work. Cut-cell and staircase marches share flux assembly, reconstruction, limiter and HLLC solve; they differ in geometry only. Species transport is aperture-weighted too, so composition obeys the same wall momentum does.

Geometry comes out right, bounded rather than trending (`cut` measure = ray integral through the contour):

| grid | staircase area | cut-cell area | vs contour |
| --- | --- | --- | --- |
| 110x40 | 1.256637e-3 m2 | 1.336404e-3 m2 | +0.19 percent |
| 165x60 | 1.256637e-3 m2 | 1.336404e-3 m2 | +0.19 percent |
| 220x80 | 1.256637e-3 m2 | 1.336404e-3 m2 | +0.19 percent |

The staircase misses by 5.79 percent on every grid; the cut-cell figure is the same fourteen digits on all three because the wall falls INSIDE a cell, not on its boundary. An independent Python computation of the same integral reproduces both figures, so this is a property of the measure, not a cached constant. The +0.19 percent bias is the ray integral crossing the curved wall instead of following it.

The cut-cell march survives the cut band to the full horizon (final_time at step 4582, density minimum 0.53 kg/m3, T band 2980-3710 K, peak p 7.04 MPa, no floored cells), using state redistribution over ring-grown neighborhoods, the scheme the perfect-gas march uses. `wall_representation = "cut"` in the case's physics section selects it; the shipped staircase numbers did not move underfoot.

## The gate

`crates/nufor-cli/tests/chamber_throat_thermo.rs` reads the recorded state, walks the gas's own isentrope with the crate's heats, and checks record against recomputation. `cases/chamber-throat/gates.py` holds the contracts and verifies this page publishes the record's numbers (CI runs both; the thirty-minute marching gate stays local):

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

The load-bearing contracts: gas-vs-CEA ties the comparison to the gas the march actually runs (a closure change cannot quietly redefine the measurement); march-vs-gas bounds the march's own error; deficit-shrinks-radially holds the picture the measurements showed. The sonic column is reported where the flow chokes, with the geometric throat column beside it, so the gap stays visible. Shipped record = the 110x40 march; finer grids live in `settled/resolution.csv`.

## Running it

```bash
nufor run cases/chamber-throat/case.toml
python3 cases/chamber-throat/distill.py <run-dir>     # -> settled/{history,profile,stations,thermo_inputs}.csv
python3 cases/chamber-throat/figures.py cases/chamber-throat/settled docs/numerics/2d
python3 cases/chamber-throat/resolution.py --write \
  cases/chamber-throat/settled/resolution.csv <record dirs>   # cross-grid summary
```

The rust audit adds `thermo_result.csv` and `isentrope.csv`. The walked field stays out of the repository; the gate re-checks the record against it whenever a local march leaves it on disk. Resolution studies write outside the case dir (`distill.py --case ... --out ...`) so a finer grid cannot overwrite the shipped record.

## Picking the mechanism

```toml
[physics]
eos = "combustion"
chemistry = "on"
mechanism = "li2004-h2"   # or "gri30"; gri30 without combustion eos is a config error
```

The lane travels with the gas, not the file: composition state holds one row per mechanism species and marcher, face fluxes, inlet pressure and snapshot writer read that width (nine rows on li2004-h2, fifty-three on the methane lane). `cases/chamber-throat-gri30` runs the same duct on stoichiometric methane-air; water and CO2 form while methane burns off; spreads in `cases/chamber-throat-gri30/recorded-run.json`.

## More than one core

The chemistry substep splits cells across threads; each shard owns a disjoint window of every species row, so the split changes queue position, never arithmetic. Forty-step outputs hash identically at 1, 4, and 8 threads and match the pre-migration record (`cases/chamber-throat/bit-identity.json`):

| threads | wall seconds |
| --- | --- |
| 1 | 49.7 |
| 4 | 19.5 |
| 8 | 16.9 |

Four threads buy 2.5x, eight 2.9x; the margin narrows because shards wait on the slowest sibling.

## What is not settled

The converging-section loss is the open problem. Seven percent is what the 110x40 staircase earns, and it measures wall REPRESENTATION, not fineness: axial refinement does not move it. Cut cells answer it; contract eight says whether it worked. Grid throat quantization (1.2566e-3 m2 on 55x20 through 220x80, all within one percent, neck on the same fractional row) is removed by the cut representation. Reacting-lane local states carry a few percent of noise (stiff finite-rate relaxation, wandering wall-adjacent states), so sonic pressure moves 0.7 percent over the settled window; the gate bands cover that noise rather than pretending it away.