# engine-integrated-legs provenance

The legged twin of `cases/engine-integrated`. Same injector, chamber, converging, throat and Rao bell (eps=4) on the same clustered cut-cell grid. The difference is the wall: `engine-integrated` runs slip walls and posts no heat; this case runs the 400 K radiating wall plus the 2000 W/m2K film leg on the cut-cell combustion lane, so the march pays a wall duty and the case posts marched thrust and wall heat flux.

## 1. What the case is

| key | value | role |
|---|---|---|
| equations | euler_axi + mu=6.0e-5 | viscous-wall combustion on the cut lane |
| eos | combustion, Li2004 | nine-species H2/O2 |
| wall | 400 K, emissivity 0.9, film 2000 | the legs |
| grid | 110x60, clustered wall | first_cell 0.0002, growth 1.08 |
| contour | Rao bell eps=4 | throat radius 0.020605 m |
| injector_area | 6.982337e-4 m^2 | precedent seed (section 6) |
| settle | window 12, warmup 40, tol 2.0 sigma, decision | detector-driven stop |

The wall legs are a viscous-wall construct. `mu = 6.0e-5` opens the viscous stage the cut march runs on the immersed boundary (`cutcell_viscous.rs add_cut_combustion_viscous`): viscous work and the fourier term enter the bulk, and the wall applies the 400 K radiating exchange plus the film leg at the boundary. The transport is the Li2004 mixture viscosity scaled to `mu_case`, the same convention and the same value as the bracket's conjugate leg (`cases/engine-wall-bracket/wall-conjugate.toml`). `engine-integrated` ships no `mu`; the legged twin must, or the legs never engage and the duty sampler records nothing.

The conjugate legs (coolant, liner) do NOT compose with this lane. The cut-cell combustion march applies the gas-side film and radiation; the coolant-side conduction circuit is a separate solver path the bracket rides on a different runner. This case sets the three gas-side keys and stops there. Setting coolant keys here would be inert.

## 2. The settle verdict

The march stops when the sonic-station mass flow holds a qualified window. It fires at step 53. The trailing window reads steady.

| reading | value |
|---|---|
| fire step | 53 |
| window mean | 4.3773 kg/s |
| window noise | 0.0298% |
| drift bias | 0.0003% |
| window slope | 0.06 sigma (tolerance 2.0) |

Four independent marches (two canonical, one per-step receipt march, one in-case canonical) wrote the same restart, md5 `4d45782b385f7f6c6deb3d06ee945098`. The settled field's steady VTK is byte-identical across the interval setting (md5 `145619af55f587131f42e3f8852bc45d`), so the per-step receipt march and the canonical march agree on the settled state.

## 3. The posts

Thrust, from the settled profile (`thrust.py` -> `receipts/thrust.json`), the chamber-throat convention:

| quantity | value |
|---|---|
| thrust | 11788 N |
| thrust coefficient Cf | 1.2419 |
| specific impulse | 278.3 s |
| exit velocity | 2842.5 m/s |
| exit pressure | 0.4557 MPa (ambient 0.5429 MPa) |

Cf sits above the chamber-throat case's 1.102 because the bell expands to a higher exit velocity than the chamber-throat contour reaches; the exit runs slightly under-expanded at this ambient. The gate re-derives every thrust field bit-exactly from `profile.csv` and `case.toml`.

Wall heat flux, the solver's own row (`wall-duty.csv`, written by the march's duty sampler):

| share | MW |
|---|---|
| total heat | 1.008 |
| conductive | 0.137 |
| radiative | 0.663 |
| film | 0.473 |

The duty row is the solver's measurement, not a post-process estimate: `wall_diagnostics` walks the same wall the solver applied, so the report and the march cannot disagree about what the wall did. The heat flux needs the marched field, which is gitignored by policy, so the committed artifact is the solver's duty row plus the gate's sign/ordering/temperature checks. The surface temperature reads 400.0 K, matching the case's wall key.

## 4. The gate

`gates.py` runs fourteen checks on the committed text artifacts and passes. The ported stationarity rule is `settle.rs judge_stationarity` on the standard library alone, the same port `engine-integrated` uses. Negative controls, each restored byte-exact after:

| control | result |
|---|---|
| linear ramp on the last 12 steps | FAIL, window slope 1879 sigma |
| thrust receipt perturbed 0.1% | FAIL, bit-exact re-derivation bites |
| wall-duty row removed | FAIL, presence check bites |
| chamber mach tampered supersonic | FAIL, contract bites |

## 5. The fire-step replay offset, stated honestly

The gate re-derives the fire step within one step of the recorded one (re-derived 52, recorded 53), not exactly. This is a precision wall, not a discrepancy to chase. Two causes:

The committed per-step series comes from the VTK snapshots, and the VTK writer emits `:.6e` (seven significant digits). The solver's detector reads the full f64 state. A one-step qualification shift is inside that rounding.

The solver's latch also screens on the residual test (`observe` requires `reading.qualifies && residual_ok`). The committed series carries the sonic mass flow only, not the residual target, so a text replay cannot model the screen. The window qualifies at 52 in the replay; the solver's screen holds the latch to 53.

The gate therefore verifies the window qualification faithfully (the drift/noise/slope rule, which the committed series supports exactly) and bounds the fire step to within one, rather than tuning the pooling to force an exact replay against a precision it cannot reach. The settled observables and both posts are re-derived bit-exactly; only the latch step carries the documented offset.

## 6. The injector seed

Carried over from `engine-integrated` (P5 resolution of P4 open item 1). The precedent-ratio seed 6.982337e-4 ships; the flux-match reading (~1.331e-3) is logged, not shipped. Both seeds were marched 400 steps on this grid and qualified at the same step; the settled sonic mass flow is 4.378 kg/s either way. The choice is empirically moot for every gated conclusion. See `../engine-integrated/receipts/SEED_SCAN.md`.

## 7. Reproducibility

The restart binary (`receipts/legs-final.nuf2`) and the marched VTK are gitignored by policy (`cases/**/*.nuf2`, `cases/**/*.vtk`); the committed text receipts and their md5 carry reproducibility instead. `receipts/SOURCES.md5` lists every committed file in the case. Re-derive with:

    python3 extract.py <per-step-run-dir> case.toml   # history/profile/settled
    python3 thrust.py                                  # thrust.json
    python3 gates.py                                   # fourteen checks

The per-step receipt march uses `interval_steps = 1`; the canonical case ships `interval_steps = 1200`. The settled field is byte-identical across the two (section 2), so the receipts are faithful to the canonical march.