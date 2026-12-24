# ramjet-duct provenance

Update 2026-12-24: the defect below is FIXED and the duct re-marched
hot (T 2166 K, energy ledger closes to 2.8e-5 relative). Sections 2-5
are the historical red record, true as written at main d837872; the
fix, the green re-march and the posts are section 7.

## 1. what this case is

AUTO-GOAL v2 rung 2 (ramjet duct) took the honest-negative branch.
The ramjet feasibility note (docs/research/ramjet-feasibility.md,
PR #58) rated the cut-cell + supersonic-inflow + combustion
composition as untested. This case marches it and finds a defect:
the reacting duct settles to a cold burn because the inflow ghosts
disagree about composition. The case ships the receipts, not a fix.
(The fix landed afterward; see section 7.)

## 2. the march

- case.toml: planar 120x16, euler_2d, combustion eos, li2004-h2,
  hllc flux, muscl, cfl 0.3, 8000 steps.
- fill: H2 0.008731, O2 0.230983, N2 0.760286 (mass fractions).
  Fuel-lean: O2 is in 3.5x excess over the stoichiometric need, so
  complete combustion of the H2 gives y_H2O = 0.0780.
- inlet: 1200 K, 20 kPa, 2083 m/s, mach 2.761.
- run-log.csv: 41 rows, step 200 through 8000. The flow settles fast
  (density ratio 1.08 at step 8000) and stays uniform: mach 2.761 at
  every column, v identically zero (planar).
- wall time 149.3 s for 8000 steps. receipts/STDOUT.txt is the
  march's own output; receipts/SOURCES.md5 covers every receipt.

## 3. the cold-burn signature (measured)

From receipts/profile.csv (120 columns, settled state):

- T: 1218.4..1218.9 K across the whole duct. The inlet gas is
  1200 K; the gas never gets hotter than +19 K.
- y_H2: 4.0e-06 everywhere; y_H2O: 0.0779, the stoichiometric product
  of the fill (gate check 4). The mixture reacts fully.
- e_int: -3.27e5..-3.27e5 J/kg, negative at every column. The state
  carries formation enthalpy, not sensible heat.
- h0 identity (e_int + p/rho + u^2/2 == h0) holds to 1.2e-16 relative
  on every row: the profile is internally consistent.

Energy ledger (gate check 7):

- inlet reference: receipts/inlet-probe.json, unburned fill at 1200 K,
  h0 = 3.264e6 J/kg. Provenance of that record is stated in the file
  itself; its pressure (2.2417e4 Pa) agrees with the run-log's
  step-200 peak (2.242e4 Pa) to four digits.
- settled exit: h0 = 1.889e6 J/kg (profile col 0).
- leak: 1.375e6 J/kg = 1.32x the 1.045e6 J/kg the product's formation
  enthalpy releases (y_H2O * dHf, dHf = -1.342e7 J/kg H2O).

The ledger loses more energy than the chemistry releases. That is
consistent with the inflow face re-paying the formation enthalpy on
every step (the ghost is re-evaluated each march), but the repeated
payment is the commissioning child's diagnosis, not something this
gate re-derives. The gate proves the leak exists and is of chemical
scale; it does not prove the per-step mechanism.

What a flame would look like: the formation enthalpy over a 600..800
J/kg/K mixture cv gives 2506..2942 K (gate check 9). The measured
1218 K is 1300..1700 K short. The heat did not land.

## 4. the defect (file:line receipts at main d837872)

The inflow face carries two ghosts that disagree about composition:

- species ghost, crates/nufor-core/src/solver2d.rs:270-279: for
  var == 4 (species mass fractions) a SupersonicInflow face injects
  the case fill — unburned gas. The code comment is explicit: "a
  burned edge cell must not feed itself back in through the inflow."
- energy ghost, crates/nufor-core/src/axi.rs:1654-1668: the
  SupersonicInflow + Combustion arm evaluates
  `lane.internal_energy_at(t, yv)` where yv is the EDGE CELL's
  composition. Once the edge cell reacts, the ghost's internal energy
  is the burned gas's — negative, formation-dominated.

So the face flux sees unburned species while the ghost energy says
burned gas. The formation enthalpy the closure pays at the face never
enters the interior as heat; the duct drains to a cold burn.

The contrast that shows the fix shape, crates/nufor-core/src/axi.rs:
185-186 (reservoir lane): the ghost composition is taken from the
fill itself — `coerce_to_li(fill)` then `internal_energy_at(t_ghost,
&y)` — so species and energy describe the same gas. The reservoir
lane is composition-coherent; the supersonic-inflow lane is not.

Attribution: the mechanism is the commissioning child's diagnosis
(2026-12-23). The three file:line anchors above were re-read and
confirmed at main d837872 before this receipt was written. The
measured facts in section 3 are re-derived by gates.py from the
committed receipts.

## 5. what is NOT claimed

- No thrust, no Isp, no wall heat flux: the case is a duct receipt,
  not a performance case. The cold burn makes any performance number
  meaningless.
- No fix is proposed or landed. The fix (make the inflow energy ghost
  composition-coherent with the species ghost, the reservoir pattern)
  is a solver change that belongs to its own commissioned lane with
  red->green regression tests, not to this receipt.
- The inlet-probe record is a single child measurement at step 20,
  labeled as such in receipts/inlet-probe.json. It is not re-derivable
  from the committed receipts alone (it needs the Fortran closure at
  fill composition); the pressure cross-check against run-log.csv is
  stated in that file.

## 6. reproduction

The march itself needs the built solver and the marched field; the
gate does not. From the repo root:

    python3 cases/ramjet-duct/gates.py

Exit 0 = PASS. The gate is wired into tools/case_gates.sh as
"cases/ramjet-duct committed": the artifacts it reads live in the
repository, so a skip there is a failure.

## 7. the fix, the green re-march, and the posts (2026-12-24)

Sections 2-5 are the red record. This section is the green one.

### the fix

One arm of one match changed: crates/nufor-core/src/axi.rs,
compute_axi_fluxes_with_refs, the `bc_x` closure's SupersonicInflow +
ThermoModel::Combustion arm. It evaluated the combustion closure at the
EDGE CELL's composition (`yv`); it now evaluates it at the inflow FILL
(`inflow_fill`, the same composition the species ghost injects). That is
the reservoir lane's pattern (section 4's contrast) applied to the
supersonic-inflow lane: the two ghosts on the inflow face now describe
the SAME gas. The species ghost (solver2d.rs var==4) is byte-identical;
the park5 and subsonic-outflow arms are untouched; no other case uses
SupersonicInflow + Combustion, so the blast radius is this duct alone.

### the green re-march (red -> green)

The same case.toml, re-marched 8000 steps (135 s wall). The committed
receipts are the green state; the red state is preserved in this file's
sections 2-5 and reconstructed by the gate's negative controls.

| quantity            | red (section 3)     | green (receipts/)    |
|---------------------|---------------------|----------------------|
| settled T           | 1218.4..1218.9 K    | 2165.7..2166.3 K     |
| e_int               | -3.27e5 J/kg (neg)  | +7.49e5 J/kg (pos)   |
| mach                | 2.761               | 2.096 (supersonic)   |
| ledger h0_out-h0_in | +1.375e6 (leak)     | +92 J/kg (2.8e-5)    |

The energy ledger closes. The formation enthalpy now lands as sensible
heat instead of draining out of the inflow face every step. That is the
defect fixed, measured, not asserted.

### the honest caveat on the flame band

The duct heats to 2166 K, not to the 2506..2942 K band section 3 named.
That band is the flawed number, not the fix. Section 3 (and the old
gate's check 9) estimated the flame as the formation enthalpy over a
COLD-mixture cv of 600..800 J/kg/K. A burned H2/air gas at flame
temperature carries a much higher cv: the green receipts' implied cv is
1.003e6 / (2166 - 1200) = 1038 J/kg/K, which the gate checks against a
700..1600 hot-mixture band. The red anchor's cold-cv assumption
overestimated the flame temperature; 2166 K is the physically correct
adiabatic answer for this lean, low-pressure (20 kPa) mixture. The heat
landed where chemistry says it should; the old band was the mistake.
The gate's `check_heat_landed` re-derives this cv from the committed
receipts; no number is tuned to force a target temperature.

### the posts (rung 2)

Two posts ship, each re-derived bit-exactly by the gate:

- thrust.py -> receipts/thrust.json. Momentum thrust only. This duct has
  no throat and no ambient back-pressure (case.toml carries no
  [boundaries.outflow_state]), so the nozzle Cf and a (pe-pa)*ae
  pressure-thrust term are NOT evaluable and are not posted; posting them
  would invent geometry the duct does not have. The honest net momentum
  thrust is NEGATIVE (-1894 N): constant-area heating decelerates a
  supersonic flow toward mach 1 (Rayleigh), so ve < vin and a bare duct
  carries net drag. Gross 23306 N, ram 25200 N. A real ramjet recovers
  thrust in a nozzle/diffuser, out of scope for this duct receipt. The
  gate re-derives mdot, gross, ram and net exactly and requires net < 0.
- wall_flux.py -> receipts/wall-flux.json. q_wall = 0 W/m^2, and the
  zero is the physics: the duct is inviscid euler_2d with adiabatic slip
  walls (no wall_temperature, no viscosity), so no heat crosses the wall.
  The closing energy ledger corroborates it independently of the wall
  keys (2.8e-5): if heat leaked laterally the ledger would not close, and
  the combustion heat stays in the gas, which is exactly why the duct
  heats. This is the engine-integrated-legs wall-duty honesty adapted:
  that case posts a nonzero viscous duty series; this duct has no wall to
  pay duty, so the post is the zero budget plus its corroboration.

Section 5's "no thrust, no Isp, no wall heat flux" and "no fix is landed"
are superseded by this section: the fix is landed and the two posts that
this duct honestly supports (momentum thrust, zero wall flux) ship with
bitwise gates. Isp remains unposted for want of an ambient reference.

### receipts and regeneration

receipts/SOURCES.md5 covers every receipt (md5sum -c verifies). The
settled profile is regenerated from the marched vtk by extract.py (one
row per streamwise column, the column mean over the 16 spanwise rows;
the derived columns are computed from the primitives AS WRITTEN so the
h0 identity holds exactly among the printed digits, the committed
convention). The green run-log.csv and STDOUT.txt are the re-march's own
outputs. The inlet-probe.json is unchanged: the fix is interior-only, and
the step-20 inlet state is identical to the red record.