# ramjet-duct

A settled supersonic-inflow reacting duct, marched 8000 steps to a
steady state. This case is a research receipt, not a validated
performance case: it documents a solver defect in the planar lane's
inflow ghosts (PROVENANCE.md section 4).

## what the march shows

Mach 2.761 H2/air duct, 120x16 planar grid, li2004-h2 combustion,
inlet 1200 K / 20 kPa / 2083 m/s. The flow settles fast and uniform,
but the gas stays cold:

- T: 1218.4..1218.9 K across every column. A flame would sit at
  2506..2942 K (formation enthalpy over mixture cv, gate check 9).
- y_H2: 4.0e-06 everywhere; y_H2O: 0.0779, the stoichiometric product
  of the fill. The mixture reacts fully.
- e_int: negative everywhere (-3.27e5 J/kg). The state carries
  formation enthalpy, not sensible heat.

The heat of combustion never lands as temperature. The energy ledger
loses 1.375e6 J/kg between the unburned inlet and the settled exit —
1.32x the 1.045e6 J/kg the product's formation enthalpy releases.

## verdict

The composition ghost and the energy ghost disagree about which gas
crosses the inflow face: species carries the unburned fill, energy
evaluates the closure at the edge cell's burned composition. The
formation enthalpy is paid out on every inflow step and the duct
drains to a cold burn. File:line receipts and the correct contrast
(the reservoir lane) are in PROVENANCE.md section 4.

## run the gate

    python3 gates.py

Nine checks re-derive the verdict from the committed receipts; four
negative controls prove the checks bite (a flame-like temperature
column, a collapsed inlet h0, positive e_int, a truncated profile each
fail their predicate). Exit 0 = PASS.