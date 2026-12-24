# ramjet-duct

A settled supersonic-inflow reacting duct, marched 8000 steps to a
steady state. This case started as a research receipt for a solver
defect in the planar lane's inflow ghosts (PROVENANCE.md section 4);
the defect is now fixed and the duct re-marched hot (section 7). It is
still a duct receipt, not a validated performance case.

## what the march shows

Mach 2.761 H2/air duct, 120x16 planar grid, li2004-h2 combustion,
inlet 1200 K / 20 kPa / 2083 m/s. After the inflow-ghost fix the flow
settles hot and uniform:

- T: 2165.7..2166.3 K across every column. The heat of combustion
  lands as sensible heat (the red anchor cold-burned at 1218 K).
- y_H2: 7.1e-05 everywhere; y_H2O: 0.0747, y_OH radicals present —
  the mixture reacts and dissociates at flame temperature.
- e_int: positive everywhere (+7.49e5 J/kg). The state carries sensible
  heat, not formation enthalpy (the red anchor was negative, -3.27e5).
- the energy ledger closes: inlet h0 vs settled col-0 h0 agree to
  2.8e-5 relative (the red duct leaked 1.375e6 J/kg = 1.32x formation).

## verdict

The composition ghost and the energy ghost used to disagree about which
gas crosses the inflow face: species carried the unburned fill, energy
evaluated the closure at the edge cell's burned composition, and the
formation enthalpy drained out of the inflow every step. The energy
ghost now evaluates the closure at the inflow FILL — the reservoir
lane's composition-coherent pattern — so both ghosts describe the same
gas. The heat lands. File:line receipts, the fix, and the posts are in
PROVENANCE.md section 7.

The flame sits at 2166 K, not the 2506..2942 K band the old receipt
named: that band used a cold-mixture cv (600..800 J/kg/K). A burned
H2/air gas at flame temperature carries cv ~1038 J/kg/K, and the
implied cv from the green receipts is exactly that. 2166 K is the
correct adiabatic answer for this lean, low-pressure mixture.

## the posts (rung 2)

- thrust.py: momentum thrust. Net is honestly NEGATIVE (-1894 N): a bare
  constant-area duct decelerates supersonic flow (Rayleigh), so it
  carries net drag; thrust needs a nozzle. No Cf/Isp: this duct has no
  throat and no ambient back-pressure.
- wall_flux.py: q_wall = 0 W/m^2, the physics of adiabatic slip walls,
  corroborated by the closing energy ledger.

## run the gate

    python3 gates.py

Eleven checks re-derive the heated state from the committed receipts,
including bit-exact re-derivation of both posts; six negative controls
prove the checks bite (the cold-burn T column, negative e_int, the red
1.375e6 leak, a truncated profile, a tampered exit velocity, and a set
wall temperature each fail their predicate). Exit 0 = PASS.