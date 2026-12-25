# engine-injection case provenance

## Method anchor

Design and binding authority: `docs/research/liquid-injection-method.md`
(PR #63, merged), section "Gate design / composed engine-injection case". The
note scopes this case as droplets injecting into an existing combustion
geometry, with gates on droplet burn-out and the chamber response, re-derived
from the marched receipts, plus negative controls that bite. This case
implements that design on the note's coupling surface; the code it exercises
is `crates/nufor-core/src/spray.rs` (the `spray` module), composed onto the
chamber's own axisymmetric combustion march
(`combustion_march.rs::advance2d_combustion_axi`) and the operator-split
chemistry substep (`combustion_march.rs::chemistry_substep9`).

## What the case is

| key | value | role |
|---|---|---|
| geometry | 12x12 axisymmetric, 3x3 cm | a bounded combustion chamber |
| gas | rho 10 kg/m3, T 1300 K, O2+N2 oxidizer | hot, with no initial fuel |
| droplets | 29929 parcels (173x173 lattice), d0 = 2.0e-5 m | a uniform fuel load |
| fuel | rho_l 800, L 4.0e5 J/kg, cp_l 2400 | representative light fuel |
| vapor species | H2 (the mechanism's fuel) | burns through the Li2004 9-species chemistry |
| march | 600 steps, cfl 0.4, t ~= 0.85 ms | all droplets burn out in the window |

The march legs are `inject` (full coupling), `no-inject` (the baseline chamber
march), `inert` (droplets present, no evaporation) and `chem-off` (evaporate
and deposit, chemistry frozen). Each leg's receipt is committed under
`receipts/`.

## The identities the gate re-derives

All identities close to the march's own round-off (~1e-9 relative), measured
on the committed receipts:

| identity | re-derivation | measured rel. error |
|---|---|---|
| burn-out | vapor = injected liquid - remaining liquid | remaining exactly 0; vapor == burned |
| mass conservation | chamber mass gain (inject - no-inject) = vapor | 6.9e-10 |
| energy balance | chamber energy deficit = L * vapor | 1.3e-9 |
| chemistry burns | inject y_h2o > 0; frozen leg y_h2o = 0 exactly | 8.99e-4 vs 0 |
| momentum gap | inert leg bitwise == no-inject leg | exact, on every field |
| chemistry isolated | chem-off deposits the vapor (mass delta 0) but burns none | exact |

The energy balance is the evaporative cooling statement: the gas's internal
energy deficit between the inject and no-inject legs equals the latent heat
the vaporization consumed, `L * vapor`, to 1.3e-9. The deposit divides rates
by cell volumes and adds them to volumetric state, exactly as the film deposit
loop does; the residual is that loop's round-off, not a scheme error.

## The momentum channel: an honest open gap, stated plainly

The note's verdict table is binding: mass, energy and species compose onto
the film deposit-loop surface (`combustion_viscous_axi.rs:1009-1025`), but
momentum (drag) is "needs new code" -- the conservation update carries no
momentum source and the film deposit loop writes density, energy and species
only. This lane ships that verdict as-is:

- `apply_spray_sources` (`spray.rs`) composes the mass, energy and species
  channels and deliberately does NOT touch `mx`/`my`.
- the inert leg is the receipt that the gap is real: with no evaporation and
  no momentum channel, inert droplets produce NO gas coupling at all, so the
  inert leg is bitwise equal to the no-injection leg on the conserved state,
  the temperature, the pressure and every species fraction.
- the note's control "inert droplets: momentum-only coupling, pressure
  response differs from evaporating" reduces here to "no coupling": with the
  drag surface unbuilt, there is no momentum-only pressure response to differ.
  The gate states that plainly instead of papering over it.

Shipping a scoped minimal drag coupling was considered and not done: the
conservation update's momentum slots have no source hook in the film deposit
pattern the note names, and inventing one under gate pressure would be exactly
the kind of unflagged deviation the brief forbids. The gap stays open and
named, per the note.

## Deviation log

1. **Case shape.** The note's composed case is "droplets into the settled
   chamber geometry". This case runs on a bounded 12x12 chamber built by the
   example binary
   (`crates/nufor-core/examples/engine_injection_gate.rs`), NOT on the full
   chamber-throat mesh, because (a) wiring a Lagrangian parcel carrier into
   the CLI/MPI march loop is scoped "needs new code" in the note's own verdict
   table, and (b) the full chamber march is ~37 minutes per leg at the
   honest settings, times four legs, which the bounded-compute rule forbids.
   The brief explicitly permits "the cheaper honest subset + report": this is
   that subset. It composes the REAL surfaces the note names (the deposit
   loop's pattern via `apply_spray_sources`, the chamber's own march and
   chemistry substep), not a toy re-implementation.

2. **case.toml is a record, not an input.** The example binary carries the
   case's settings as compile-time constants; `case.toml` records them. The
   gate enforces the agreement (the receipts' `params` block must equal the
   recorded values), so the file and the receipts cannot drift apart. This is
   stated here rather than hidden: the composed case does not ride the CLI
   `case.toml` parser because the CLI has no droplet-injection leg yet (deviation 1).

3. **Vapor species.** The droplet fuel is a representative light fuel
   (rho_l 800, L 4.0e5); its vapor enters the mechanism as H2 so it burns
   through the chamber's existing nine-species hydrogen chemistry. The note's
   lane is generic about the liquid and requires the vapor to join a real
   mechanism; assigning it to the mechanism's fuel species is the minimal
   honest choice, not a claim that the liquid fuel IS hydrogen.

4. **Energy closure.** The deposit carries the latent heat of vaporization
   (`-L * dm`) and nothing else: the sensible heating of the vapor from the
   boiling point to the cell temperature is neglected. This makes the energy
   identity exactly `L * vapor` (measured 1.3e-9), which is a feature for the
   gate and a stated simplification for the physics.

5. **Fuel load.** The injected liquid is ~1.2% of the chamber gas mass
   (2.0e-7 of 1.7e-5 kg per parcel lattice total), a dilute point-particle
   load in the lane's own regime ("no droplet collision, coalescence, or
   turbulence modulation"). The combustion response is small in absolute
   terms (mean water fraction ~9e-4) but exact in the identities: the gate
   checks re-derivations, not a validation number. The note is explicit that
   "this rung claims a method and a falsifiable gate, not a result".

## Reproducibility

`receipts/SOURCES.md5` carries the md5 of every committed artifact, and the
gate verifies the manifest first. The receipts were produced by
`cargo run --release -p nufor-core --example engine_injection_gate -- <mode>`
on the workspace toolchain (Rust 1.100.0); the march is deterministic (verified:
two runs of the inject leg produce byte-identical receipts), so re-running
reproduces the committed bytes.

## Wall time

Each leg runs in 2-10 seconds (release build, nice -19): inject ~9 s,
no-inject ~2 s, inert ~6 s, chem-off ~9 s. The whole gate (all four legs plus
the manifest check) is a minute of compute at most. No long-march supervision
was needed; no systemd-run transient unit was required.