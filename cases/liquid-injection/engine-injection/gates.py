#!/usr/bin/env python3
"""the composed engine-injection gate.

the #63 note (docs/research/liquid-injection-method.md) designs this gate:
droplets inject into a combustion chamber, evaporate on the d^2 law, and the
vapor burns through the chamber's own chemistry. the gate composes the result:
droplet burn-out and the chamber response, re-derived from the marched
receipts. this is the case that proves the two-way coupling closes, not just
the isolated droplet law.

the receipts are the four march legs the example binary produces
(crates/nufor-core/examples/engine_injection_gate.rs), committed under
receipts/: inject (full coupling), no-inject (the baseline chamber march),
inert (droplets present, no evaporation), chem-off (evaporate and deposit,
chemistry frozen). every check re-derives from the committed receipts with the
identities the coupling runs (mass conservation of the deposit, the latent
heat the gas supplies, the burn-out accounting), on the standard library alone:

- the burn-out accounting: the vapor the chamber gained equals the injected
  liquid mass (the note's gate: "total vapor equals injected liquid mass").
- the mass conservation: the chamber's mass gain between the inject and
  no-inject legs equals the vapor the parcels lost.
- the energy balance: the chamber's energy deficit between the inject and
  no-inject legs equals the latent heat the gas supplied (the evaporative
  cooling of the deposit), re-derived from the receipt's own fuel parameters.
- the chemistry burns the vapor: the inject leg's water fraction is above the
  frozen-chemistry leg's (which is exactly zero), so the vapor did not just
  sit in the chamber, it burned.

negative controls, each must bite:

- no injection leg: the inert leg (droplets present, no evaporation) is
  bitwise equal to the no-inject leg on the conserved state. this is the
  momentum-gap receipt: with no evaporation and no momentum channel, inert
  droplets cannot touch the gas, so the two legs are the same march. a gate
  that cannot show this identity has not proven the momentum channel absent.
- inert droplets: carried by the bitwise identity above. with the note's
  momentum channel open (drag not composed), inert droplets produce NO gas
  coupling at all, so "momentum-only coupling, pressure response differs from
  evaporating" reduces to "no coupling": the receipt states that plainly.
- chemistry frozen: the chem-off leg deposits the vapor (its mass gain equals
  the inject leg's) but burns none of it (water fraction exactly zero), so
  evaporation and transport are isolated from combustion.

the case.toml records the case's honest settings; because the example binary
carries them as compile-time constants (the deviation PROVENANCE.md states),
the gate enforces the agreement: the committed receipts' params block must
equal the values recorded in case.toml, or the receipt and the case file
disagree and the gate fails.

usage:
    python3 gates.py
"""
import hashlib
import json
import os
import sys
import tomllib

HERE = os.path.dirname(os.path.abspath(__file__))
RECEIPTS = os.path.join(HERE, "receipts")
SOURCES = os.path.join(RECEIPTS, "SOURCES.md5")
CASE = os.path.join(HERE, "case.toml")

# the relative bands. the deposit identities (mass, energy) close to the
# march's own round-off: the deposit divides rates by cell volumes and adds
# them to volumetric state, and the receipts carry twelve significant digits.
# the bands are set orders above the measured residuals, never tuned to pass.
IDENTITY_BAND = 1.0e-6
# the chemistry-burns band: the inject leg's water must be clearly above the
# frozen leg's zero.
WATER_MIN = 1.0e-6


def md5(path):
    with open(path, "rb") as handle:
        return hashlib.md5(handle.read()).hexdigest()


def check_sources(failures):
    """verify every committed receipt against SOURCES.md5."""
    if not os.path.exists(SOURCES):
        print("FAIL the SOURCES.md5 manifest is missing")
        failures.append("the SOURCES.md5 manifest")
        return
    ok = True
    with open(SOURCES) as handle:
        for line in handle:
            line = line.strip()
            if not line:
                continue
            want, rel = line.split(maxsplit=1)
            rel = rel.strip()
            path = os.path.join(HERE, rel)
            if not os.path.exists(path):
                print(f"FAIL the manifest names a missing file: {rel}")
                ok = False
                continue
            got = md5(path)
            if got != want:
                print(f"FAIL the receipt {rel} drifted: {got} against {want}")
                ok = False
    if ok:
        print("PASS every committed receipt matches SOURCES.md5")
    else:
        failures.append("the SOURCES.md5 manifest")


def load(name):
    with open(os.path.join(RECEIPTS, f"{name}.json")) as handle:
        return json.load(handle)


def rel_err(got, want):
    return abs(got - want) / max(abs(want), 1.0e-30)


def gate(failures):
    inject = load("inject")
    no_inject = load("no-inject")
    inert = load("inert")
    chem_off = load("chem-off")

    params = inject["params"]
    latent_heat = params["fuel_latent_heat_j_kg"]

    # --- the burn-out accounting: vapor equals injected liquid mass. ---
    burned = inject["injected_liquid_kg"] - inject["remaining_liquid_kg"]
    ok = rel_err(inject["total_vapor_kg"], burned) < IDENTITY_BAND and inject["remaining_liquid_kg"] == 0.0
    print(
        ("PASS " if ok else "FAIL ")
        + f"the droplets burn out: vapor {inject['total_vapor_kg']:.9e} against burned {burned:.9e}, "
        + f"remaining {inject['remaining_liquid_kg']:.3e}"
    )
    if not ok:
        failures.append("the burn-out accounting")

    # --- the mass conservation: the chamber's mass gain equals the vapor. ---
    mass_gain = inject["chamber_mass_kg"] - no_inject["chamber_mass_kg"]
    err = rel_err(mass_gain, inject["total_vapor_kg"])
    ok = err < IDENTITY_BAND
    print(
        ("PASS " if ok else "FAIL ")
        + f"the chamber took the vapor's mass: gain {mass_gain:.9e} against vapor "
        + f"{inject['total_vapor_kg']:.9e} (rel {err:.3e})"
    )
    if not ok:
        failures.append("the mass conservation")

    # --- the energy balance: the chamber's deficit equals the latent heat. ---
    energy_deficit = no_inject["chamber_energy_j"] - inject["chamber_energy_j"]
    latent = latent_heat * inject["total_vapor_kg"]
    err = rel_err(energy_deficit, latent)
    ok = err < IDENTITY_BAND
    print(
        ("PASS " if ok else "FAIL ")
        + f"the gas paid the latent heat: deficit {energy_deficit:.9e} against L*vapor {latent:.9e} "
        + f"(rel {err:.3e})"
    )
    if not ok:
        failures.append("the energy balance")

    # --- the chemistry burns the vapor. ---
    ok = inject["mean_y_h2o"] > WATER_MIN and chem_off["mean_y_h2o"] == 0.0
    print(
        ("PASS " if ok else "FAIL ")
        + f"the vapor burned: inject water fraction {inject['mean_y_h2o']:.6e}, "
        + f"frozen leg {chem_off['mean_y_h2o']:.3e}"
    )
    if not ok:
        failures.append("the chemistry burns the vapor")

    # --- the no-injection control: inert equals no-inject, bitwise. ---
    identical = (
        inert["chamber_mass_kg"] == no_inject["chamber_mass_kg"]
        and inert["chamber_energy_j"] == no_inject["chamber_energy_j"]
        and inert["mean_temperature_k"] == no_inject["mean_temperature_k"]
        and inert["mean_pressure_pa"] == no_inject["mean_pressure_pa"]
        and inert["mean_y_h2"] == no_inject["mean_y_h2"]
        and inert["mean_y_o2"] == no_inject["mean_y_o2"]
        and inert["mean_y_h2o"] == no_inject["mean_y_h2o"]
    )
    print(
        ("PASS " if identical else "FAIL ")
        + f"the inert leg is bitwise equal to the no-injection leg (the momentum channel is absent)"
    )
    if not identical:
        failures.append("the inert-leg identity")

    # --- the inert control: no evaporation, so no vapor and no liquid lost. ---
    ok = inert["total_vapor_kg"] == 0.0 and inert["remaining_liquid_kg"] == inert["injected_liquid_kg"]
    print(
        ("PASS " if ok else "FAIL ")
        + f"the inert leg evaporates nothing: vapor {inert['total_vapor_kg']:.3e}, "
        + f"remaining {inert['remaining_liquid_kg']:.9e} against injected {inert['injected_liquid_kg']:.9e}"
    )
    if not ok:
        failures.append("the inert-leg accounting")

    # --- the chemistry-frozen control: the deposit happens, the burn does not. ---
    mass_delta = rel_err(
        inject["chamber_mass_kg"], chem_off["chamber_mass_kg"]
    )
    ok = mass_delta < 1.0e-9 and chem_off["mean_y_h2"] > 0.0 and chem_off["mean_y_h2o"] == 0.0
    print(
        ("PASS " if ok else "FAIL ")
        + f"the frozen-chemistry leg deposits the vapor but burns none: mass rel {mass_delta:.3e}, "
        + f"y_h2 {chem_off['mean_y_h2']:.6e}, y_h2o {chem_off['mean_y_h2o']:.3e}"
    )
    if not ok:
        failures.append("the chemistry-frozen control")


def gate_case_file(failures):
    """the case.toml record must agree with the receipts' params block.

    the example binary carries the case's settings as compile-time constants
    (the deviation PROVENANCE.md states); this check is what stops the receipt
    and the case file from drifting apart.
    """
    with open(CASE, "rb") as handle:
        case = tomllib.load(handle)
    inject = load("inject")
    params = inject["params"]
    pairs = [
        ("grid_nx", params["grid"][0], case["physics"]["grid_nx"]),
        ("grid_ny", params["grid"][1], case["physics"]["grid_ny"]),
        ("domain_x_m", params["domain_m"][0], case["physics"]["domain_x_m"]),
        ("domain_y_m", params["domain_m"][1], case["physics"]["domain_y_m"]),
        ("rho_gas_kg_m3", params["rho_gas_kg_m3"], case["physics"]["rho_gas_kg_m3"]),
        ("t_chamber_k", params["t_chamber_k"], case["physics"]["t_chamber_k"]),
        ("cfl", params["cfl"], case["physics"]["cfl"]),
        ("steps", inject["steps"], case["physics"]["steps"]),
        ("d0_m", params["d0_m"], case["spray"]["d0_m"]),
        ("n_parcels", params["n_parcels"], case["spray"]["n_parcels"]),
        ("diffusivity", params["diffusivity_m2_s"], case["spray"]["diffusivity_m2_s"]),
        ("y_surface", params["y_surface"], case["spray"]["y_surface"]),
        ("fuel_rho_l", params["fuel_rho_l"], case["spray"]["fuel"]["rho_l"]),
        (
            "fuel_latent_heat",
            params["fuel_latent_heat_j_kg"],
            case["spray"]["fuel"]["latent_heat"],
        ),
    ]
    bad = [(name, got, want) for name, got, want in pairs if got != want]
    ok = not bad
    detail = "all recorded settings agree" if ok else "; ".join(
        f"{name}: receipt {got} vs case {want}" for name, got, want in bad
    )
    print(("PASS " if ok else "FAIL ") + f"the case file agrees with the receipts: {detail}")
    if not ok:
        failures.append("the case file's recorded settings")


def main():
    failures = []
    check_sources(failures)
    gate(failures)
    gate_case_file(failures)
    if failures:
        print("FAILED: " + "; ".join(failures))
        return 1
    print("passed")
    return 0


if __name__ == "__main__":
    sys.exit(main())