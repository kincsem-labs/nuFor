#!/usr/bin/env python3
"""the CLI composed engine-injection gate.

the #63 note (docs/research/liquid-injection-method.md) designs the composed
engine-injection case; the #67 lane shipped it on the core example binary. this
gate is the CLI counterpart: the same closed chamber, the same coupling legs,
but marched by the `nufor run` CLI through the Lagrangian spray wiring
(crates/nufor-cli/src/spray_wiring.rs), so the gate proves the case file and the
CLI march agree -- the drift the #67 deviation log had to state is gone.

the chamber is CLOSED (slip walls on every face), so the gas march conserves
mass and energy exactly and the spray deposit is the only source/sink. the
legs vary one knob each from the full-coupling `inject` leg:

- inject:    mode = "inject", chemistry on. evaporate, deposit, burn.
- no-inject: no [physics.spray] block at all. the baseline chamber march.
             (carries no spray block, so the CLI writes it no receipt; the
             no-spray baseline is carried by the `off` leg, which IS
             bit-identical to no-spray by construction -- zero parcels.)
- inert:     mode = "inert". droplets present, no evaporation. with no momentum
             channel (the note's honest gap) inert droplets couple nothing, so
             this leg is bitwise equal to the off leg: the momentum-gap receipt.
- chem-off:  mode = "inject", chemistry off. evaporate and deposit, burn none.
- off:       mode = "off". the block is present but no parcels ride; the march
             is bitwise identical to the no-spray baseline.

the identities the gate re-derives, on the standard library alone, from the
committed receipts (receipts/*.json) and the committed vtk fields:

- the burn-out accounting: the vapor the chamber gained equals the injected
  liquid mass (the note's gate: "total vapor equals injected liquid mass").
- the momentum gap: the inert leg is bitwise equal to the off leg on every
  receipt field AND the two legs' marched vtk fields are byte-identical. this
  is the receipt that the momentum channel is absent: with no evaporation and
  no drag source, inert droplets cannot touch the gas, so the two no-coupling
  legs are the same march. a gate that cannot show this identity has not proven
  the momentum channel absent.
- the off-mode accounting: the off leg rides zero parcels and deposits zero
  liquid, so its march is the no-spray one bit for bit.
- the chemistry burns the vapor: the inject leg's water fraction is above the
  frozen-chemistry leg's (which is exactly zero), so the vapor did not just sit
  in the chamber, it burned.
- the chemistry-frozen control: the chem-off leg deposits the vapor (its vapor
  accounting equals the inject leg's, and its hydrogen fraction is positive)
  but burns none of it (water fraction exactly zero), so evaporation and
  transport are isolated from combustion.
- the vapor species accounting: the vapor enters as the mechanism's H2 species,
  so the inject leg's mean vapor fraction equals its mean hydrogen fraction.
- the case-file agreement: every leg's committed receipt params block must
  equal the values its case file records. the CLI reads the case file, so
  this check is what stops a leg's case file and its receipt from drifting
  apart (the #67 binary could not drift -- its settings were constants --
  but a case file can).

negative controls, each verified to bite (2026-12-26):
- a doctored inert receipt -> the inert==off identity FAILS.
- a zeroed inject water fraction -> the chemistry-burns check FAILS.
- a nonzero chem-off water fraction -> the frozen control FAILS.
- a nonzero off-mode parcel count -> the off-mode accounting FAILS.
- a doctored case-file d0 -> the case-agreement check FAILS.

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

# the relative bands. the deposit identities close to the march's own round-off.
# the bands are set orders above the measured residuals, never tuned to pass.
IDENTITY_BAND = 1.0e-6
# the chemistry-burns band: the inject leg's water must be clearly above the
# frozen leg's zero.
WATER_MIN = 1.0e-6


def md5(path):
    with open(path, "rb") as handle:
        return hashlib.md5(handle.read()).hexdigest()


def check_sources(failures):
    """verify every committed artifact against SOURCES.md5."""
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
                print(f"FAIL the artifact {rel} drifted: {got} against {want}")
                ok = False
    if ok:
        print("PASS every committed artifact matches SOURCES.md5")
    else:
        failures.append("the SOURCES.md5 manifest")


def load(name):
    with open(os.path.join(RECEIPTS, f"{name}.json")) as handle:
        return json.load(handle)


def rel_err(got, want):
    return abs(got - want) / max(abs(want), 1.0e-30)


def gate(failures):
    inject = load("inject")
    inert = load("inert")
    chem_off = load("chem-off")
    off = load("off")

    # --- the burn-out accounting: vapor equals injected liquid mass. ---
    burned = inject["injected_liquid_kg"] - inject["remaining_liquid_kg"]
    ok = rel_err(inject["total_vapor_kg"], burned) < IDENTITY_BAND and inject[
        "remaining_liquid_kg"
    ] == 0.0
    print(
        ("PASS " if ok else "FAIL ")
        + f"the droplets burn out: vapor {inject['total_vapor_kg']:.9e} against burned {burned:.9e}, "
        + f"remaining {inject['remaining_liquid_kg']:.3e}"
    )
    if not ok:
        failures.append("the burn-out accounting")

    # --- the momentum gap: inert equals off, bitwise, on every field. ---
    # the two no-coupling legs must be the same march: with no evaporation
    # (inert) and no parcels (off), and no momentum channel, nothing touches
    # the gas. any difference would mean the leg leaks coupling.
    fields = [
        "chamber_mass_kg",
        "chamber_energy_j",
        "mean_temperature_k",
        "mean_pressure_pa",
        "mean_y_h2",
        "mean_y_o2",
        "mean_y_h2o",
        "steps",
        "march_time_s",
    ]
    identical = all(inert[f] == off[f] for f in fields)
    print(
        ("PASS " if identical else "FAIL ")
        + "the inert leg is bitwise equal to the off leg (the momentum channel is absent)"
    )
    if not identical:
        failures.append("the inert-leg identity")

    # --- the marched field identity: inert and off vtk fields byte-identical. ---
    inert_vtk = os.path.join(HERE, "engine-injection-cli-inert.vtk")
    off_vtk = os.path.join(HERE, "engine-injection-cli-off.vtk")
    if os.path.exists(inert_vtk) and os.path.exists(off_vtk):
        same = md5(inert_vtk) == md5(off_vtk)
        print(
            ("PASS " if same else "FAIL ")
            + "the inert and off legs' marched vtk fields are byte-identical"
        )
        if not same:
            failures.append("the marched-field identity")
    else:
        print("SKIP the marched-field identity: the vtk fields are not committed")

    # --- the chemistry burns the vapor. ---
    ok = inject["mean_y_h2o"] > WATER_MIN and chem_off["mean_y_h2o"] == 0.0
    print(
        ("PASS " if ok else "FAIL ")
        + f"the vapor burned: inject water fraction {inject['mean_y_h2o']:.6e}, "
        + f"frozen leg {chem_off['mean_y_h2o']:.3e}"
    )
    if not ok:
        failures.append("the chemistry burns the vapor")

    # --- the chemistry-frozen control: the deposit happens, the burn does not. ---
    ok = (
        chem_off["mean_y_h2"] > 0.0
        and chem_off["mean_y_h2o"] == 0.0
        and rel_err(chem_off["total_vapor_kg"], inject["total_vapor_kg"]) < IDENTITY_BAND
    )
    print(
        ("PASS " if ok else "FAIL ")
        + f"the frozen-chemistry leg deposits the vapor but burns none: y_h2 {chem_off['mean_y_h2']:.6e}, "
        + f"y_h2o {chem_off['mean_y_h2o']:.3e}, vapor {chem_off['total_vapor_kg']:.6e}"
    )
    if not ok:
        failures.append("the chemistry-frozen control")

    # --- the off mode carries no parcels: the ridden count is zero. ---
    ok = off["params"]["n_parcels"] == 0 and off["injected_liquid_kg"] == 0.0
    print(
        ("PASS " if ok else "FAIL ")
        + f"the off mode rides no parcels: ridden {off['params']['n_parcels']}, "
        + f"injected liquid {off['injected_liquid_kg']:.3e}"
    )
    if not ok:
        failures.append("the off-mode parcel accounting")

    # --- the vapor species accounting: the vapor enters as the mechanism's H2. ---
    ok = rel_err(inject["mean_y_vapor"], inject["mean_y_h2"]) < 1.0e-12
    print(
        ("PASS " if ok else "FAIL ")
        + f"the vapor is the mechanism's H2: vapor fraction {inject['mean_y_vapor']:.9e} "
        + f"against hydrogen fraction {inject['mean_y_h2']:.9e}"
    )
    if not ok:
        failures.append("the vapor species accounting")


def gate_case_file(failures):
    """every leg's case file must agree with its committed receipt's params.

    the CLI reads the case file, so this is what stops a leg's case file and its
    receipt from drifting apart: the settings the receipt reports must be the
    settings the case file records.
    """
    # (leg, case file). the no-inject leg carries no spray block, so the CLI
    # writes it no receipt; it is not cross-checked here.
    legs = [
        ("inject", "case-inject.toml"),
        ("inert", "case-inert.toml"),
        ("chem-off", "case-chem-off.toml"),
        ("off", "case-off.toml"),
    ]
    bad = []
    for leg, case_file in legs:
        path = os.path.join(HERE, case_file)
        with open(path, "rb") as handle:
            case = tomllib.load(handle)
        receipt = load(leg)
        params = receipt["params"]
        spray = case["physics"].get("spray")
        # the no-spray baseline (no-inject) has no spray block; skip it here.
        if spray is None:
            continue
        # the case records the parcel count it REQUESTS; the receipt reports
        # both the requested count and the count that actually RODE. the off
        # mode carries no parcels, so its ridden count is zero while the
        # requested count still matches the case. the agreement check is on
        # the requested count; the mode-specific ridden count is the gate's
        # own evidence (the inert==off identity above), not a case-field match.
        pairs = [
            ("d0_m", params["d0_m"], spray["d0_m"]),
            (
                "n_parcels_requested",
                params["n_parcels_requested"],
                spray["n_parcels"],
            ),
            ("diffusivity", params["diffusivity_m2_s"], spray["diffusivity_m2_s"]),
            ("y_surface", params["y_surface"], spray["y_surface"]),
            ("fuel_rho_l", params["fuel_rho_l"], spray["fuel"]["rho_l"]),
            (
                "fuel_latent_heat",
                params["fuel_latent_heat_j_kg"],
                spray["fuel"]["latent_heat"],
            ),
            ("mode", receipt["mode"], spray.get("mode", "inject")),
        ]
        for name, got, want in pairs:
            if got != want:
                bad.append(f"{leg}/{name}: receipt {got} vs case {want}")
    ok = not bad
    detail = "every leg's case file agrees with its receipt" if ok else "; ".join(bad)
    print(("PASS " if ok else "FAIL ") + f"the case files agree with the receipts: {detail}")
    if not ok:
        failures.append("the case files' recorded settings")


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