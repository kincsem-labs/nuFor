#!/usr/bin/env python3
"""the CLI composed engine-injection gate.

the #63 note (docs/research/liquid-injection-method.md) designs the composed
engine-injection case; the #67 lane shipped it on the core example binary. this
gate is the CLI counterpart: the same closed chamber, the same coupling legs,
but marched by the `nufor run` CLI through the Lagrangian spray wiring
(crates/nufor-cli/src/spray_wiring.rs), so the gate proves the case file and the
CLI march agree -- the drift the #67 deviation log had to state is gone.

since the two-way coupling shipped (branch worker/requiem/spray-coupling) the
momentum (drag) channel composes: each parcel feels Schiller-Naumann drag
against the gas's relative velocity, the gas receives the equal-and-opposite
impulse through the per-cell momentum rates, and the evaporating vapor leaves at
the parcel's post-drag velocity carrying its momentum. the inert leg is no
longer bitwise equal to the no-injection leg: it couples momentum alone. the
receipts carry the audit's three legs -- the parcel-side momentum change, the
gas-side change measured across the deposit, and the deposited claim from the
per-cell rates -- and the gate re-derives the closure from them.

the chamber is CLOSED (slip walls on every face), so the gas march conserves
mass and energy exactly and the spray deposit is the only source/sink. the
legs vary one knob each from the full-coupling `inject` leg:

- inject:    mode = "inject", chemistry on. evaporate, deposit, burn.
- no-inject: no [physics.spray] block at all. the baseline chamber march.
             (carries no spray block, so the CLI writes it no receipt; the
             no-spray baseline is carried by the `off` leg, which IS
             bit-identical to no-spray by construction -- zero parcels.)
- inert:     mode = "inert". droplets present, no evaporation, but the drag
             channel rides: momentum-only coupling, and this leg diverges
             from `off` through the momentum audit (the coupling receipt).
- chem-off:  mode = "inject", chemistry off. evaporate and deposit, burn none.
- off:       mode = "off". the block is present but no parcels ride; the march
             is bitwise identical to the no-spray baseline and every momentum
             audit field is exactly zero.

the identities the gate re-derives, on the standard library alone, from the
committed receipts (receipts/*.json) and the committed vtk fields:

- the burn-out accounting: the vapor the chamber gained equals the injected
  liquid mass (the note's gate: "total vapor equals injected liquid mass").
- the momentum closure: per marching leg, the gas's momentum gain plus the
  parcels' momentum change is zero to round-off (the drag pair is equal and
  opposite per parcel per step), and the gas's measured change equals the
  deposited claim from the per-cell rates to round-off. the band sits orders
  above the measured residuals, never tuned to pass.
- the channel is live: the marching legs' gas momentum audit is nonzero and
  the inert leg couples momentum with zero evaporation (total_vapor == 0,
  momentum nonzero): momentum-only coupling, the #63 note's line made real.
- the off leg is the no-coupling baseline: every momentum audit field exactly
  zero, the march bitwise equal to the no-spray one.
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
- a doctored gas momentum audit -> the momentum closure FAILS.
- a doctored deposited claim -> the deposited-identity check FAILS.
- a nonzero off-leg momentum audit -> the off-baseline check FAILS.
- a zeroed inject water fraction -> the chemistry-burns check FAILS.
- a nonzero chem-off water fraction -> the frozen control FAILS.
- a nonzero off-mode parcel count -> the off-mode accounting FAILS.
- a doctored case-file d0 -> the case-agreement check FAILS.
- a CODE-level control: flipping the sign of the gas-side drag reaction in
  spray_wiring.rs, re-marching and re-running this gate fails the closure
  (the receipt's parcel and gas sides both flip and no longer cancel); the
  restore re-marches green. the code control lives in PROVENANCE.md.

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
# the momentum closure band, relative to the larger side's magnitude. the
# measured residuals ride at ~4e-10 relative on the x (drag) component and
# exactly zero on the legs whose audit is zero; the band is set above the
# measured worst, not tuned to it.
MOMENTUM_BAND = 1.0e-6
# the chemistry-burns band: the inject leg's water must be clearly above the
# frozen leg's zero.
WATER_MIN = 1.0e-6

# the momentum audit field triples: (gas measured, gas deposited, parcel).
MOMENTUM_FIELDS = [
    ("gas_spray_momentum_x_kg_m_s", "gas_spray_momentum_deposited_x_kg_m_s",
     "parcel_momentum_x_kg_m_s"),
    ("gas_spray_momentum_y_kg_m_s", "gas_spray_momentum_deposited_y_kg_m_s",
     "parcel_momentum_y_kg_m_s"),
]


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

    # --- the momentum closure: the drag pair sums to zero per leg. ---
    # the gas's measured momentum gain plus the parcels' change is zero to
    # round-off, and the gas's measured change equals the deposited claim
    # from the per-cell rates. both legs of the audit, both components, on
    # every marching leg. the band scales with the leg's drag magnitude
    # (the x component): the y component of these cases carries only the
    # closure's own round-off noise (the chamber is symmetric in y and the
    # seeded velocity is along x), and a per-component relative band on a
    # near-zero signal would be meaningless, so the y audit is bounded
    # against the same x-scaled floor.
    worst_closure = 0.0
    worst_deposited = 0.0
    for leg in (inject, inert, chem_off):
        scale = max(abs(leg["gas_spray_momentum_x_kg_m_s"]), 1.0e-30)
        for gas_m, gas_d, parcel_m in MOMENTUM_FIELDS:
            closure = abs(leg[gas_m] + leg[parcel_m]) / scale
            deposited = abs(leg[gas_m] - leg[gas_d]) / scale
            worst_closure = max(worst_closure, closure)
            worst_deposited = max(worst_deposited, deposited)
    ok = worst_closure < MOMENTUM_BAND and worst_deposited < MOMENTUM_BAND
    print(
        ("PASS " if ok else "FAIL ")
        + f"the momentum closure holds: worst residual rel {worst_closure:.3e}, "
        + f"worst measured-vs-deposited rel {worst_deposited:.3e} (band {MOMENTUM_BAND:.0e})"
    )
    if not ok:
        failures.append("the momentum closure")

    # --- the channel is live: the marching legs push the gas. ---
    ok = (
        abs(inject["gas_spray_momentum_x_kg_m_s"]) > 0.0
        and abs(inert["gas_spray_momentum_x_kg_m_s"]) > 0.0
        and abs(chem_off["gas_spray_momentum_x_kg_m_s"]) > 0.0
    )
    print(
        ("PASS " if ok else "FAIL ")
        + f"the drag channel is live: gas momentum x inject {inject['gas_spray_momentum_x_kg_m_s']:.6e}, "
        + f"inert {inert['gas_spray_momentum_x_kg_m_s']:.6e}, chem-off {chem_off['gas_spray_momentum_x_kg_m_s']:.6e}"
    )
    if not ok:
        failures.append("the live momentum channel")

    # --- momentum-only coupling: the inert leg evaporates nothing but
    # still pushes the gas. this is the #63 note's line made real. ---
    ok = inert["total_vapor_kg"] == 0.0 and abs(
        inert["gas_spray_momentum_x_kg_m_s"]
    ) > 0.0
    print(
        ("PASS " if ok else "FAIL ")
        + f"the inert leg couples momentum only: vapor {inert['total_vapor_kg']:.3e}, "
        + f"gas momentum x {inert['gas_spray_momentum_x_kg_m_s']:.6e}"
    )
    if not ok:
        failures.append("the momentum-only inert coupling")

    # --- the off leg is the no-coupling baseline: every audit field
    # exactly zero, the march bitwise equal to the no-spray one. ---
    audit_fields = (
        ["parcel_momentum_x_kg_m_s", "parcel_momentum_y_kg_m_s",
         "gas_spray_momentum_x_kg_m_s", "gas_spray_momentum_y_kg_m_s",
         "gas_spray_momentum_deposited_x_kg_m_s",
         "gas_spray_momentum_deposited_y_kg_m_s",
         "momentum_closure_residual_x_kg_m_s",
         "momentum_closure_residual_y_kg_m_s",
         "momentum_closure_residual_rel"]
    )
    ok = off["params"]["n_parcels"] == 0 and all(
        off[f] == 0.0 for f in audit_fields
    )
    print(
        ("PASS " if ok else "FAIL ")
        + "the off leg rides no parcels and its momentum audit is exactly zero"
    )
    if not ok:
        failures.append("the off-mode momentum baseline")

    # --- the marched field identity: off vtk byte-identical to the
    # committed no-coupling baseline (the pre-coupling md5 the PROVENANCE
    # carries). the zero-parcel path must not drift with the coupling. ---
    off_vtk = os.path.join(HERE, "engine-injection-cli-off.vtk")
    if os.path.exists(off_vtk):
        want = off.get("no_coupling_field_md5")
        if want:
            same = md5(off_vtk) == want
            print(
                ("PASS " if same else "FAIL ")
                + "the off leg's marched vtk field matches the pre-coupling baseline"
            )
            if not same:
                failures.append("the off-leg field baseline")
        else:
            print("SKIP the off-leg field baseline: the receipt names no baseline md5")
    else:
        print("SKIP the off-leg field baseline: the vtk field is not committed")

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
        # own evidence (the off-baseline check above), not a case-field match.
        pairs = [
            ("d0_m", params["d0_m"], spray["d0_m"]),
            (
                "n_parcels_requested",
                params["n_parcels_requested"],
                spray["n_parcels"],
            ),
            ("diffusivity", params["diffusivity_m2_s"], spray["diffusivity_m2_s"]),
            (
                "gas_viscosity",
                params["gas_viscosity_pa_s"],
                spray["gas_viscosity_pa_s"],
            ),
            (
                "injection_velocity",
                params["injection_velocity_m_s"],
                spray.get("injection_velocity_m_s", 0.0),
            ),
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


def gate_np_invariance(failures):
    """the np-scaling receipts must show rank-invariance: every rank count's
    marched field is byte-identical to the serial one, and no rank count is
    faster than serial by more than noise. the receipts are the measurement
    record behind the single-rank-spray verdict (docs/research/mpi-hardening.md,
    spray section); this check is what stops them from drifting into a claim
    of parallel speedup they do not show."""
    bad = []
    receipts = []
    for name in ("spray-np-12x12", "spray-np-24x24"):
        path = os.path.join(RECEIPTS, f"{name}.json")
        if not os.path.exists(path):
            bad.append(f"{name}: the receipt is missing")
            continue
        receipts.append((name, load_np(name)))
    for name, rec in receipts:
        ser_md5 = rec["serial"]["vtk_md5"]
        if not ser_md5:
            bad.append(f"{name}: the serial row carries no field md5")
            continue
        for row in rec["rows"]:
            if not row["field_identical_to_serial"] or row["vtk_md5"] != ser_md5:
                bad.append(
                    f"{name}: np={row['ranks']} field is not byte-identical to serial"
                )
            # no rank count may claim a speedup beyond noise: the single
            # writer marches the serial kernel, so every row is launcher tax.
            sp = row["speedup_vs_serial"]
            if sp is not None and sp > 1.10:
                bad.append(f"{name}: np={row['ranks']} speedup {sp} exceeds the noise band")
    ok = not bad
    detail = (
        f"{len(receipts)} receipts, every rank count byte-identical to serial"
        if ok
        else "; ".join(bad)
    )
    print(("PASS " if ok else "FAIL ") + f"the np-scaling receipts show rank-invariance: {detail}")
    if not ok:
        failures.append("the np-scaling rank-invariance receipts")


def load_np(name):
    with open(os.path.join(RECEIPTS, f"{name}.json")) as handle:
        return json.load(handle)


def main():
    failures = []
    check_sources(failures)
    gate(failures)
    gate_case_file(failures)
    gate_np_invariance(failures)
    if failures:
        print("FAILED: " + "; ".join(failures))
        return 1
    print("passed")
    return 0


if __name__ == "__main__":
    sys.exit(main())
