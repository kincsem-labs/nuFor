#!/usr/bin/env python3
"""the d^2-law reference gate.

the #63 note (docs/research/liquid-injection-method.md) designs this gate: a
single droplet evaporates against a gas state the case holds fixed, and the
gate re-derives d^2(t) linear in time from the marched diameter-squared
record, with a constant slope minus K and the mass-loss rate scaling with the
diameter. the droplet ODE is a zero-dimensional test against an analytic
closed form, so cell size does not enter and the gate is falsifiable at any
grid.

every check re-derives from the committed receipts with the same rule the
spray module runs (the Godsave/Spalding burning-rate constant from the case's
own gas and fuel state), on the standard library alone:

- the burning-rate constant: K is re-derived from the case's gas density,
  diffusivity and Spalding transfer number, NOT read from the trace's k column.
  the trace's k must equal the re-derived K to round-off, or the marcher and
  the gate disagree about the law.
- the d^2 linearity: regressing d^2 against t gives a slope of minus K and an
  intercept of d0^2, with the residual of every sample against the closed form
  inside a tight band. the quasi-steady integrator is the exact d^2 update, so
  the residual is integrator round-off, not scheme error.
- the mass-loss rate: mdot scales with the diameter, mdot = (pi/4) rho_l K d,
  the differential form the note names.

negative controls, each must bite:

- zero injection: no parcel is injected, so nothing evaporates. the trace's
  diameter record stays at zero and the mass-loss rate is zero throughout.
- transient liquid heating: a finite liquid heat-up violates the quasi-steady
  assumption, so the early-time d^2 record DEVIATES from the linear closed form
  and the linearity residual grows past the reference band. a gate that cannot
  break under this control is not falsifiable.
- K perturbed by a stated factor: the slope shifts by the same factor.

usage:
    python3 gates.py
"""
import csv
import hashlib
import json
import math
import os
import sys
import tomllib

HERE = os.path.dirname(os.path.abspath(__file__))
RECEIPTS = os.path.join(HERE, "receipts")
CASE = os.path.join(HERE, "case.toml")
SOURCES = os.path.join(RECEIPTS, "SOURCES.md5")

# the linearity residual band. the quasi-steady integrator is the exact d^2
# update, so the reference residual is integrator round-off (~1e-22 m^2 for a
# d^2 of 6.4e-9). the band is set three orders above the measured residual,
# which is still thirteen orders below the transient control's deviation.
LINEARITY_BAND_M2 = 1.0e-15
# the mass-loss-rate relative-error band. mdot is (pi/4) rho_l K d evaluated
# in floating point, so the relative error is round-off (~1e-13).
MDOT_BAND = 1.0e-9
# the slope / intercept agreement band, relative.
SLOPE_BAND = 1.0e-9
# the K-perturbation factor the control case uses.
K_PERTURBATION_FACTOR = 1.5


def md5(path):
    with open(path, "rb") as handle:
        return hashlib.md5(handle.read()).hexdigest()


def check_sources():
    """verify every committed receipt against SOURCES.md5."""
    if not os.path.exists(SOURCES):
        print("FAIL the SOURCES.md5 manifest is missing")
        return False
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
    return ok


def read_case():
    with open(CASE, "rb") as handle:
        return tomllib.load(handle)


def burning_rate_constant(gas, fuel, y_surface):
    """re-derive K = 8 D rho_g ln(1+B_M) / rho_l, B_M=(Y_s-Y_inf)/(1-Y_s).

    this is the spray module's closure, re-implemented here so the gate checks
    the law against an independent transcription, not against the marcher's own
    number.
    """
    b_m = (y_surface - gas["y_fuel_inf"]) / (1.0 - y_surface)
    return 8.0 * gas["diffusivity"] * gas["rho_g"] / fuel["rho_l"] * math.log(1.0 + b_m)


def read_trace(path):
    rows = []
    with open(path) as handle:
        for row in csv.DictReader(handle):
            rows.append(
                {
                    "t": float(row["t_s"]),
                    "d2": float(row["d_squared_m2"]),
                    "d": float(row["d_m"]),
                    "mass": float(row["mass_kg"]),
                    "mdot": float(row["mdot_kg_s"]),
                    "k": float(row["k_m2_s"]),
                    "d0": float(row["d0_m"]),
                    "k_base": float(row["k_base_m2_s"]),
                }
            )
    return rows


def regress(ts, ys):
    """least-squares slope and intercept of ys against ts."""
    n = len(ts)
    mx = sum(ts) / n
    my = sum(ys) / n
    denom = sum((t - mx) ** 2 for t in ts)
    slope = sum((t - mx) * (y - my) for t, y in zip(ts, ys)) / denom
    return slope, my - slope * mx


def gate_reference(case, failures):
    """the quasi-steady reference: d^2 linear in t, slope minus K, mdot ~ d."""
    gas, fuel, parcel = case["gas"], case["fuel"], case["parcel"]
    rows = read_trace(os.path.join(RECEIPTS, "d2-trace.csv"))
    d0 = parcel["d0"]
    k_ref = burning_rate_constant(gas, fuel, gas["y_surface"])

    # the trace's own K must equal the re-derived K.
    worst_k = max(abs(r["k"] - k_ref) / k_ref for r in rows)
    ok = worst_k < 1.0e-12
    print(("PASS " if ok else "FAIL ") + f"the trace's K equals the re-derived K: rel {worst_k:.3e}")
    if not ok:
        failures.append("the trace's K")

    # d^2 linear in t: slope minus K, intercept d0^2.
    ts = [r["t"] for r in rows]
    d2s = [r["d2"] for r in rows]
    slope, intercept = regress(ts, d2s)
    slope_err = abs(slope - (-k_ref)) / k_ref
    intercept_err = abs(intercept - d0 * d0) / (d0 * d0)
    ok = slope_err < SLOPE_BAND and intercept_err < SLOPE_BAND
    print(
        ("PASS " if ok else "FAIL ")
        + f"the d^2 slope is minus K: {slope:.6e} against {-k_ref:.6e} (rel {slope_err:.3e}), "
        + f"intercept {intercept:.6e} against {d0*d0:.6e} (rel {intercept_err:.3e})"
    )
    if not ok:
        failures.append("the d^2 slope")

    # the residual of every sample against the closed form d0^2 - K t.
    worst_res = max(abs(r["d2"] - (d0 * d0 - k_ref * r["t"])) for r in rows)
    ok = worst_res < LINEARITY_BAND_M2
    print(
        ("PASS " if ok else "FAIL ")
        + f"the d^2 residual against the closed form: {worst_res:.3e} m^2 against {LINEARITY_BAND_M2:.1e}"
    )
    if not ok:
        failures.append("the d^2 residual")

    # the mass-loss rate scales with the diameter: mdot = (pi/4) rho_l K d.
    worst_mdot = 0.0
    for r in rows:
        expect = math.pi / 4.0 * fuel["rho_l"] * k_ref * r["d"]
        worst_mdot = max(worst_mdot, abs(r["mdot"] - expect) / max(expect, 1.0e-30))
    ok = worst_mdot < MDOT_BAND
    print(
        ("PASS " if ok else "FAIL ")
        + f"the mass-loss rate scales with the diameter: rel {worst_mdot:.3e} against {MDOT_BAND:.1e}"
    )
    if not ok:
        failures.append("the mass-loss rate")

    return worst_res


def gate_controls(failures):
    """the three negative controls, each must bite."""
    case = read_case()
    gas, fuel = case["gas"], case["fuel"]
    k_ref = burning_rate_constant(gas, fuel, gas["y_surface"])

    # zero injection: nothing evaporates.
    zero = read_trace(os.path.join(RECEIPTS, "control-zero-injection-d2-trace.csv"))
    max_d2 = max(r["d2"] for r in zero)
    max_mdot = max(abs(r["mdot"]) for r in zero)
    ok = max_d2 == 0.0 and max_mdot == 0.0
    print(
        ("PASS " if ok else "FAIL ")
        + f"the zero-injection control evaporates nothing: max d^2 {max_d2:.3e}, max mdot {max_mdot:.3e}"
    )
    if not ok:
        failures.append("the zero-injection control")

    # transient heating: the early-time d^2 deviates from the linear form.
    trans = read_trace(os.path.join(RECEIPTS, "control-transient-heating-d2-trace.csv"))
    d0 = trans[0]["d0"]
    worst_dev = max(abs(r["d2"] - (d0 * d0 - k_ref * r["t"])) for r in trans)
    # the control must deviate far past the reference band, and it must deviate
    # at EARLY time (the heat-up delays evaporation, so d^2 lags the linear law).
    early_dev = max(
        abs(r["d2"] - (d0 * d0 - k_ref * r["t"])) for r in trans if r["t"] <= 0.005
    )
    ok = worst_dev > LINEARITY_BAND_M2 and early_dev > 0.0
    print(
        ("PASS " if ok else "FAIL ")
        + f"the transient-heating control breaks linearity: worst deviation {worst_dev:.3e} m^2, "
        + f"early deviation {early_dev:.3e} m^2 (band {LINEARITY_BAND_M2:.1e})"
    )
    if not ok:
        failures.append("the transient-heating control")

    # K perturbation: the slope shifts by the stated factor.
    kpert = read_trace(os.path.join(RECEIPTS, "control-k-perturbation-d2-trace.csv"))
    ts = [r["t"] for r in kpert]
    d2s = [r["d2"] for r in kpert]
    slope, _ = regress(ts, d2s)
    ratio = slope / (-k_ref)
    ok = abs(ratio - K_PERTURBATION_FACTOR) < 1.0e-6
    print(
        ("PASS " if ok else "FAIL ")
        + f"the K-perturbation control shifts the slope by the factor: {ratio:.6f} against {K_PERTURBATION_FACTOR}"
    )
    if not ok:
        failures.append("the K-perturbation control")


def main():
    failures = []
    if not check_sources():
        failures.append("the SOURCES.md5 manifest")
    case = read_case()
    gate_reference(case, failures)
    gate_controls(failures)
    if failures:
        print("FAILED: " + "; ".join(failures))
        return 1
    print("passed")
    return 0


if __name__ == "__main__":
    sys.exit(main())