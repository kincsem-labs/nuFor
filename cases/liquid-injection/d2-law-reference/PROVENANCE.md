# d^2-law reference case provenance

## Method anchor

Design and binding authority: `docs/research/liquid-injection-method.md`
(PR #63, merged), section "Gate design / d^2-law reference case". The note
scopes this case as a zero-dimensional droplet evaporation reference: a single
parcel evaporates against a gas state the case holds fixed, the gate
re-derives d^2(t) linear in time with slope minus K, and cell size never
enters. This case implements that design; the code it exercises is
`crates/nufor-core/src/spray.rs` (the `spray` module), which carries the d^2
law, the TAB breakup oscillator, and the two-way coupling surface.

## What the case is

| key | value | role |
|---|---|---|
| schema | droplet schema v1 | `crates/nufor-config/src/droplet.rs` |
| gas | rho 1.2 kg/m3, T 1200 K, p 101325 Pa, quiescent | held fixed for the whole march |
| fuel | rho_l 800, L 4.0e5, cp_l 2400 J/(kg K) | representative light hydrocarbon |
| parcel | d0 = 8.0e-5 m, at boiling point | the quasi-steady start |
| march | 0.020 s, dt = 1.0e-5 s, sample 1.0e-3 s | 2000 steps |
| burn-out time | d0^2 / K = 38.5 ms | the window stays in the linear regime |

The fuel and gas are the representative light hydrocarbon and hot quiescent
oxidizer the `spray` module's own unit tests use, so the case and the module
agree on the physics.

## The burning-rate constant, derived

The note gives two equations and no explicit K closure:

```
d^2(t) = d0^2 - K t                    (the square law)
mdot = (pi/4) rho_l K d                (the differential mass-loss form)
```

The module's closure is the classical Godsave/Spalding sphere law,

```
K = 8 (D_G rho_G / rho_l) ln(1 + B_M),   B_M = (Y_s - Y_inf) / (1 - Y_s)
```

and this is self-consistent with the note's two equations. The derivation:
substituting K into the note's differential form and equating it to the
Stefan-flow sphere law

```
mdot = 2 pi rho_G D_G d ln(1 + B_M)
```

gives `(pi/4) rho_l K d = 2 pi rho_G D_G d ln(1 + B_M)`, hence

```
K = 8 rho_G D_G ln(1 + B_M) / rho_l.
```

Differentiating the square law with `m = (pi/6) rho_l d^3` gives
`(pi/2) rho_l d^2 ddot = -2 pi rho_G D_G d ln(1 + B_M)`, so
`d(d^2)/dt = -K` with exactly this K. The gate re-derives K from the case's
gas and fuel state independently (`gates.py`'s `burning_rate_constant`), so
the reference checks the law against an independent transcription, not against
the marcher's own number. The note is explicit that this gate "checks the
law, not a tabulated K": matching a published K is a separate number gate that
needs nuFor's gas transport validated first. No number here is tuned.

## The integrator is the exact d^2 update

The quasi-steady path of `step_evaporation` advances `d^2_new = d^2 - K dt`,
which is the closed form itself, not a discretization of it. The reference
residual against `d0^2 - K t` is therefore integrator round-off (measured
6.5e-22 m^2), not scheme error. The gate's linearity band (1e-15 m^2) is set
three orders above the measured residual and thirteen orders below the
transient control's deviation, so the band separates the two honestly.

## The negative controls, and how each bites

| control | case | what it must show | measured |
|---|---|---|---|
| zero injection | `controls/zero-injection.toml` | nothing evaporates | d^2 and mdot exactly 0 throughout |
| transient heating | `controls/transient-heating.toml` | early-time d^2 deviates from linear | deviation 2.56e-9 m^2, 10^6x the band |
| K perturbed | `controls/k-perturbation.toml` | slope shifts by the factor | ratio 1.500000 against 1.5 |

The transient control is the sensitivity probe the note names: "a finite
liquid heat-up violates the quasi-steady assumption, so the linearity residual
must grow past tolerance. A gate that cannot break under that control is not
falsifiable." The parcel starts cold (300 K, below the 400 K boiling point) and
must heat up before it evaporates, so its d^2 lags the linear law at early
time.

## The transient-heating heat-up model (a stated simplification)

The heat-up is a parameter-free energy balance, not a validated transient
heating closure: the convective power the quasi-steady law would spend on
latent heat (`mdot L`) is redirected into the liquid's sensible heat while the
droplet is below its boiling point,

```
dT/dt = mdot L / (m cp_l) = (3/2) K L / (d^2 cp_l).
```

It is a sensitivity probe: it makes the early-time d^2 deviate from the linear
closed form, which is all the control needs to do to prove the gate is
falsifiable. It is not a claim about finite-rate heat-up physics, and no
number in it is tuned to make the control bite.

## The deviation from the note's file names

The note sketches the gate files as `cases/d2-law-reference/gates.py` and
`cases/engine-injection/gates.py`. The dispatch brief puts both cases under
`cases/liquid-injection/**`, so this case lives at
`cases/liquid-injection/d2-law-reference/` and the composed case at
`cases/liquid-injection/engine-injection/`. The subdir names keep the note's
intent; the deviation is a path change, not a physics change.

## Reproducibility

`receipts/SOURCES.md5` carries the md5 of every committed artifact. The gate
verifies the manifest first, so a receipt cannot drift away from the march
that produced it without the gate noticing. The receipts were produced by
`cargo run -p nufor-core --example d2_law_gate -- <case.toml>` on the toolchain
pinned by the workspace (Rust 1.100.0); the march is deterministic (the
quasi-steady d^2 update is a closed-form recurrence), so re-running reproduces
the committed bytes.

## Wall time

The reference march (2000 steps) and all three control marches run in well
under a second of compute each; the whole gate, including the receipt manifest
check, runs in a fraction of a second. No long-march supervision was needed.