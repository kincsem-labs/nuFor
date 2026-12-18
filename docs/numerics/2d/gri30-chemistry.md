---
title: GRI-Mech 3.0 chemistry
---

The methane lane: GRI-Mech 3.0's 53 species and 325 reactions, four-parameter Troe falloff, equilibrium-constant reverse rates, Cantera's third-body convention followed exactly. Tables are generated, never transcribed; verification is reaction-by-reaction against Cantera plus a full ignition-parcel march. Sources below; figures regenerate byte-for-byte via `bash cases/chemistry/regen-figures.sh`.

## Structure

| file | role |
|---|---|
| crates/nufor-core/tools/generate_gri30_tables.py | generator (walks mechanism yaml under Cantera 3.2.0; pins mechanism checksum first) |
| src/gri30_generated.rs | generated tables (checked in; build needs no Python/Cantera) |
| src/gri30_mechanism.rs / gri30_reversible.rs | interface / rates of progress |
| src/gri30_thermo.rs / troe.rs | NASA-7 polynomials / falloff broadening |

Three reaction kinds, kept apart: plain Arrhenius ($k = A T^n e^{-E/RT}$), three-body (collider bath multiplies), falloff (blends high/low-pressure limits through a broadening function). Troe follows Cantera's form exactly: central factor

$$F_{\mathrm{cent}}(T) = (1-a)e^{-T/T_3} + a\,e^{-T/T_1} + [e^{-T_2/T}]$$

third term added not multiplied; widened by Blanchard-Roscoe with $w_0 = \log_{10} F_{\mathrm{cent}}$, $l_{pr} = \log_{10} p_r$:

$$c_c = -0.4 - 0.67 w_0, \quad n_n = 0.75 - 1.27 w_0, \quad f_1 = \frac{l_{pr}+c_c}{n_n - 0.14(l_{pr}+c_c)}, \quad F = 10^{w_0/(1+f_1^2)}$$

then $k = k_\infty \frac{p_r}{1+p_r} F$ with $p_r = [M] k_0 / k_\infty$. Cantera's floors on both logarithms are honoured, so agreement holds across the whole range, not just near crossover. Short parameter lists drop unused terms; no-broadening reactions fall back to plain Lindemann.

Reversibility comes from the equilibrium constant built from the same NASA-7 Gibbs functions as enthalpy (no second fit): $K_p = \exp(-\Delta G^\circ/RT)$, $K_c = K_p (p^\circ/RT)^{\Delta\nu}$. Unit care: Cantera's mole/litre concentration basis equals kmol/m³ numerically, so the constant transfers without a factor; the mol/m³ shift is $\Delta\nu \ln 1000$, carried as a separate named function. Colliders are excluded from stoichiometry: they cancel from both sides, so counting them would bias every $K_c$ the reaction touches.

## Third bodies

Generic `'M'`: every species contributes its concentration times an efficiency (default one if unlisted); named collider: only that species, efficiency one, everyone else zero. Both branches share one bath — required, because a colliderless reverse would move the collider instead of conserving it and break detailed balance for every three-body reaction. Generated tables carry per-reaction efficiency lists plus a default (one generic, zero named), so both cases fall out of the same summation without a special case. Example pair coexisting in one mechanism: `H + O2 + AR <=> HO2 + AR` vs `H + O2 + M <=> HO2 + M`.

## Verification

Checked against Cantera reaction by reaction, not on summary numbers:

- net rates of progress: all 325 reactions at five state combinations (800 K/1 atm to 3200 K/10 atm) against a fixture generated directly from Cantera
- equilibrium constants from the NASA-7 polynomials vs Cantera's, every sampled reaction (catches coefficient or stoichiometry transcription errors)
- Troe broadening factors over a table of temperatures and reduced pressures covering the falloff set
- third-body structure tests: named draws only itself; doubling the bath doubles the net rate, which only happens if both branches see the same bath

![net rates of progress this mechanism computes against cantera's own](../../img/gri30-net-rates-vs-cantera.png)

Each point is one reaction in one of the five mixtures, magnitude plane, log axes: rates span forty orders of magnitude and every point lies on the diagonal.

![relative difference against cantera for every reaction and mixture](../../img/gri30-cantera-agreement.png)

Most agree to the last bit of a double (axis floor stands in). Twelve reactions rise above $10^{-14}$, worst $5.5\times10^{-13}$: the equilibria-sensitive reverse rates, where the smallest polynomial discrepancy accumulates.

![the troe broadening factor against reduced pressure](../../img/gri30-troe-broadening.png)

Plain falloff blends smoothly (broadening one by definition); Troe reactions bend sharply away from crossover — exactly where a lean flame's kinetics live and where smooth approximations are furthest off.

![third-body bath for a generic collider and a named collider](../../img/gri30-third-body-bath.png)

Same mixture, two panels: generic spreads the bath over nine species (two majors supply ~three quarters); named concentrates it in one. These tests caught the mechanism's largest bookkeeping defect: default efficiency read as one unconditionally while named-collider reactions folded the collider into their own stoichiometry — Cantera differs in exactly those two places, and the affected reactions include the hydrogen branch a methane flame's earliest chemistry depends on.

## Marching a parcel

Rate agreement checks the mechanism; burning something checks the kinetic chain, thermodynamics, and energy coupling together — a mechanism can reproduce every frozen-state rate and still integrate to the wrong flame. A zero-dimensional parcel makes that check possible: 1 kg gas, rigid vessel, no losses, no geometry, Cantera's own reactor as trajectory oracle. Case: `cases/chemistry/gri30-stoich-ignition/` — stoichiometric CH4/air at 2000 K, 1 atm, horizon 2 ms, samples every 2 µs, max step 0.5 µs; `nufor ignite <case.toml>` writes trace + summary beside the case file.

Cost note: each Newton iteration assembles its Jacobian by forward differences (one rate evaluation per species per iteration), so runs over long cool induction periods are expensive by construction; shorten the horizon rather than assume slow chemistry. Nothing downstream adjusts fitted rates. Cooler starts follow the same physics, slower: no ignition at all at 1000 K over a full second; 43 ms at 1200 K, where our march gives 43.251 ms against Cantera's 43.35 ms (-0.23%) over 2,361,362 steps (`cases/chemistry/gri30-stoich-ignition-1200k/`; scan re-checkable via `tools/scan_ignition_delays.py`).

![the parcel's temperature history against cantera's own reactor](../../img/gri30-ignition-temperature.png)

Grey: Cantera; orange: marched. Outside the flash the curves coincide to a few thousandths of a kelvin; through the flash the march lags, peaking at a 281 K gap before catching up — the price of a fixed backward-Euler step through a stiff event, not a mechanism error.

![the major species histories against cantera's](../../img/gri30-ignition-species.png)

Five burn-carrying species, Cantera underneath: fuel and oxygen fall as CO2 and water climb; both sets trace the same path.

![the temperature error through the burn](../../img/gri30-ignition-error.png)

Log axis, marched step and one 4x coarser. Median error 0.003 K; eighteen of ~1000 sampled points exceed 10 K, all inside the first 64 µs. Away from the flash the settled state agrees regardless of step (property of the chemistry, not the integrator); inside the flash the coarse run departs >100 K while the fine stays below the same scale — error there is step-controlled.

Settled parcel, both reactors taken at the same instant (end of march, not each one's last sample):

| Quantity | nuFor | Cantera 3.2 | Difference |
| --- | --- | --- | --- |
| Final temperature | 3022.5617 K | 3022.5616 K | 0.0001 K |
| Final pressure | 165516.777 Pa | 165516.768 Pa | 0.010 Pa |

A tenth of a milliKelvin on a methane-flame equilibrium temperature, with no fitted constants anywhere in the chain.

Two details decide convergence: the Jacobian is scaled by step size (the residual is state minus evolved state over that step; unscaled solves are ill-conditioned exactly where stiffness peaks), and finite differences are relative, skipping species with no measurable mass (an absolute epsilon on a vanishing radical fabricates one the chemistry then reacts with). Found by watching a convergent-looking march refuse to light.

## What is not wired yet

Tables, thermo, rates, falloff complete and verified; a case selects `gri30` and marches a parcel today. A flame on a grid cannot yet: the nine-species hydrogen lane owns the combustion closure with a fixed species count through state vectors, closure, and transport (~170 call sites), and a parcel has no transport, grid, or boundaries. Groundwork is separable and in place: transport routines take slices and a species count (reproduce the legacy nine-species table bit-for-bit, six tests over six properties); the thermodynamic closure works over slices and matches the hydrogen lane bit for bit; the scheme interface selects mechanisms without a branch at every call site.

## Numbers provenance

Thermodynamic coefficients: `tools/gen_gri30_thermo.py`; transport: `tools/gen_gri30_transport.py`; Cantera reference fixtures: `tools/gen_gri30_netrates.py`, `tools/gen_gri30_eqfixture.rs`-generated; oracle trace: `tools/gen_ignition_reference.py`. Reaction figures drawn by `cases/chemistry/figures.py` from what `crates/nufor-core/examples/gri30_verification.rs` prints; ignition figures by `cases/chemistry/ignition_figures.py` from the crate's written trace. `bash cases/chemistry/regen-figures.sh` regenerates the crate csv, replots both figure families, and writes them where this page reads them — byte-for-byte identical.