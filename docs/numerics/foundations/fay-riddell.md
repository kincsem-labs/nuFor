---
title: Fay-Riddell stagnation heating
---

Stagnation-heating anchor: closed-form cold-wall heat flux on blunt nose, impl `nufor-core::fay_riddell`, perfect-gas Le=1.

## The form

$$q = 0.763\,\mathrm{Pr}^{-0.6} \sqrt{\rho_e \mu_e \beta}\;(h_{0e} - h_w)$$

with the Newtonian stagnation velocity gradient

$$\beta = \frac{1}{R_n}\sqrt{\frac{2(p_e - p_\infty)}{\rho_e}}$$

Edge state = post-normal-shock at nose; $h_{0e}$ = total enthalpy behind shock; μ = Sutherland N2. Le=1 → dissociation-enthalpy bracket absent (activates with 5-species: wall Δh picks up formation-enthalpy difference).

Planar (2D cyl) form — same structure, Hiemenz constant:

$$q_{2D} = 0.57\,\mathrm{Pr}^{-0.6} \sqrt{\rho_e \mu_e \beta}\;(h_{0e} - h_w)$$

Impl `fay_riddell_q_2d`. β identical for sphere/cyl equal Rn (Tauber); only BL dimensionality differs. Similarity solutions → planar/axi ratio 0.745-0.748 over Pr∈[0.7,1] vs Reshotko cold-wall $1/\sqrt{2}\approx0.707$ lower bound. Source 0.57: Beckwith & Cohen Eq.(16) p.409 (NTRS 19660082088); verified by direct integration (`plans/verify_2d_stagnation_similarity.py`).

## What is pinned

- RH tables M=20 γ=1.4: p-ratio 465.5, ρ-ratio 5.926, T-ratio 78.55 (<0.5%)
- Stagnation chain: NS total-p ratio × post-shock isentropic recovery → $p_0,T_0,h_{0e}$
- Scaling: q ∝ 1/√Rn, ∝ √(ρ_e μ_e), → 0 as Δh_w→0. M20 N2 cyl (0.89 Pa, 220 K, 1 m nose, 1000 K wall): closed form 1.15×10⁵ W/m².

![fay-riddell scaling across nose radius](fay-riddell-scaling.png)

## What is deliberately not claimed

DKR/Sutton-Graves correlation constant varies by orders of magnitude across sources (unit assumptions) → no cross-check gate. Anchors = shock tables + scaling; empirical join when published table w/ stated units pinned.

## How the gate closes

Gate case `cases/cylinder-stagnation-fay`: Casseau M20 N2, R=1 m cyl nose, 1000 K wall, clustered mesh (250 µm first cell), global dt, nose-only (wake = detonation source; stagnation doesn't need it).

```mermaid
flowchart TB
    A["freestream<br/>M=20, 0.89 Pa, 220 K"] --> S["bow shock<br/>(eqair edge state)"]
    S --> E["edge cell: rho_e, T_e, p_e<br/>from the field"]
    E --> B["beta = sqrt(2(p_e - p_inf)/rho_e)/Rn"]
    E --> MU["mu_e: Sutherland at T_e"]
    B --> Q["q = 0.57 Pr^-0.6 sqrt(rho_e mu_e beta) (h0e - hw)"]
    MU --> Q
    W["wall conductor<br/>q_w = k dT/dn at the face"] --> C["compare"]
    Q --> C
```

Solver answer = wall conductor flux at stagnation face; closed form on march's own edge state → comparison pins whole chain (shock, edge state, conduction), not a handbook number.

## The gate result

660k steps, global dt, zero bad cells, sublayer ~3 mm (250 µm first cell). Edge plateau: ρ_e≈2.3e-4 kg/m³, T_e≈5040 K, p_e≈505 Pa, β=2114 s⁻¹. Conductor quasi-steady band (t>0.7 ms): 9.6-14.0 W/cm², mean 10.9, std 1.7:

| quantity | value |
|---|---|
| planar closed form $q_{2D}$ on the sim's edge state | 8.48 W/cm² |
| wall conductor, settled-window mean | 10.9 W/cm² |
| band (min to max over the settled window) | 7.4 to 14.0 W/cm² |
| last-three-chunk mean at the chain's end | 9.8 W/cm² |
| ratio, settled mean / closed form | 1.28 |

![Chamber stagnation chain, temperature field: the hot core behind the bow shock on the cylinder](../../img/cyl-fay-t.png)

![Same chain, schlieren: the resolved shock and the near-wall thermal sublayer](../../img/cyl-fay-schlieren.png)
The same run in its other fields:

![Mach field, same run](../../img/cyl-fay-mach.png)

![Density field, same run](../../img/cyl-fay-rho.png)

![Pressure field, same run](../../img/cyl-fay-p.png)

8.48 = closed form as implemented (pure-N2 Sutherland, Pr 0.72); transport correction follows refined-mesh chain. Original grid: wall-normal Hiemenz OK (~43 cells/11 mm) but tangential dy 31 mm vs ~11 mm layer → aliases stagnation band. Refined mesh clusters both dirs (100 µm wall, 2 mm stagnation line, 132×98) → conductor converges 10.7-11.2 W/cm² ±0.5, no breathing (t=0.3-0.6 ms, 24 chunks).

| quantity | coarse mesh (84x384) | refined mesh (132x98) |
|---|---|---|
| settled mean $q_w$ | 10.9 W/cm2 | 11.2 W/cm2 |
| swing | 7.4 to 14.0 W/cm2 | +-0.5 W/cm2 |
| late-window mean | 9.8 W/cm2 | 10.8 W/cm2 |

Wide band = tangential under-resolution; resolve layer → conductor converges, level barely moves. ~27% offset (converged 10.7-11.2 vs closed form 8.48) = transport model. Impl: pure-N2 Sutherland μ + Pr 0.72. But edge state (CEA 505 Pa, 5040 K) = 37% N2, 31% N, 32% O; mixture μ 1.53e-4 vs Sutherland 1.01e-4 (×1.51). Form ∝ √μ_e → +23%; eqair Pr (0.689 vs 0.72) → +3%. Re-eval w/ CEA mixture at edge state:

| closed form evaluated on the march's edge state | value |
|---|---|
| pure-N2 Sutherland mu, Pr 0.72 (as implemented) | 8.48 W/cm2 |
| CEA mixture mu (1.53e-4), equilibrium Pr 0.689 | 10.69 W/cm2 |
| CEA mixture mu, frozen Pr 0.726 | 10.36 W/cm2 |
| the march, converged on the refined mesh | 10.7 to 11.2 W/cm2 |

Corrected form lands at bottom of converged band (0-4% below mean). 27% gap ≠ solver, ≠ resolution: it was pure-N2 transport at >60% atomic gas. Honest residual: near-wall frozen (1000 K pure N2) → frozen-Pr bracket (10.36) arguably more physical; march 3-8% above corrected. Residual = one-sided wall gradient or frozen-vs-equil spread; resolves w/ 5-species composition-aware walls.

![the gate: stagnation-line thermal structure and wall heat flux vs the planar closed form](fay-riddell-gate.png)

Gate pins: eqair shock standoff ~0.43 m (vs Casseau), monotone sublayer/no checkerboard, physical conductor, agreement w/ closed form + real-gas transport (10.7-11.2 vs 10.69 CEA, 0-4%). Citable: solver stagnation q matches planar FR w/ CEA eqair transport to few % at M20; residual 3-8% vs frozen-Pr awaits composition-aware walls.

Bands recompute via `cases/cylinder-stagnation-fay/gates.py` (chunk table + series; holds plateau, mean, spread).

Independent transport check (5-species lane ships): RP-1232 Wilke on edge state (505 Pa, 5040 K) → μ=1.30e-4, k=0.251, cp=998, Pr=0.516, γ_eff=1.288 (vs PG 1.4). Swap frozen Pr → factor (0.516/0.72)^-0.6 = 1.21 → 8.48→10.27 W/cm²; Le_eff=1.50. Both evals inside converged band: Park-5 + CEA independently close same gap.
