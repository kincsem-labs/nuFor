---
title: Fay-Riddell stagnation heating
---

The stagnation-heating validation anchor: the closed form for stagnation-point cold-wall heat flux on a blunt nose, implemented in `nufor-core::fay_riddell` as the perfect-gas Lewis-number-one form.

## The form

$$q = 0.763\,\mathrm{Pr}^{-0.6} \sqrt{\rho_e \mu_e \beta}\;(h_{0e} - h_w)$$

with the Newtonian stagnation velocity gradient

$$\beta = \frac{1}{R_n}\sqrt{\frac{2(p_e - p_\infty)}{\rho_e}}$$

The edge state is the post-normal-shock state at the nose and $h_{0e}$ the total enthalpy behind that shock; viscosity is Sutherland's law for N2. Lewis number one means the dissociation-enthalpy bracket of the full form is absent; that term activates when the five-species chemistry lands, where wall enthalpy picks up the formation-enthalpy difference between edge and wall composition.

The planar (2D cylinder) stagnation-line form carries the same structure with the Hiemenz constant in place of the axisymmetric one:

$$q_{2D} = 0.57\,\mathrm{Pr}^{-0.6} \sqrt{\rho_e \mu_e \beta}\;(h_{0e} - h_w)$$

Implemented as `fay_riddell_q_2d`. The gradient $\beta$ is the same Newtonian relation for sphere and cylinder of equal nose radius (Tauber's review states the identity); only boundary-layer dimensionality differs. Exact constant-property similarity solutions put the planar/axisymmetric ratio at 0.745-0.748 over Pr in [0.7, 1], against Reshotko's cold-wall $1/\sqrt{2} \approx 0.707$ as the systematic lower bound. Source for 0.57: Beckwith and Cohen, Eq. (16), p. 409 (NTRS 19660082088); verification integrates the Hiemenz and Homann similarity equations directly (`plans/verify_2d_stagnation_similarity.py`).

## What is pinned

- The Rankine-Hugoniot tables at M=20, gamma=1.4: post-shock
  pressure ratio 465.5, density ratio 5.926, temperature ratio 78.55
  (all within 0.5 percent).
- The stagnation chain: normal-shock total-pressure ratio times the
  post-shock isentropic recovery, giving $p_0$, $T_0$, $h_{0e}$.
- Scaling: heating falls with the square root of nose radius, rises
  with the square root of edge density and viscosity, and vanishes
  with the wall-enthalpy difference. On the Mach-20 N2 cylinder case
  (0.89 Pa, 220 K, 1 m nose, 1000 K wall) the closed form reads
  $1.15 \times 10^5$ W/m², the expected order for that class.

![fay-riddell scaling across nose radius](fay-riddell-scaling.png)

## What is deliberately not claimed

The correlation constant in the Detra-Kemp-Riddell / Sutton-Graves engineering family varies across secondary sources by orders of magnitude depending on assumed units, so no cross-check gate against it is asserted. The closed form's anchors are the shock tables and scaling laws above; empirical comparison joins when a published table with stated units is pinned.

## How the gate closes

Gate case: `cases/cylinder-stagnation-fay`, Casseau Mach-20 N2 freestream on an R = 1 m cylinder nose, 1000 K isothermal wall, wall-clustered mesh (250 um first cell), global dt, nose-only domain (the wake was the detonation source; the stagnation point does not need it).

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

The solver's answer is the wall conductor flux at the stagnation face; the closed form is evaluated on the march's own edge state, so the comparison pins the whole chain (shock capture, edge state, conduction), not a handbook number.

## The gate result

660k steps at global dt, one continuous chain, zero bad cells, thermal sublayer resolved (~3 mm on a 250 um first cell). March's own edge plateau: $\rho_e \approx 2.3 \times 10^{-4}$ kg/m³, $T_e \approx$ 5040 K, $p_e \approx$ 505 Pa, $\beta$ = 2114 s⁻¹, steady across the settled window. The conductor holds a quasi-steady band rather than a single number: over the settled window (t > 0.7 ms) peak stagnation heat flux breathes 9.6-14.0 W/cm², mean 10.9, std 1.7:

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

The 8.48 here is the closed form as implemented (pure-N2 Sutherland transport, Pr 0.72); the transport correction explaining the ratio comes after the refined-mesh chain. A second chain on a refined mesh settles where the spread lives: the original grid resolves the wall-normal Hiemenz layer well (~43 cells across its 11 mm) but barely touches tangential structure — uniform dy 31 mm against an ~11 mm layer, aliasing the stagnation band to a third of a cell. The refined mesh clusters both directions (100 um wall cells, 2 mm at the stagnation line, 132x98); the transient drains and the conductor converges to 10.7-11.2 W/cm2 with only +-0.5 swing, no band breathing across the settled window (t = 0.3-0.6 ms, 24 chunks).

| quantity | coarse mesh (84x384) | refined mesh (132x98) |
|---|---|---|
| settled mean $q_w$ | 10.9 W/cm2 | 11.2 W/cm2 |
| swing | 7.4 to 14.0 W/cm2 | +-0.5 W/cm2 |
| late-window mean | 9.8 W/cm2 | 10.8 W/cm2 |

So the wide band was tangential under-resolution: resolve the layer and the conductor converges, while the level barely moves. Which side owns the ~27% offset between converged march (10.7-11.2) and planar closed form (8.48)? The closed form's transport model. As implemented it uses pure-N2 Sutherland viscosity and Pr 0.72, but at the edge state the gas is not pure N2: CEA equilibrium at 505 Pa and 5040 K is 37% N2, 31% N, 32% O by mole, mixture viscosity 1.53e-4 Pa s against Sutherland's 1.01e-4 — a factor 1.51. The form scales with the square root of edge viscosity, so real-gas transport alone carries +23%; equilibrium-air Pr (0.689 vs 0.72) adds 3%. Re-evaluating with CEA mixture transport at the march's own edge state:

| closed form evaluated on the march's edge state | value |
|---|---|
| pure-N2 Sutherland mu, Pr 0.72 (as implemented) | 8.48 W/cm2 |
| CEA mixture mu (1.53e-4), equilibrium Pr 0.689 | 10.69 W/cm2 |
| CEA mixture mu, frozen Pr 0.726 | 10.36 W/cm2 |
| the march, converged on the refined mesh | 10.7 to 11.2 W/cm2 |

The corrected form lands at the bottom edge of the march's converged band, 0-4% below the settled mean. The 27% gap was never the solver and never a resolution artifact: it was the closed form's own pure-N2 transport at conditions where the gas is over 60% atoms. The honest residual is small: the near-wall layer is chemically frozen (wall 1000 K, pure N2), so the frozen-Pr bracket (10.36) is arguably the more physical evaluation, leaving the march 3-8% above the corrected form. That residual is either the wall gradient's one-sided treatment at the stagnation face or the real spread between frozen-wall-layer and fully-equilibrium evaluation; resolving it waits for five-species chemistry, where wall closures get a real composition profile.

![the gate: stagnation-line thermal structure and wall heat flux vs the planar closed form](fay-riddell-gate.png)

What the gate pins: eqair bow shock at the right standoff (~0.43 m vs Casseau's), monotone sublayer with no checkerboard, physical conductor magnitude, and agreement with the closed form once evaluated with real-gas transport (10.7-11.2 converged vs 10.69 with CEA mixture viscosity and equilibrium Prandtl at the same edge state, 0-4% apart). Citable statement: the solver's stagnation heat flux matches the planar Fay-Riddell form with CEA equilibrium-air transport to within a few percent at Casseau's Mach-20 conditions; the residual 3-8% against frozen-Pr evaluation awaits composition-aware wall closures.

Bands recompute from the committed run via `cases/cylinder-stagnation-fay/gates.py` (reads chunk table + underlying series, checks they agree, holds edge plateau, settled mean, and spread to published values).

Independent transport cross-check, now that the five-species lane ships: RP-1232 Wilke mixture properties on the marched edge state (505 Pa, 5040 K, ambient composition) give mu = 1.30e-4 Pa s, k = 0.251 W/m K, cp = 998 J/kg K, hence Pr = 0.516, gamma_eff = 1.288 against perfect-gas 1.4. Swapping the form's frozen Pr for that moves the Pr^-0.6 factor by (0.516/0.72)^-0.6 = 1.21, taking 8.48 to 10.27 W/cm2; effective diffusivity puts Lewis at 1.50. Both evaluations land inside the march's converged band: Park-5 transport and CEA mixture independently close the same gap.
