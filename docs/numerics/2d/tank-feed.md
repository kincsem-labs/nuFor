---
title: Propellant tank blowdown
---

Engine starts against finite vapour: tank empties as injector drinks; pressure falls; chamber answer changes mid-run. Page: blowdown coupling: tank law, march wiring, gate.

## The law

Rigid vessel `V`, vapour rho/T, injector area `A`, downstream `p_down`. Flux depends on regime. Chamber below tank p → choked, flux from tank state alone:

```
flux = rho * sqrt(gamma * R * T) * (2 / (gamma + 1))^((gamma + 1) / (2 (gamma - 1)))
```

Chamber catches up → expansion ratio < critical → unchoked (standard orifice relation). Transition smooth. Tank state evolves:

```
dm    = flux * A * dt
rho'  = rho - dm / V
T'    = T * (rho'/rho)^(n - 1)
```

`n` = polytropic index (1 isothermal, γ adiabatic). T relation → `p/ρⁿ` constant of motion; gate checks it every step. Drawn mass ≡ level drop by construction (seam can't manufacture mass).

## Wiring

The `physics.tank_feed` case stanza switches the coupling on:

```toml
[physics.tank_feed]
volume = 0.00025
rho0 = 120.0
t0 = 300.0
polytrope = 1.15
r_gas = 518.3
```

Injector area from `boundaries.injector_area` (shared with chamber mass-flow → same number both seams). Per step: average chamber-side p over inflow column → step tank → mirror stagnation state into west-face ghost. Chamber state follows a decaying, not constant, reservoir. Omit stanza → historic constant.

Marched case: `cases/tank-feed` (chamber-throat geom+seed, 40×16, 1530 steps).

## What the marched case shows

Reservoir: 1.86588e7→1.32552e7 Pa (−29%), delivered 7.716e-3 of 3.0e-2 kg (25.7%) in 322 s. Choked 428 steps, unchoked 1102 (chamber p rose toward falling tank p). Law handles both; gate adjudicates regime from recorded p, not assumed.

| quantity | value |
|---|---|
| marched steps | 1530 |
| initial tank pressure | 1.86588e7 Pa |
| final tank pressure | 1.32552e7 Pa |
| initial tank density | 120.0 kg/m3 |
| final tank density | 89.1358 kg/m3 |
| mass drawn | 7.716061e-3 kg |
| reservoir fill | 3.0e-2 kg |
| fraction drained | 25.7 % |
| choked steps | 428 of 1530 |
| unchoked steps | 1102 of 1530 |
| achieved flux against the replay | 1.8e-13 relative, worst step |
| polytropic invariant error | 2.3e-15 relative |

## The gate

`cases/tank-feed/gates.py` replays law independently (outside solver), driven by recorded p + dt sequence, compares row-by-row:

- flux each step vs prescribed regime (roundoff)
- tank p/ρ vs replay every row
- drawn mass = level drop
- polytropic invariant holds
- record starts at declared state (no mass drawn); damaged first row caught
- reservoir actually drained

Gate reads committed `cases/tank-feed/record/` (CI-runnable w/o 5-min march); local march refreshes record, gate uses the fresh record when present.

Failed tank step ends run (nonzero exit + printed time). Previously swallowed → reservoir pumped unsuppliable mass; now surfaces.

## See also

- [[numerics/2d/chamber-throat|Chamber to throat]]
- [[numerics/2d/combustion|H2/O2 combustion]]
- [[numerics/2d/film-injection|Blown-in film injection]]
- [[verification/index|Verification index]]
