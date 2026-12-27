---
title: "Diagnosis: the reflected-ghost wall Riemann pump at Mach 22 (since fixed)"
---

Scope: the cut-cell lane's wall Riemann pump overreading near-wall cells at hypersonic Mach (rung 11's open defect):

| quantity | unfixed | reference |
|---|---|---|
| stagnation Cp (160 cells) | 3.91-3.99 | physical ~1.7-1.9 |
| C_A (160 cells) | 1.86-1.91 | Newtonian 0.603 |
| field destruction | within 700 steps at 640 cells | n/a |

RESOLVED: candidate 1 from (b) shipped as the supersonic-wall branch in `cutcell_march.rs` (wall-frame normal speed above local sound speed switches the EB wall to the exact slip flux `(0, p n, 0)`), plus an h-box donor cap limiting redistribution to the post-shock layer. After the fix: pump ratio exactly 1.0 at every Mach 2-22 (`cases/wallpump/gate.json`); Mach 22 capsule peaks 822 Pa vs Rayleigh-pitot 624 Pa, ratio 1.32 (`cases/capsule-peak-q/gate-mach22-fixed.json`). Recipe below still demonstrates the unfixed branch.

## (a) Mechanism, traced in code

### Which BC constructs the ghost state

Built entirely in `crates/nufor-core/src/cutcell_march.rs`, pass 1 of `advance2d_axi_cut`:

- Lines 225-271: for every cut cell with `cut.eb_len[k] > 0`, rotate the cell state into the wall-local frame via EB normal `(enx, eny) = (-cut.eb_nx[k], -cut.eb_ny[k])` (227): `un = u·en + v·en`, `ut` tangential (228-229).
- Ghost ("right") mirrors normal velocity, copies the rest (230-257): `wr = FacePrim { rho: rho[k], u: -un, v: ut, p: p_wall, a: a_wall, e: e_wall }` vs interior `wl` with `u: +un`. Same rho/p/e; only normal velocity flips.
- Line 265 solves the pair with `crate::hllc2d::hllc_flux(gamma, wl, wr, 0)`; 266-270 fold flux into divergence times `dt * cut.eb_len[k]`, outward-positive like open faces (276: `drho[k] = (-mass_f - wmass) / vol`).

So the wall is NOT the exact inviscid slip `(0, p·n, 0)`; that form was tried and rejected (docs 12-14; comment 217-223) because it rings and collapses dt. The reflected-ghost HLLC pair is deliberate: its dissipation is load-bearing.

### What goes wrong at high Mach

`crates/nufor-core/src/hllc2d.rs:86-88` gives the PVRS star pressure for this mirror pair:

```
p_star = 0.5(pl + pr) - 0.5 (un_r - un_l) rho_bar a_bar
       = p - un * rho * a          (since pl = pr = p, un_r = -un_l = -un)
```

At Mach 22 the post-shock near-wall cell carries large post-normal-shock `un ≈ u∞ cosθ` and strong compression:

1. `rho·a·un` is huge, so `p_star ≫ p`.
2. `ql`/`qr` (89-98) exceed 1; wave speeds `sl, sr` (99-100) widen.
3. The contact `sstar` (102) and star-region momentum flux route the inflated `p_star`-scale momentum back into the cell via `wmx/wmy` (268-269).

The two states differ only in `un` sign, a symmetric collision whose physical answer is `p_star → p_wall` with zero mass/energy flux. The HLLC PVRS estimate with supersonic `|un|/a` instead approaches the RAM scale `rho u²`, not static pressure. Receiving `dt · A_eb · (ρ u_n²-scale momentum flux)` every global step pumps near-wall cut cells toward stagnation/ram pressure ≈ 2x physical once SRD shares the post-shock compression. Hence measured Cp ≈ 2x physical.

| element | role | evidence |
|---|---|---|
| divergence divide `(...)/vol` (276-279) | amplifier, not root cause: multiplies pumped wall impulse by `1/α_V` on small cut cells | n/a |
| pass-2 SRD (303+) | spreads overpressure along the flank by averaging the pumped state across the 9-15-cell neighborhood straddling the 1-2-cell shock layer | >10⁴ negative densities at 640 cells |
| H-box donor cap (`hbox_redist.rs`, max donor distance 2) | limits the straddle but not the pump | n/a |
| viscous lane `cutcell_viscous.rs:242-295` | not implicated: one-sided SDF-distance derivatives (shear `-ut/dist`, Fourier `-k(T_cell - T_wall)/dist`), dissipates correctly | overpressure originates in the inviscid EB flux |

## (b) Candidate fixes, ranked

1. **Wall-pressure-clamped ghost (SHIPPED).** Keep the reflected-ghost pair for dissipation, but bound the star pressure at the source: after rotating to the wall frame, clip pair normal velocities to small slip (|un| ≤ ε·a_wall, e.g. ±0.05·a) before `hllc_flux`, or evaluate exact slip flux `(0, p n, 0)` blended with Rusanov/HLL so `p_star ≲ p`. Bounding `un_r - un_l` bounds `p_star` via hllc2d.rs:88. Change confined to `cutcell_march.rs:230-265`; retains stability (genuine two-state solve), removes the Mach-dependent overpressure analytically.
2. **Local wall-timestep / impulse limiter.** Cap wall momentum impulse per step at physical wall-pressure impulse `min(|wm|, α_V·Δx·p_max)·sign`, `p_max` = max plausible wall pressure. Fallback if (1) worsens stagnation accuracy; heuristic clamp needs per-regime tuning.
3. **Shock-layer-aware redistribution.** Shrink SRD neighborhoods inside the 1-2 cell post-shock layer (h-box radius 1, or delta-redistribution for non-axisymmetric flank avoiding the documented near-axis vacuum failure at 296-302). Treats symptom downstream, not the ~2x pump at the wall cell; necessary eventually, insufficient alone.

## (c) Reproduction recipe

1. Branch off `experimental`; do not modify sources.
2. Case `cases/capsule-peak-q/case.toml` (Mach 22 perfect gas, axisymmetric Euler, sphere-cone, 320x160; copy to scratch, drop to 160 wide for quick over-read, keep 640 to watch field die within ~700 steps).
3. Run cut-cell march (`advance2d_axi_cut`) with `LD_LIBRARY_PATH=/usr/lib64/openmpi/lib` and `timeout 300 cargo run --release -- run <scratch-case>` (foreground cargo beyond ~420 s times out).
4. Probe: dump `p`, compute surface Cp `(p_wall - p_inf)/(0.5 ρ_inf u_inf²)` at stagnation cell; defect reads Cp ≈ 3.9-4.0 vs physical ≈ 1.7-1.9, C_A ≈ 1.86+ vs Newtonian 0.603. Log `cut.eb_len`, wall-frame `un`, `p_star` from `hllc_flux` at the stagnation cut cell for one step: `p_star ≫ p_wall` at Mach 22, `p_star ≈ p_wall` at Mach 2.
5. Optional micro-repro (scratch only): single cut cell with post-shock state through lines 225-271 at increasing Mach, plot star pressure vs Mach.

## Outcome

Ranked fix 1 landed in rung 11 (banner above; gates under `cases/wallpump/` and `cases/capsule-peak-q/`). This note stays as the mechanism record behind that fix.
