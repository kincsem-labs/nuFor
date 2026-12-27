---
title: Cut cells
---

Cut cells replace the staircase mask's frozen-block wall with fractional geometry: a cell straddling the wall carries a fluid volume fraction and an open aperture per face; the update uses the fraction of the cell and each face that is fluid. Fractions live in `crates/nufor-core/src/cutcell.rs`, the axisymmetric march in `cutcell_march.rs`; the staircase path stays as control.

## Fractions from the signed distance

A cut cell is described by `CutFractions`: fluid volume fraction `vol` and open apertures west/east/south/north. The body is a signed distance function, positive in fluid. The corner builder `cut_fractions_corner` samples the SDF at four corners, places edge crossings by linear interpolation, reads volume off the fluid polygon (shoelace area): exact for a planar interface, second order for smooth walls. Two rules carry correctness:

- **Edge orientation.** On an edge whose endpoint samples are `a` then `b` of opposite sign, the crossing sits at $t = a/(a-b)$ from the first endpoint; fluid span is $t$ when the first endpoint is fluid, $1-t$ when solid. Backwards mirrors every aperture in the band.
- **Zero-volume closure.** No fluid volume means solid; all four apertures close with it. A zero-volume cell holding an open aperture is the sliver failure moved from sampling into the update.

A midpoint builder (four points per face, 2x2 tensor per cell) exists but fails on thin slivers: volume samples fall solid while face samples stay open, rounding volume to zero against open apertures; the update then divides by the 1e-9 clamp, a billionfold amplification on step one.

Each cut cell also carries its embedded boundary piece: interface length from aperture imbalance, normal from SDF at cell center falling back to aperture direction. Unit contracts in `tests/cutcell_geometry.rs`: band properness, smooth fraction variation, total solid volume within one cell of analytic; exact half-plane and diagonal cases pinned by builder tests.

## The fractional update

$$\partial_t U = -\frac{\sum_f \alpha_f A_f F_f - A_{eb} F_{eb}}{\alpha_V V} + S(r)$$

Each open face contributes HLLC flux scaled by its aperture, carrying annular face radii and the $p/r_c$ geometric source from the axisymmetric update ([[numerics/2d/axisymmetric|axisymmetric]]). The solid part contributes the embedded-boundary wall flux; the whole divergence divides by volume fraction.

```mermaid
flowchart LR
    F["signed distance<br/>at corners"] --> C["corner builder:<br/>vol, apertures"]
    C --> U["fractional update:<br/>aperture-scaled HLLC<br/>+ EB wall flux"]
    U --> S["state redistribution:<br/>pool each cut cell<br/>with fluid neighbors"]
    S --> N["march at global dt"]
```

## The wall flux

Wall flux: reflected-ghost HLLC pair in the wall-local frame.

1. Rotate cell state so the axis aligns with the outward wall normal.
2. Reflect normal velocity, solve, rotate back.
3. Enter the divergence sum with open faces' outward-positive sign and carry the $dt$ factor; dropping it overscales impulse by $1/dt$.

The exact inviscid statement (zero mass, momentum $p n$, zero energy) was tried first and rings: momentum-only wall update oscillates, timestep collapses toward 1e-6 while states stay physical, and the run terminates without NaN. The reflected pair's dissipation is required; its cost shows at hypersonic walls below.

## The small-cell problem

The update on a cell with volume fraction $\alpha_V$ is stable only at a step shrinking with $\alpha_V$; a global march cannot afford per-cell steps. Three families measured on the Mach-2 sphere (180x90):

| stabilization | outcome |
|---|---|
| improvised variants (stashed numerator, keep-rate scaling, receiver gating) | all failed: handed-off excess is mass-rich, energy-poor, poisons receivers, concentrates through chains |
| Chern-Colella flux redistribution | diverged by t = 0.7: fluxes moved the gas; handoff moved it again |
| Berger-Giuliani state redistribution | stable through t = 4.0 (`tests/axi_sphere.rs` runs exactly this horizon) |

Berger-Giuliani procedure:

1. A cut cell grows a ring of fluid neighbors until pooled volume reaches one full cell.
2. Each neighborhood takes a volume-weighted average.
3. Final state averages covering neighborhoods with overlap counts.

The paper pools only cells below half volume (`SMALL_CELL_EPS = 0.5`, cutcell_march.rs line 37). Near the axis the annular divergence amplifies the fractional update past that threshold (stable only ~t = 1.1 here), so nuFor pools every cut cell.

Measured effects: at stagnation the cut march reads the isentropic compression where the staircase band reads low (its sampled cells sit a full cell off the surface). Cost: mixing irreversibility near the wall; bow-shock standoff shifts on the same grid (`tests/axi_sphere.rs` holds standoff within 40% of Ambrosio-Wortman either way).

## The planar cut lane

Resolves the immersed wall as an exact embedded boundary segment rather than a staircase, with three pieces shared in spirit but not code:

**Sampling point.** Wall shear comes from a one-sided difference across wall distance measured from the cell's fluid-area CENTROID to the finite segment, not its supporting line: on the graded wall-clustered mesh roughly half the cut cells have their Cartesian center inside the body while none has its fluid centroid inside. Centroid and fluid area come from the same boundary pieces, so they agree by construction. Shear estimate is first order in wall distance; higher-order reconstruction can replace it without changing signs or segment integration.

**Interior viscous flux.** Momentum only (heat conduction not yet in this lane):

- every face whose two cells both hold fluid gets face stress weighted by exact open length
- cell-centered gradients use true positions, so stretched meshes get metric-aware stencils; a gradient component whose stencil would read a solid cell falls back to one-sided interior difference through fluid cells only
- stress divergence divides by the cell's own fluid area, never also by cell size: dividing by both shortens the answer by one factor of cell size, invisible at unit spacing, fatal at a hundredth
- gates: same analytic field on unit-spaced and ten-times-finer meshes must return the same force per unit area; cut-lane force must match reference `viscous2d` on uniform mesh with no body (y-component machine precision; x-component to the truncation difference between two-point central and three-point quadratic stencils)

**Time step.** Update divides by fluid area, increment scales with inverse volume fraction; single global increment drives sliver cells (fluid fractions down at 1e-6 scale on that graded mesh) to blow up within first sweep. Lane takes per-cell increment bounded by own fraction:

$$\Delta t_{cut} = \mathrm{cfl}\, \alpha_V\, \frac{\Delta x_{min}}{s_{max}}$$

Same idea as the axisymmetric redistribution weight. Always two-stage Heun (one-stage per-cell form diverges on graded mesh even with volume bound). The reported physical step stays the global acoustic step from full-cell wave speeds: the sliver bound belongs to one cell, and applying it globally would crawl physical time at a millionth of field rate. Gates: reported step equals the start state's global step; a mesh carrying a sliver still reports it.

**Force integral.** Net wall force walks exact embedded boundary segments reading pressure from owning cut cell; pressure inward, no-slip viscous traction integrates over same segments, loads come out together. Against staircase lane's nearest-fluid sampling on NACA 768 under linear pressure field, agreement within 1 percent relative (`tests/cutcell_planar_force.rs` asserts <= 1e-2).

## Conservation

On a cut mesh conserved quantity is volume-weighted: mass $\sum_{fluid} \alpha V \rho$, energy likewise; solid cells hold quiescent reference, not gas. Unweighted cell sum shows few percent apparent drift that is not a leak.

- contract: `tests/cutcell_conserve.rs`, sphere-cone closed slip-walled domain, 40 steps, volume-weighted mass/energy drift under 2e-2 / 3e-2
- interior fluxes telescope exactly in a closed domain; the remaining drift measures what the wall treatment injects: first-order EB wall work, local error O($dt/\alpha_V$), redistributed but not fully cancelled
- real leaks during build (missing $dt$, broken telescope, unbalanced redistribution) all showed 10-100x larger

## The hypersonic limit

At Mach 22 two mechanisms defeat plain scheme, measured on capsule case at two resolutions:

| mechanism | measurement |
|---|---|
| wall pump: ghost pair -> mirror-state Riemann; star pressure pushes cells to ~2x stagnation | 160-cell grid: stagnation Cp 3.91-3.99 (physical ~1.7-1.9), C_A 1.86-1.91 (Newtonian 0.603) |
| pool straddle: redistribution neighborhoods span 9-15 cells; shock layer is 1-2 cells thick | pooled surface reads averaged pre/post-shock states |

At 160 cells run completes but over-reads surface; at 640 destroys field within 700 steps (>10k negative densities along flank/wake cut band). Staircase C_A flat across 320/640/1280 runs: bias systematic, not resolution.

Two fixes landed.

| fix | effect | receipt |
|---|---|---|
| h-box donor cap | pool stays inside the post-shock layer (`hbox_redist`) | pool-straddle row above |
| supersonic wall exact slip flux | replaces the mirror pair, whose star pressure scaled with freestream Mach (pump ratio 1517x at Mach 22 unfixed, exactly 1.0 with branch) | `cases/wallpump/gate.json` |

Mach 22 capsule peaks 822 Pa vs Rayleigh-pitot 624 Pa, ratio 1.32, down from ~2x physical (`cases/capsule-peak-q/gate-mach22-fixed.json`).

![Cut lanes versus staircase wall on NACA 2412: residual collapse and lift settlement per lane/resolution](../../img/cutcell-vs-staircase-convergence.png)

Figure: residual (left log, target line 30) and lift coefficient (right) vs cumulative sweeps, first-order upwind, NACA 2412 at 12 deg. Cut lanes settle; staircase lanes oscillate or flip sign. Receipts: `cases/naca2412-wall-study/PROVENANCE.md`.

## See also

- [[numerics/2d/axisymmetric|Axisymmetric Euler]], annular update reused
- [[numerics/2d/supersonic-cylinder|Supersonic cylinder]], mask cut band replaces
- [[formats/case-body|Immersed bodies]], `[body]` section
- [[verification/axisymmetric-sphere|Sphere validation]]
- [[aeroshell|Aeroshell cross-check]], Mach-22 numbers above