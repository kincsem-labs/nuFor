---
title: Cut cells
---

Cut cells replace the staircase mask's frozen-block wall with fractional
geometry: a cell straddling the wall carries a fluid volume fraction and an
open aperture per face, and the update sees how much of the cell and of each
face is fluid. Fractions live in `crates/nufor-core/src/cutcell.rs`, the
axisymmetric march in `cutcell_march.rs`; the staircase path stays as the
control.

## Fractions from the signed distance

A cut cell is described by `CutFractions`: fluid volume fraction `vol` and
open apertures west/east/south/north. The body is a signed distance
function, positive in the fluid. The march uses the corner builder
`cut_fractions_corner`: sample the SDF at the four corners, place edge
crossings by linear interpolation, read the volume off the fluid polygon
(shoelace area). Exact for a planar interface, second order in interface
position for smooth walls. Two rules carry correctness:

- **Edge orientation.** On an edge whose endpoint samples are `a` then `b`
  of opposite sign, the crossing sits at $t = a/(a-b)$ from the first
  endpoint. The fluid span is $t$ when the first endpoint samples fluid,
  $1-t$ when it samples solid. Backwards mirrors every aperture in the band.
- **Zero-volume closure.** A cell with no fluid volume is solid, and all
  four apertures close with it. A zero-volume cell holding an open aperture
  is the sliver failure moved from sampling into the update.

A midpoint builder (four points per face, 2x2 tensor per cell) exists but
fails on thin slivers: volume samples can all fall solid while face samples
stay open, rounding volume to zero against open apertures. The update then
divides by the 1e-9 clamp, a billionfold amplification on step one.

Each cut cell also carries its embedded boundary piece: interface length from
the aperture imbalance, normal from the SDF at the cell center, falling back
to the aperture direction. Unit contracts live in `tests/cutcell_geometry.rs` (band properness,
smooth fraction variation, total solid volume within one cell of analytic;
exact half-plane and diagonal cases pinned by the builder's own tests).

## The fractional update

One step in divergence form:

$$\partial_t U = -\frac{\sum_f \alpha_f A_f F_f - A_{eb} F_{eb}}{\alpha_V V} + S(r)$$

Each open face contributes its HLLC flux scaled by its aperture, with the
annular face radii and the $p/r_c$ geometric source carried over from the
axisymmetric update ([[numerics/2d/axisymmetric|axisymmetric]]). The solid
part of the boundary contributes the embedded-boundary wall flux; the whole
divergence divides by the volume fraction.

```mermaid
flowchart LR
    F["signed distance<br/>at corners"] --> C["corner builder:<br/>vol, apertures"]
    C --> U["fractional update:<br/>aperture-scaled HLLC<br/>+ EB wall flux"]
    U --> S["state redistribution:<br/>pool each cut cell<br/>with fluid neighbors"]
    S --> N["march at global dt"]
```

## The wall flux

The wall flux is a reflected-ghost HLLC pair in the wall-local frame: rotate
the cell state so the axis aligns with the outward wall normal, reflect the
normal velocity, solve the pair, rotate back. It enters the divergence sum
with the same outward-positive sign as open faces and carries the $dt$
factor: dropping the $dt$ overscales the impulse by $1/dt$.

The exact inviscid statement (zero mass, momentum $p\,n$, zero energy) was
tried first and rings. A momentum-only wall update oscillates, the timestep
collapses toward 1e-6 while states stay physical, and the run dies with no
NaN to flag it. The reflected pair's dissipation is load-bearing, not a
defect; its cost shows up at hypersonic walls (below).

## The small-cell problem

The update on a cell with volume fraction $\alpha_V$ is stable only at a
step shrinking with $\alpha_V$; a global march cannot afford per-cell steps.
Three families were measured on the Mach-2 sphere (180x90):

| stabilization | outcome |
|---|---|
| improvised variants (stashed numerator, keep-rate scaling, receiver gating) | all failed: handed-off excess is mass-rich and energy-poor, poisons receivers, concentrates through chains |
| Chern-Colella flux redistribution | diverged by t = 0.7: fluxes already moved the gas, the handoff moves it again |
| Berger-Giuliani state redistribution | stable through t = 4.0 (`tests/axi_sphere.rs` runs exactly this horizon) |

Berger-Giuliani wins: a cut cell grows a ring of fluid neighbors until pooled
fluid volume reaches one full cell, each neighborhood takes a
volume-weighted average, and the final state averages the covering
neighborhoods with overlap counts. The paper pools only cells below half a
volume (`SMALL_CELL_EPS = 0.5`, cutcell_march.rs line 37); near the axis the
annular divergence amplifies the fractional update past that threshold
(stable only to about t = 1.1 on this case), so nuFor pools every cut cell.

What stability buys is the surface read. At the stagnation point the cut
march reads the isentropic stagnation compression where the staircase band
reads low because its sampled cells sit a full cell off the surface. The cost
is mixing irreversibility near the wall: measured bow-shock standoff shifts
from the staircase value toward the loose side on the same grid
(`tests/axi_sphere.rs` holds standoff within 40% of Ambrosio-Wortman either
way).

## The planar cut lane

The planar lane resolves the immersed wall as an exact embedded boundary
segment rather than a staircase, with three pieces the axisymmetric lane
shares in spirit but not in code.

**Sampling point.** Wall shear comes from a one-sided difference across the
wall distance, measured from the cell's fluid-area centroid to the finite
segment, not to its supporting line. The centroid, not the Cartesian center:
on the showcase graded mesh roughly half the cut cells have their Cartesian
center inside the body while none has its fluid centroid inside (the exact
counts live in an untracked audit note, so they are described, not quoted).
Centroid and fluid area come from the same boundary pieces, so they agree by
construction. The shear estimate
is first order in wall distance; a higher-order reconstruction can replace
it without changing signs or segment integration.

**Interior viscous flux.** Momentum only (heat conduction is not part of
this lane yet): every face whose two cells both hold fluid gets the face
stress weighted by the exact open length of that face. Cell-centered
gradients use true positions, so stretched meshes get the metric-aware
stencil; a gradient component whose stencil would read a solid cell falls
back to a one-sided interior difference through fluid cells only. The stress
divergence divides by the cell's own fluid area, never additionally by cell
size: dividing by both shortens the answer by one factor of cell size,
invisible at unit spacing and fatal at a hundredth. Two gates cover it: the
same analytic field on unit-spaced and ten-times-finer meshes must return
the same force per unit area, and the cut lane's force must match reference
`viscous2d` on a uniform mesh with no body (y-component to machine precision,
x-component to the truncation difference between the two-point central and
three-point quadratic stencils).

**Time step.** The update divides by fluid area, so the increment scales with
the inverse volume fraction; a single global increment drives sliver cells to
blow up within the first sweep on the showcase graded mesh, whose sliver
cells hold fluid fractions down at the 1e-6 scale (measurement recorded in
the build history, not re-runnable from a committed receipt, so the bare
numbers are not quoted here). The lane takes
a per-cell increment bounded by the cell's own fraction,

$$\Delta t_{cut} = \mathrm{cfl}\, \alpha_V\, \frac{\Delta x_{min}}{s_{max}},$$

the same idea as the axisymmetric redistribution weight, and always in
two-stage Heun form: the one-stage per-cell form diverges on the graded mesh
even with the volume bound. The reported physical step stays the global
acoustic step from full-cell wave speeds, because the sliver bound belongs to
one cell and would crawl physical time at a millionth of the field's rate.
Gates: reported step equals the start state's global step; a mesh carrying a
sliver still reports it.

**Force integral.** The net wall force walks the exact embedded boundary
segments, reading pressure from the owning cut cell; pressure acts inward and
the no-slip viscous traction integrates over the same segments, so pressure
and shear loads come out together. Against the staircase lane's nearest-fluid
sampling on the showcase NACA 768 section under a linear pressure field, the
two agree within 1 percent relative
(`tests/cutcell_planar_force.rs` asserts <= 1e-2).

## Conservation

On a cut mesh the conserved quantity is volume-weighted: mass is
$\sum_{fluid} \alpha V \rho$, energy likewise; solid cells hold the
quiescent reference, not gas. An unweighted cell sum shows a few percent of
apparent drift that is not a leak.

Contract: `tests/cutcell_conserve.rs`, sphere-cone in a closed slip-walled
domain, 40 steps, volume-weighted mass and energy drift asserted under 2e-2
and 3e-2. Interior fluxes telescope exactly in a closed domain, so remaining
drift measures what the wall treatment injects: first-order EB wall work with
local error of order $dt/\alpha_V$ that redistribution pools but cannot fully
cancel. The real leaks met during the build (missing $dt$ on the wall flux,
broken telescope, unbalanced redistribution) all showed up 10 to 100 times
larger.

## The hypersonic limit

At Mach 22 two mechanisms defeat the plain scheme, both measured on the
capsule case at two resolutions:

| mechanism | measurement |
|---|---|
| wall pump: the reflected-ghost pair becomes a mirror-state Riemann problem whose star pressure pushes surface cells toward twice stagnation pressure | 160-cell grid: stagnation Cp 3.91 to 3.99 (physical about 1.7 to 1.9), C_A 1.86 to 1.91 (Newtonian 0.603) |
| pool straddle: redistribution neighborhoods span 9 to 15 cells while the shock layer is 1 to 2 cells thick | pooled surface reads averaged pre- and post-shock states |

At 160 cells the run completes but over-reads the surface; at 640 it destroys
the field within 700 steps, more than ten thousand negative densities along
flank and wake cut band. The honest staircase C_A stayed flat across 320,
640, and 1280 runs, so the bias was systematic, not resolution.

Two follow-ups landed. The h-box donor cap keeps the pool inside the
post-shock layer (`hbox_redist`). The supersonic wall now uses the exact slip
flux instead of the mirror pair, whose star pressure scaled with freestream
Mach (pump ratio 1517x at Mach 22 unfixed, exactly 1.0 with the branch,
`cases/wallpump/gate.json`). The Mach 22 capsule case peaks at 822 Pa against
the Rayleigh-pitot 624 Pa, ratio 1.32, down from roughly 2x physical
(`cases/capsule-peak-q/gate-mach22-fixed.json`).

![Cut lanes versus the staircase wall on the NACA 2412 study: residual collapse and lift settlement per lane and resolution](../../img/cutcell-vs-staircase-convergence.png)

Figure: residual (left, log scale, target line 30) and lift coefficient
(right) against cumulative sweeps, first-order upwind, NACA 2412 at 12 deg.
Cut lanes settle; staircase lanes oscillate or flip sign. Receipts:
`cases/naca2412-wall-study/PROVENANCE.md` (settled.csv verdict rows).

## See also

- [[numerics/2d/axisymmetric|Axisymmetric Euler]], the annular update this reuses
- [[numerics/2d/supersonic-cylinder|Supersonic cylinder]], the mask the cut band replaces
- [[formats/case-body|Immersed bodies]], the `[body]` section
- [[verification/axisymmetric-sphere|Sphere validation]]
- [[aeroshell|Aeroshell cross-check]], the Mach-22 numbers above
