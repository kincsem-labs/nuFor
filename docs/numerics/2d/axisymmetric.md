---
title: Axisymmetric Euler
---

The 2D march revolved about an axis: bodies of revolution become cheap 2D problems. Module `crates/nufor-core/src/axi.rs`: `advance2d_axi` single step, `advance2d_axi_rk2` Heun wrapper.

## The equations

Cylindrical coordinates: planar face fluxes unchanged per unit area. The change is the finite volume — a planar cell is a rectangle, an axisymmetric cell an annulus whose volume shrinks toward the axis — so the radial flux difference carries face radii. Divergence form:

$$
\partial_t U = -\partial_x F_x - \frac{1}{r} \partial_r (r F_r) + S,
\qquad S = (0, 0, p/r, 0),
$$

$S$ = geometric source, felt only by radial momentum: the annulus outer wall has more area than the inner, so uniform-$r$ pressure still pushes outward. Discrete update ($r_c$ center, $r_\pm$ face radii): radial flux diff $(r_+ F[j+1] - r_- F[j])/(r_c dr)$, momentum source $p/r_c$. Flux machinery reused unchanged; only the update rewritten.

## The axis boundary

South face = symmetry axis; `Bc2d::SlipWall` there is exactly the axis condition: ghost copies rho/momentum-x/pressure, negates radial velocity ($v \to -v$) making axis flux mass-free (nothing crosses by symmetry). At the axis face $r_- = 0$: first radial row sees only its outer face; the weighted update needs no treatment beyond the BC.

## Validation

Mach-2 sphere: bow shock standoff 0.317 vs Ambrosio-Wortman 1962 correlation $0.143 \exp(3.24/M^2)$ = 0.321 (1.2% miss); post-shock density peak 3.03 inside Rankine-Hugoniot band. Planar cylinder standoff ≈ half — geometric sources distinguish them; sphere case proves they're present and correct. Setup + checked numbers: [[verification/axisymmetric-sphere|sphere validation page]].

![Steady Mach field of the entry capsule run on the axisymmetric lane, 320x160: shock, subsonic pocket, shoulder expansion](../../img/capsule-eqair-mach.png)
The same run in its other fields:

![Density field, same run](../../img/capsule-eqair-rho.png)

![Pressure field, same run](../../img/capsule-eqair-p.png)

![Temperature field, same run](../../img/capsule-eqair-t.png)

## The chamber lane

The axisymmetric march carries the nine-species combustion closure, so a
chamber and its throat run on the same code. Three pieces make the chamber
behave like a chamber rather than a pipe:

- The radial species transport carries the face radii, like the flow
  update does, and takes the time step on its own: the annular divergence
  already holds the cell width, so dividing by the width a second time
  moves the wrong amount of composition into the inner rows.
- Inflow = real-gas reservoir: ghost expands reservoir to local face pressure through the closure, so chamber holds pressure while throat chokes; upstream pressure waves get answered, not reflected (perfect-gas ghost can't). Feed through injector whose area the case gives: chamber takes mass the throat lets out.
- Initial state = quasi-1D solution of the case's own wall contour (polygon) — march starts settled, not discovering uniform fill. Chain stops at closing edge: that vertex sits at box outer radius; seeding duct with it would blow exit area ×20.

Body fill reads injection composition, not the inert reference (under species closure that's unburned gas at absurd T; stencil would feed it to wall cells).

## The time step

Radial term stiff: CFL 0.05 holds cleanly; ≥0.15 unstable — p/T alternate between rows (hot→cold energy loss), collapse to T floor within ~hundreds of steps. Looks geometric; face radii fine; it's dt. Cases carrying both planar + annular flow need min of the two Courants.

## See also

- [[numerics/2d/euler|2D Euler solver]], the planar march whose fluxes the
  annular update reuses
- [[numerics/2d/combustion|Combustion]], the nine-species closure and march
- [[numerics/2d/chamber-throat|Chamber to throat]], the choked nozzle gated against CEA
- [[verification/axisymmetric-sphere|Sphere validation]]
