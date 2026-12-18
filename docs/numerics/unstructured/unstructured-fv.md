---
title: Unstructured finite-volume solver
---

Cell-centered finite volume on arbitrary polygons: the HLLC flux rotated onto
any face normal. A front-end onto the same physics as the structured lanes,
not a separate solver. Shipped out of the research plan that surveyed the
seam (viscous duals included); the plan page folds in here.

## The grid

`Ugrid` stores cells and faces; each face carries a signed area vector (its
length times the outward unit normal from the left cell toward the right),
which is the whole metric for the flux. Boundary faces have no right
neighbor; their vectors point out of their single cell. `cartesian_quads`
builds a quad mesh stored as arbitrary cells so the solver verifies against
the structured one.

## The step

`advance_ugrid`: per face, rotate both primitive states onto the face normal,
apply HLLC in that frame, rotate back; the flux conservatively moves mass,
momentum, energy between the two cells. Time step sizes by the inscribed
width `area / (half perimeter)` per cell, so anisotropic cells are not
over-stepped by an area measure (`solver_u.rs`:112-124). Slip-wall groups are
the exact `[0, p n, 0]` flux; freestream, outflow, transmissive follow the
structured conventions.

`reconstruction = "muscl"` adds green-gauss gradients per primitive
(`green_gauss_gradient`, `solver_u.rs`:275) with a two-cell minmod limiter;
`first_order` keeps piecewise-constant states.

<!-- src: crates/nufor-core/src/solver_u.rs advance_ugrid:78, advance_ugrid_recon:304 -->

## Viscous duals (landed)

`viscous_u` drives Newtonian stress and conduction from green-gauss
gradients on the dual faces, plugging into the same per-face accumulators as
the inviscid flux (the pattern the plan ranked first: reuse
`green_gauss_gradient`, average face gradients, contract with the area
vector). Explicit diffusion folds its $h^2/\nu$ bound into the existing dt.

| gate | result | receipt |
|---|---|---|
| uniform-field preservation | bit-close hold | `cases/ugrid-viscous/gate.json` |
| conservative construction | exactly zero residual on uniform field | same |
| energy sums, decay run | hold to 1.7e-12 | same |
| monotonic diffusion decay | asserted | same |
| curved geometry, 2304-triangle quarter annulus | arc-chord tiling 1.8e-4; energy 2.8e-15 over 50 steps, positive | `cases/ugrid-annulus/gate.json` |

Turbulent extension (SA eddy viscosity on the duals via the
`face_flux_split` pattern) remains the noted later step.

## Results (inviscid)

Sod tube on a 100x4 quad mesh stored as arbitrary cells: density spans 1.0
past 0.125, positive, star plateau 0.418 vs exact 0.426 (first-order
reconstruction smearing expected). Cases with `mesh.path` ending `.msh` run
here; both closures thread through (`eqair` tables invert a freestream
pressure to table energy once per step; `perfect` stays gamma-law). Species
lanes are rejected loudly. Closure-plus-reconstruction gate: hypersonic ramp
channel, 2,880 triangles, Mach 8 over a 14-degree ramp; shock holds steady
across the last quarter, peaks land in the coarse theta-beta-M band (first
order 3,530 Pa, muscl 3,638 against roughly 3,900 estimate); limiter
non-transverse-invariance rides ~13 percent undershoot at the shock foot,
flow stays positive, shock position unaffected. The console p_max read now
matches the EOS closure exactly (an extra density factor was removed).

## See also

- [[numerics/unstructured/unstructured-mesh|Unstructured meshes]]
- [[numerics/unstructured/boundary-groups|Boundary groups]]
- [[numerics/2d/sa-model|Spalart-Allmaras model]]
- [[numerics/2d/euler|2D Euler solver]]
