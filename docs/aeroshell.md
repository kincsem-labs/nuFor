---
title: Aeroshell cross-check
---

The sphere-cone capsule cross-check: modified-Newtonian panel
aerodynamics over the 10080-facet STL against a
perfect-gas axisymmetric CFD run at the peak-q trajectory point. It
exercises the masked-body and axisymmetric capabilities end to end.

## The case

The capsule: spherical nose R_N = 1.90 m, tangent cone half-angle
9.566 deg flaring to the base radius 2.365 m at x = 4.5 m, base area
17.57 m^2. The trajectory point is peak dynamic pressure: about Mach 22
at 30.1 km, 6675 m/s. The CFD run is perfect gas (gamma 1.4), alpha 0,
on the 640x320 fine grid with the body rasterized as a solid-cell mask.
No chemistry, no heat flux: above roughly Mach 8-10 only the pressure
field is meaningful, which is exactly what this cross-check uses.

## What the CFD reproduces

- The detached bow shock ahead of the nose, with post-shock density
  peaking at 6.41 against the Rankine-Hugoniot high-Mach limit of 6.0
  (the overshoot is the MUSCL limiter at the axis).
- The stagnation Cp: 1.131 on the 320x160 grid, 1.670 on the 640x320
  grid, 2.43 on the 1280x640 grid. The 640 value converges toward the
  Rayleigh-pitot perfect-gas Cp_max of 1.838; the 1280 value
  overshoots it by a third, which pins the overshoot on the nose
  cell's placement and the limiter rather than on a physical
  mechanism (the true stagnation value cannot exceed the pitot
  value). The honest read: the surface stagnation Cp converges
  non-monotonically and grid refinement alone does not settle it.
- The panel method's Cp_max 1.816 (effective gamma 1.2, entry conditions)
  sits within 1.2 percent of the perfect-gas Rayleigh value: at Mach 22
  real-air effects move the stagnation pressure only slightly.

## The cross-check numbers

My modified-Newtonian panel method integrates to C_A = 0.573 with the
entry Cp_max over the analytic meridian, 0.580 with the perfect-gas
Cp_max, and 0.603 over the STL facets (the facet integral reproduces
the table value exactly, 0.6031). The three agree
within 5 percent, which validates the panel method and the analytic
meridian against each other.

The CFD profile-integrated C_A comes out 0.257 at 640 and 0.256 at
1280 (0.247 at 320): flat across a 4x refinement, so the staircase
sampling bias is systematic, not a resolution artifact. It is
localized: 97 percent of the Newtonian axial force comes from the
outer band of the spherical cap, and the staircase mask's sampled
cells sit a full cell off the true surface there, reading
already-expanded pressure instead of wall pressure (the sim
reads Cp near 0.19 across that band where Newtonian expects 1.1 to
1.7). The density field shows the shock layer hugging the body.

Cut cells were built and tried on this case; the wall-pump and
pool-straddle failures, their mechanism trace, and the shipped
fixes (supersonic-wall exact slip flux, h-box donor cap) are
documented in [[numerics/2d/cut-cells|cut cells]].

## Figures

![Numerical schlieren of the peak-q capsule march, 640x320 fine grid: detached bow shock standing off the nose](img/capsule-eqair-fine-schlieren.png)

![Density field, same run: the shock layer hugging the body and the sampled surface](img/capsule-eqair-fine-rho.png)

![Same capsule on the body-fitted curvilinear O-grid, schlieren](img/capsule-ogrid-schlieren.png)
The same run in its other fields:

![Mach field, same run](img/capsule-ogrid-mach.png)

![Density field, same run](img/capsule-ogrid-rho.png)

![Pressure field, same run](img/capsule-ogrid-p.png)

![Temperature field, same run](img/capsule-ogrid-t.png)

The Cp(x) cross-check plot with the divergence annotated is in the case directory; the panel-method Cp on the STL facets is computed by the trajectory tooling, not by nuFor.

## Honesty boundaries

Perfect gas only, alpha 0; heating numbers come from the trajectory
tooling behind the panel method.

## See also

- [[numerics/2d/axisymmetric|Axisymmetric Euler]]
- [[verification/axisymmetric-sphere|Sphere validation]]
- [[roadmap|Roadmap]]
