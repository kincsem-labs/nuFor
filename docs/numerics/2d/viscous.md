---
title: Viscous terms
---

The Euler equations are the inviscid limit of the Navier-Stokes equations.
Adding viscosity and heat conduction turns the sharp, non-diffusive solver into
a full compressible Navier-Stokes one, at the cost of second-order spatial
derivatives and a more restrictive time step. The viscous terms are layered on
top of the existing 2D Euler update rather than mixed into it, so the inviscid
legacy stays intact and a single flag turns viscosity on.

## The viscous flux

The diffusive part of the conservation law:

$$\frac{\partial \rho}{\partial t} = 0, \qquad \frac{\partial \rho u_i}{\partial t} = \frac{\partial \tau_{ij}}{\partial x_j}, \qquad \frac{\partial \rho e}{\partial t} = \frac{\partial (u_j \tau_{ij})}{\partial x_i} - \frac{\partial q_i}{\partial x_i}$$

with the Newtonian stress and Fourier heat flux

$$\tau_{ij} = \mu \bigl( \partial_j u_i + \partial_i u_j - \tfrac{2}{3} \partial_k u_k \delta_{ij} \bigr), \qquad q_i = -k \partial_i T, \qquad k = \mu c_p / \mathrm{Pr}$$

The conductivity carries real units: $c_p = \gamma R/(\gamma-1)$ with the
case gas constant, so $k$ is W/m/K and the wall heat flux it produces is
W/m^2. Temperature comes from the closure (ideal-gas $T = p/\rho$ under
the perfect model, the CEA table under `eqair`).

## Numerical treatment

`viscous2d.rs` computes cell-centred velocity and temperature gradients by
central differencing (one ghost layer mirrored at the boundary), averages them
onto each cell face, and the flux divergence is added to the same conservative
update as the inviscid flux, but with the sign a diverging diffusive flux
requires. The domain-edge faces carry zero viscous flux, so the viscous terms
conserve mass and total energy exactly (no transport leaks through the sides).

On a non-uniform rectilinear grid the same machinery runs metric-aware: each
cell takes the exact three-point Lagrange derivative at its true center over
its neighbors (quadratic-exact on any spacing, the plain central difference
when the axis is uniform), face values interpolate to the true face
position, and the divergence divides by the cell's own width. The wall
treatment generalizes the same way: the one-sided quadratic through the wall
value and the first two cell centers is evaluated on the true positions, so
the stretched Poiseuille hold balances to machine precision. Uniform grids
keep the original scalar fast path bit for bit.

A profile inflow side feeds the layer through this machinery too: the ghost
velocities come from the profile at each row's true height (the Blasius
profile or a loaded table), so the centred wall-normal gradient at the
inflow column sees the shear the incoming layer actually carries. That is
what keeps the Blasius hold balanced from the first cell.

## Body walls

![Detached bow shock ahead of a masked body in the viscous lane, schlieren: the classic blunt-body picture the wall flux is read from](img/capsule-eqair-schlieren.png)

Every face that touches a solid cell is a wall. The advective half mirrors
the fluid state about the face and runs the same HLLC the interior faces
use; the reflected Riemann returns mass 0 with the stagnation pressure the
wall must hold. The viscous half is the no-slip isothermal conductor: the
face flux comes from one-sided quadratic derivatives through the wall value
and the first two fluid centers.

```mermaid
flowchart LR
    subgraph wall face
        direction LR
        M["mirror state<br/>(rho, -u, p)"] --> H["HLLC"]
        F["fluid state<br/>(rho, +u, p)"] --> H
        H --> Q["mass = 0<br/>momentum = p*<br/>energy = 0"]
    end
    subgraph viscous stage
        direction LR
        W["T_w pinned at face"] --> C["one-sided quad<br/>derivative"]
        A["T at cell 1"] --> C
        B["T at cell 2"] --> C
        C --> QW["q_w = k dT/dn"]
    end
```

A wall-adjacent fluid cell keeps centered gradients only on components
whose stencil stays inside the fluid - any component that would read a
solid cell (velocity or temperature alike) becomes a one-sided interior
difference, so the wall slope never leaks into the fluid-fluid faces. The
solid classification is the cached mask both halves read, so the advective
and viscous treatments agree on exactly which faces are walls. Faces
between two solid cells carry nothing.

## Steady-state marching

On a clustered wall mesh the explicit diffusion bound at the first wall
cell is orders below the acoustic bound everywhere else, and a global
time step cannot cross the shock layer in reasonable wall clock. The
viscous lane honors `local_time_stepping = true` in the case numerics for
exactly this: every cell advances at its own acoustic and diffusion bound
through a two-stage Heun sweep, in the standard residual form, and the
viscous term advances at the same per-cell bound. The intermediate states
of a residual-form march are not conservative - that is the price of the
acceleration, and it bounds the
method to steady targets where only the converged field is read. Solid
cells behind the mask step at the minimum fluid increment, the wake keeps
a positivity floor, and on sharp-featured transients (an impulsive start
past a blunt body at Mach 20) even this scheme can drive undisturbed
cells into the floor, so treat LTS on new case classes as experimental
until the run holds its freestream. The default global-dt march is always
the validated path.

The two-stage form is what the flag selects because the one-stage form
turns upward on a mesh whose cell widths span a large ratio. Measured on a
1286x438 graded mesh with the showcase airfoil, over 200 sweeps: the
one-stage form ends at a density ratio of 1.5588 with a rising residual,
while the two-stage form ends at 1.1155 with a falling residual. The
one-stage form remains available as `advance2d_model_visc_lts` for the
axisymmetric lane.

## The planar cut-cell wall

The planar cut-cell lane resolves the immersed wall as an exact embedded
boundary segment rather than a staircase. The wall shear comes from a
one-sided difference across the wall distance, with the distance measured
from the cell's fluid-area centroid to the finite segment rather than to
its supporting line.

The sampling point is the fluid-area centroid, not the Cartesian cell
centre. The centre of a partly-solid cell can fall inside the body, which
would leave the cell with no usable fluid sample and would degenerate the
wall distance. On the showcase's own 100 um graded mesh, 1217 of 2442 cut
cells have their Cartesian centre inside the body, while none of them has
its fluid centroid inside. The centroid is computed from the same boundary
pieces as the cell's fluid area, so the two agree by construction.

The shear estimate is first order in the wall distance. A higher-order
wall reconstruction can replace it without changing the sign convention or
the segment integration.

### Cut-lane interior viscous flux

The wall traction is only the drag from the embedded boundary. the fluid also
carries viscous stress between its own neighbouring fluid cells. the cut lane
computes that interior flux on every face whose two cells both hold fluid, and
weights the face stress by the exact open length of that face. a partly open
face carries only the fraction of the stress its fluid aperture allows.

the cell-centred velocity gradients use the true cell positions, so the
stretched showcase mesh gets the metric-aware stencil rather than the uniform
one. a gradient component whose stencil would read a solid cell falls back to a
one-sided interior difference through the fluid cells only, so the wall slope
never leaks into a fluid-fluid face. the stress divergence is divided by the
cell's own fluid area, the same way the aperture-weighted open-face fluxes are,
so a partly filled cell sees the same face force over less fluid.

the face force is the aperture-weighted sum of the face stresses over the
cell's fluid area. each face stress enters once, weighted by the face's open
length, and the whole sum is divided by the fluid area. dividing each face
stress by the cell size as well would shorten the answer by one factor of the
cell size, which is invisible on a unit-spaced mesh and fatal on a mesh whose
cells are a hundredth of that. two gates cover this: the same analytic field
on a unit-spaced mesh and on a ten-times-finer mesh must return the same force
per unit area, and the cut lane's force must match the reference
`viscous2d` lane's force on the same uniform mesh with no body. the
y-component of that comparison agrees to machine precision, and the
x-component agrees to the truncation difference between the reference lane's
two-point central difference and the cut lane's three-point quadratic.

the interior flux is momentum only. heat conduction is not part of this lane
yet.

### Cut-lane time step

a cut cell's update is divided by its own fluid area, so its increment
scales with the inverse of its volume fraction. a single global increment
therefore drives the sliver cells to blow up: on the showcase's graded mesh
the sliver cells hold fluid fractions of 3.0e-6 to 4.9e-3, and the
unbounded form reaches a density ratio of 1e148 on the first sweep. the lane
takes a per-cell increment bounded by the cell's own fluid fraction,

    dt_cut = cfl * vol_frac * dx_min / smax

which is the same idea as the axisymmetric lane's `redistribute_weight`. the
cut lane also takes the two-stage Heun form, which the graded Euler lane
established as necessary on this mesh, regardless of the case's local time
stepping flag. the one-stage per-cell form diverges on the graded mesh even
with the volume bound.

the lane's reported physical step is the global acoustic step, taken from
the full-cell wave speeds. the per-cell increments keep their own
volume-fraction bound inside the update, but the clock does not follow the
smallest of them: that number belongs to a sliver cell and is many orders of
magnitude below the step the rest of the field takes, so reporting it would
advance the physical time at a millionth of the field's own rate. the
axisymmetric cut lane reports the same thing, and there the small cells ride
the state redistribution instead of shrinking the clock. two gates cover
this: the reported step must equal the global step of the state the sweep
starts from, and a mesh carrying a sliver cell must still report the global
step.

### Cut-lane force integral

The cut lane also computes the net force on the immersed wall. It walks the
exact embedded boundary segments and reads the pressure from the cut cell
that owns each segment. The pressure acts inward on the body, and the
no-slip wall's viscous traction is integrated over the same segments, so
the result contains the pressure and shear loads together.

The staircase lane samples the nearest fluid cell while it walks the exact
polygon. On the showcase's NACA 768 section, the two lanes agree to a
relative difference of 0.87 percent on a linear pressure field. That gap
is the expected difference between a cell-owned cut sample and a nearest
fluid sample at the same wall.

## Stability

Explicit diffusion is unstable unless the time step respects the diffusive
bound, dt <= h^2 / (2 D), where the binding diffusivity D = mu*kappa/rho with
kappa = gamma/((gamma-1) Pr). Because heat conduction usually diffuses several
times faster than momentum (kappa ~ 4.9 for air), that conduction limit is the
one that binds. The viscous time stepper (`advance2d_visc_rk2`) clamps its
step to that limit with a safety factor, so turning on viscosity never silently
outruns the scheme's stability.

## Sutherland's law

Constant viscosity is the simple choice for a first viscous milestone, but a
temperature-dependent law is provided too:

    mu(T) = mu0 (T/T0)^1.5 (T0 + S) / (T + S)

with the air constants mu0 = 1.716e-5, T0 = 273.15 K, S = 110.4 K. It lowers the
computational cost of the channel-flow milestone's high-temperature cases.

## See also

- [[numerics/2d/channel-flow|Channel flow]]
- [[numerics/2d/euler|2D Euler solver]]
- [[numerics/foundations/positivity|Positivity]]
