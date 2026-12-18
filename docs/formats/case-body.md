---
title: Immersed bodies and axisymmetric runs
---

Two case.toml additions extend the format beyond empty boxes: an optional `[body]` section putting an analytic solid in the domain, and the `euler_axi` equation set for axisymmetric runs. Base format: [[formats/case-toml|case.toml]] — everything there still applies.

## The body section

`[body]` is optional; without it the domain is empty. With it, the runner masks solid cells each step: any cell center inside the body carries the freestream state, and the flow solves around it. Body of revolution in axisymmetric runs, 2D solid in planar runs. Solid cells hold the FREESTREAM, not a quiescent reference: a quiescent fill puts a cold dense slug next to the wall, the MUSCL stencil at the first fluid row reads it, and the boundary layer starts from a pressure/density step the freestream never had. Wall fluxes own the braking instead: no-slip removes normal momentum, shear removes tangential velocity.

The section is tagged by `type`:

```toml
[body]
type = "sphere_cone"
```

### sphere_cone

Spherical nose cap of radius `rn` tangent to a conical flank of half-angle `delta_deg`, flaring to base radius `rb` — the classic capsule forebody. Sphere center at axial station `xc`, so the nose tip lands at `xc - rn`; tangent point and base plane follow from geometry.

| Key | Type | Constraint | Meaning |
|-----|------|------------|---------|
| `rn` | float | > 0 | Nose radius. |
| `delta_deg` | float | in (0, 90) | Cone half-angle, degrees. |
| `rb` | float | > 0 | Base radius. |
| `xc` | float | | Axial station of the sphere center; nose tip at `xc - rn`. |

### sphere

A circle: cylinder in planar 2D runs, sphere in axisymmetric runs.

| Key | Type | Constraint | Meaning |
|-----|------|------------|---------|
| `r` | float | > 0 | Radius. |
| `cx` | float | | Center x. |
| `cy` | float | | Center y. |

### polygon

Closed polygon from vertices ordered around the boundary.

| Key | Type | Constraint | Meaning |
|-----|------|------------|---------|
| `verts` | [[x, y], ...] | >= 3 points | Vertex list in mesh units. |

## Aerodynamic coefficients

A case with a body reports pressure coefficients in its run log:

```
aero coefficients (pressure only):
  C_D 0.0567
  C_L 0.6340
  L/D 11.1895
  (surface samples 654, q_inf 4433.0 Pa, A_ref 0.09999922138196878, L_ref 0.09999922138196878)
```

Drag and lift come from an edge integral of surface pressure around the body outline; reference dimensions come from the geometry:

| Lane | `A_ref` | `L_ref` |
|------|---------|---------|
| planar (`euler_2d`, `rans_2d_sa`) | chord times unit depth | chord |
| axisymmetric (`euler_axi`) | pi times the radius squared | the diameter |

`physics.reference.l` overrides `L_ref` (and, axisymmetric, the frontal-area radius); otherwise polygon chord or circle diameter sets the length. Pressure samples from the first fluid cell off the wall — the integral sees resolved pressure, not values stored in solid cells. The wall-touching band is a sampling stencil, not part of the reference area.

## Axisymmetric runs

`physics.equations = "euler_axi"` gives the axisymmetric Euler equations: planar fluxes with the annular update — radial faces weigh by their radii, update carries the p/r geometric source. Two conventions:

1. Mesh y axis is the radius; `y0 = 0.0` puts the axis at the south edge (usual setup).
2. Bottom boundary is the symmetry axis, so it must be `slip_wall`: the mirror ghost makes the axis flux mass-free.

The `[body]` wall mask composes with this: the capsule case below runs the full immersed body at hypersonic freestream.

## Boundary kinds

Kinds join the existing set (`wall`, `inflow`, `outflow`, `periodic`, `profile_inflow`):

| Kind | Meaning |
|------|---------|
| `slip_wall` | Inviscid wall: the ghost mirrors the normal velocity. Also the axisymmetric symmetry axis. |
| `supersonic_inflow` | Fixed supersonic inflow state; see `[boundaries.inflow_state]` below. |
| `supersonic_outflow` | Supersonic outflow: the ghost copies the interior state, waves leave freely. |
| `subsonic_outflow` | Subsonic outflow at a fixed back pressure; see `[boundaries.outflow_state]` below. |
| `reservoir_inflow` | Ghost = isentropic expansion of (pt, tt) reservoir to local pressure; chamber injector treatment. |
| `characteristic_inflow` | Linearized-Euler characteristic decomposition: incoming acoustic waves are imposed, not reflected. Reservoir state from `[boundaries.inflow_state]`. |
| `characteristic_outflow` | Characteristic decomposition: outgoing acoustic waves leave instead of reflecting. Back pressure from `[boundaries.outflow_state]`. |

Characteristic boundaries use the outward-normal convention: incoming family `C_minus = p - rho * c * u_n` (`u_n` along outward normal). A face reaching normal Mach 1, reversing flow, or carrying a negative-ghost density/pressure falls back to plain extrapolation. Relaxation factor: `boundaries.outflow_state.relaxation`; held pressure: `boundaries.outflow_state.p`.

```toml
[boundaries]
left = "characteristic_inflow"
right = "characteristic_outflow"

[boundaries.outflow_state]
p = 101325.0
relaxation = 0.25
```

Characteristic boundaries serve the 2D Euler and viscous lanes; the axisymmetric SA lane treats them as transmissive. A `supersonic_inflow` side reads its state from an adjacent `[boundaries.inflow_state]` table (boundary list stays plain strings):

```toml
[boundaries]
left = "supersonic_inflow"

[boundaries.inflow_state]
rho = 1.0
u = 26.038
p = 1.0
```

`v` optional (default 0); without an explicit `inflow_state` the inflow falls back to the IC's uniform freestream; `t` optional (inlet temperature, kelvin) — reacting lanes read it, since temperature decides whether the chain reaction runs. A `subsonic_outflow` side reads back pressure from `[boundaries.outflow_state]`:

```toml
[boundaries]
right = "subsonic_outflow"

[boundaries.outflow_state]
p = 7.0e6
```

Only `p` is read; density/velocity entries ignored. A constant-area combustor duct needs one: fixed-mass inflow + free exit means heat release has nowhere to go and pressure climbs until the case stops meaning anything.

## The capsule case

Worked example: `cases/capsule-peak-q/case.toml` — sphere-cone capsule at Mach 22, peak-dynamic-pressure trajectory point, axisymmetric. Body `xc = 3.9` places nose at x = 2.0, base plane near x = 7.1, inside the 9.5 m domain.

```toml
schema_version = 1

[metadata]
name = "capsule-peak-q"
description = "sphere-cone capsule, mach 22 freestream, axisymmetric euler"
case_revision = 1

[physics]
equations = "euler_axi"
gamma = 1.4
gas_constant = 287.0

[mesh]
nx = 320
ny = 160
x0 = 0.0
x1 = 9.5
y0 = 0.0
y1 = 4.0
source = "uniform"

[initial_condition]
type = "uniform"
rho = 1.0
u = 26.038
p = 1.0

[boundaries]
left = "supersonic_inflow"
right = "supersonic_outflow"
bottom = "slip_wall"
top = "slip_wall"

[boundaries.inflow_state]
rho = 1.0
u = 26.038
p = 1.0

[numerics]
flux = "hllc"
reconstruction = "muscl"
cfl = 0.4

[time]
final_time = 0.5
max_steps = 200000

[output]
interval_steps = 5000
formats = ["vtk"]
fields = ["rho", "u", "p"]

[body]
type = "sphere_cone"
rn = 1.90
delta_deg = 9.5663
rb = 2.365
xc = 3.9
```

Run with `nufor run cases/capsule-peak-q/case.toml`; the march writes a VTK snapshot beside the case file: bow shock ahead of the cap, post-shock layer hugging the surface, wake trailing the base.

## The browser workflow, upcoming

Web-UI case routes (list/load/save/delete/run with streamed frames) are the current work item; when they land this page gains the browser walk-through. The CLI path above works today.
