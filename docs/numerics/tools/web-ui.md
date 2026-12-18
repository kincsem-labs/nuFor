---
title: Case console
---

`nufor watch` opens the live case console: one read-only page that follows
a case from launch to finish and leaves a report behind. Cases are written
as TOML and run from the CLI; there is no editor or upload path.

## Running

    nufor watch <case.toml> [port]   # standalone viewer, default port 8061
    nufor run <case.toml>            # boots the console automatically

Every `nufor run` spawns the console before the first step and prints the
link; the port scanner takes the first free port in 8062..8070, so several
concurrent runs each get their own console.

## Layout

Three-column CAE console in the house design (dark canvas, amber accent):

```mermaid
flowchart TB
    H["header<br/>name, equations, state pill,<br/>progress bar + ETA"]
    L["left rail<br/>run readout + case card:<br/>grid, domain, closure,<br/>freestream, walls, cfl, stop conditions"]
    C["center viewport<br/>shared physical fit tabs:<br/>field (rho/mach/p/T/schlieren)<br/>mesh | forces | log"]
    R["right rail<br/>forces (CD CL L/D q_max), peaks<br/>(p T rho max/min), hover probe,<br/>history plots"]
    H --- L
    H --- C
    H --- R
```

Schlieren is $|\nabla\rho|$ magnitude, log-scaled, grayscale. The field
color window comes from the data itself (2nd/98th percentile over live
cells). The log tab renders real selectable text.

## Where the numbers come from

The march writes `progress.json` next to the case every 50 steps (step 1
included), integrating surface force coefficients over the body band, peak
wall heat flux when viscous, and the march residual (largest absolute
conserved-variable change of the step; `time.residual_target` stops on that). The console polls once a second while the
march runs. Finished-run fields load through the results pipeline's own VTK
reader, so figures always match the case's eos and model.

## The report

On finish, `nufor run` writes `report: /tmp/mycase/case-report.html`: one
self-contained file with progress history, run log, mesh geometry, and every
field render inlined as data urls; opens in any browser with no server,
no network, no install. Attach it or print to pdf.

## Data API

`nufor watch` answers a small read-only API alongside the page:

| route | payload |
|---|---|
| `/` | console page |
| `/api/watch` | heartbeat: kind, state, step, t, dt, samples (extrema, wall, cd, cl, q_max, residual) |
| `/api/case` | case TOML text |
| `/api/mesh` | grid edges, extents, body outline |
| `/api/field?name=rho&#124;mach&#124;p&#124;t&#124;schlieren` | finished field PNG, data-driven ranges (404 pre-finish) |
| `/api/range?name=..` | colorbar color window |
| `/api/cell?i=&j=` | local values at one cell (hover probe) |
| `/api/case_info` | case card: closure, freestream, numerics, stop conditions |
| `/api/log` | run log text |

## See also

- [[architecture|Architecture]]
- [[numerics/2d/state-grid|2D foundations]]
- [[numerics/tools/line-probes|Line probes]]
