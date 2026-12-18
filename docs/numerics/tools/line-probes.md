---
title: Line probes
---

`probe_line` samples a field along a straight segment and returns
(distance, value) pairs: the interpolation core behind profile reads from
fields. The historical `GET /api/probe` route this page once documented was
removed with the serve-era console; the core function and its tests are live.

## The core

`probe_line` (`crates/nufor-core/src/probe.rs`:14) takes a field array, its
grid, two endpoints, and a sample count. It walks the segment at evenly
spaced points and bilinearly interpolates from the four surrounding cell
centers. Points outside the domain clamp to the boundary cell, so a probe
starting past the grid reads the edge value instead of failing. Bilinear
interpolation is exact for fields linear in x and y, which the unit test
checks directly on `f = x + 2y`.

```mermaid
flowchart LR
    E["endpoints + n"] --> W["walk segment<br/>evenly spaced"]
    W --> I["bilinear interpolate<br/>4 surrounding centers"]
    I --> O["(distance, value) pairs"]
    C["out-of-domain point"] --> K["clamp to boundary cell"]
    K --> I
```

## Verification

Inline unit tests in `probe.rs`: linear-field exactness, row-major mid-plane
monotonicity, out-of-domain clamping (no failure).

The console's hover probe (`GET /api/cell`) reads per-cell values through a
separate path ([[numerics/tools/web-ui|case console]]); profile extraction
for charts goes through the frozen-case analysis scripts under `cases/**`.

## See also

- [[numerics/tools/web-ui|Case console]]
- [[numerics/2d/state-grid|2D foundations]]
