//! the surface-force integral over an immersed polygon's boundary.
//!
//! a planar section's force coefficients come from integrating the surface
//! pressure along the body boundary and normalizing by the freestream
//! dynamic pressure times the reference area (the chord times one unit of
//! depth). the band-cell proxy this replaces counted fluid cells near the
//! wall, so its area scaled with the grid and its load missed the wetted
//! perimeter.
//!
//! the pressure at a surface point is read from the fluid cell the
//! staircase places next to the boundary, so the integral sees the same
//! field the march wrote.

use crate::grid2d::Grid2d;

/// the cell column that contains x, on an axis that may be graded.
///
/// the face list is sorted, so a binary search finds the cell the point
/// falls in. a uniform index (`(x - xmin) / dx`) is wrong on a graded axis:
/// it uses the axis minimum as the spacing and lands in a different cell,
/// which on the showcase's graded mesh is a cell centimetres away.
fn column_of(faces: &[f64], x: f64) -> usize {
    if faces.len() < 2 {
        return 0;
    }
    if x <= faces[0] {
        return 0;
    }
    if x >= faces[faces.len() - 1] {
        return faces.len() - 2;
    }
    let i = faces.partition_point(|&v| v < x);
    (i - 1).min(faces.len() - 2)
}

/// the net pressure force on a body's surface.
#[derive(Clone, Copy, Debug, Default)]
pub struct SurfaceForce {
    /// the drag-direction force.
    pub fx: f64,
    /// the lift-direction force.
    pub fy: f64,
    /// the wetted surface the integral walked.
    pub surface: f64,
}

/// the polygon's signed area, positive when the winding is counter-clockwise.
fn signed_area(verts: &[(f64, f64)]) -> f64 {
    let n = verts.len();
    if n < 3 {
        return 0.0;
    }
    let mut a = 0.0;
    for i in 0..n {
        let (x1, y1) = verts[i];
        let (x2, y2) = verts[(i + 1) % n];
        a += x1 * y2 - x2 * y1;
    }
    a * 0.5
}

/// integrate the surface pressure along a closed boundary.
///
/// the boundary is walked at the cell spacing, so the integral carries the
/// resolution the field actually has. the outward normal comes from the
/// polygon's winding, so a clockwise and a counter-clockwise loop give the
/// same answer.
///
/// the revolved flag turns the planar integral into a body of revolution's:
/// a surface patch at radius r carries its strip over the full
/// circumference, so it weighs 2 * pi * r.
fn integrate_boundary(
    g: &Grid2d,
    verts: &[(f64, f64)],
    pressure: &dyn Fn(f64, f64) -> f64,
    revolved: bool,
) -> SurfaceForce {
    let n = verts.len();
    if n < 3 {
        return SurfaceForce::default();
    }
    let area = signed_area(verts);
    if area == 0.0 {
        return SurfaceForce::default();
    }
    let mut out = SurfaceForce::default();
    // the sample spacing follows the cell size, so the boundary is walked
    // at the resolution the field actually carries.
    let h = g.dx.min(g.dy).max(1e-30);
    for i in 0..n {
        let (ax, ay) = verts[i];
        let (bx, by) = verts[(i + 1) % n];
        let (ex, ey) = (bx - ax, by - ay);
        let len = (ex * ex + ey * ey).sqrt();
        if len <= 0.0 {
            continue;
        }
        // the edge direction rotated a quarter turn, oriented away from
        // the interior by the polygon's winding.
        let (mut nx, mut ny) = (-ey / len, ex / len);
        if area > 0.0 {
            nx = -nx;
            ny = -ny;
        }
        let steps = ((len / h).ceil() as usize).max(1);
        let ds = len / steps as f64;
        for s in 0..steps {
            let t = (s as f64 + 0.5) / steps as f64;
            let (px, py) = (ax + t * ex, ay + t * ey);
            // a boundary that leaves the grid has no fluid beside it, so the
            // patch carries no pressure: the march never solved for it. a
            // body that hangs off the grid edge is only half in the flow.
            if px < g.xmin || px > g.xmax || py < g.ymin || py > g.ymax {
                continue;
            }
            let p = pressure(px, py);
            // a revolved surface patch carries its strip's circumference.
            let weight = if revolved {
                2.0 * std::f64::consts::PI * py.abs()
            } else {
                1.0
            };
            // the pressure pushes inward on the body.
            out.fx -= p * nx * ds * weight;
            out.fy -= p * ny * ds * weight;
            out.surface += ds * weight;
        }
    }
    out
}

/// the net pressure force on a planar body's boundary, per unit depth.
pub fn planar_surface_force(
    g: &Grid2d,
    verts: &[(f64, f64)],
    pressure: &dyn Fn(f64, f64) -> f64,
) -> SurfaceForce {
    integrate_boundary(g, verts, pressure, false)
}

/// the net pressure force on a body of revolution, revolved about the axis.
pub fn revolved_surface_force(
    g: &Grid2d,
    verts: &[(f64, f64)],
    pressure: &dyn Fn(f64, f64) -> f64,
) -> SurfaceForce {
    integrate_boundary(g, verts, pressure, true)
}

/// the reference dimensions a planar section's coefficients use: the chord
/// (the longest vertex-to-vertex span) and the planform area (the enclosed
/// polygon area). a planar section carries its coefficients per unit depth,
/// so the reference area is the chord times one unit of depth.
pub fn polygon_reference_dimensions(verts: &[(f64, f64)]) -> (f64, f64) {
    let n = verts.len();
    if n < 2 {
        return (0.0, 0.0);
    }
    let mut chord: f64 = 0.0;
    for i in 0..n {
        for j in i + 1..n {
            let dx = verts[i].0 - verts[j].0;
            let dy = verts[i].1 - verts[j].1;
            chord = chord.max((dx * dx + dy * dy).sqrt());
        }
    }
    (chord, signed_area(verts).abs())
}

/// a pressure sampler that reads the first FLUID cell off the wall.
///
/// a body cell holds the solid fill, not the flow, so a surface point that
/// lands inside the staircase must step out to the fluid cell beside it.
/// the search walks the cells around the point in order of increasing
/// distance and takes the first one that is not solid.
pub fn nearest_fluid_pressure<'a>(
    g: &'a Grid2d,
    p_field: &'a [f64],
    solid: &'a [bool],
) -> impl Fn(f64, f64) -> f64 + 'a {
    move |x: f64, y: f64| {
        let i0 = column_of(&g.faces_x, x);
        let j0 = column_of(&g.faces_y, y);
        let mut best: Option<(f64, usize)> = None;
        // search the cells within a small window: the surface point is at
        // most a cell away from the fluid cell that carries the pressure.
        for dj in -3i32..=3 {
            for di in -3i32..=3 {
                let i = i0 as i32 + di;
                let j = j0 as i32 + dj;
                if i < 0 || j < 0 || i >= g.nx as i32 || j >= g.ny as i32 {
                    continue;
                }
                let k = j as usize * g.nx + i as usize;
                if solid.get(k).copied().unwrap_or(false) {
                    continue;
                }
                let dx = g.centers_x[k] - x;
                let dy = g.centers_y[k] - y;
                let d2 = dx * dx + dy * dy;
                if best.as_ref().map_or(true, |(bd, _)| d2 < *bd) {
                    best = Some((d2, k));
                }
            }
        }
        match best {
            Some((_, k)) => p_field[k],
            // no fluid cell within reach: fall back to the cell the point
            // lands in, so a sliver's tip contributes the field it sits in
            // rather than a zero that would read as a vacuum.
            None => {
                let k = j0 * g.nx + i0;
                p_field.get(k).copied().unwrap_or(0.0)
            }
        }
    }
}

/// the net pressure force on an immersed polygon, read from the field.
///
/// the surface pressure comes from the first fluid cell off the wall, so a
/// body's solid fill never leaks into its own coefficient.
pub fn polygon_body_force(
    g: &Grid2d,
    verts: &[(f64, f64)],
    p_field: &[f64],
    solid: &[bool],
) -> SurfaceForce {
    let pressure = nearest_fluid_pressure(g, p_field, solid);
    planar_surface_force(g, verts, &pressure)
}
