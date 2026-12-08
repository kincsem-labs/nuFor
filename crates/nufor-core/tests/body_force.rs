//! contract test: the polygon-edge surface-force integral.
//!
//! a planar section's force coefficients come from integrating the surface
//! pressure along the body boundary and normalizing by the freestream
//! dynamic pressure times the reference area (the chord times one unit of
//! depth). the band-cell proxy this replaces counted fluid cells near the
//! wall, so its area scaled with the grid and its load missed the wetted
//! perimeter.
//!
//! the contracts:
//! - a uniform-pressure body in a uniform flow carries no net force: the
//!   constant pressure cancels around the closed boundary.
//! - the load on a closed body under a linear pressure field matches
//!   Green's theorem, which is exact for that field.
//! - the surface pressure is read from the first FLUID cell off the wall,
//!   never from a solid cell, so the freestream solid fill cannot leak
//!   into the integral.
//! - refining the grid converges the load instead of scaling it.
//! - a degenerate body (fewer than three vertices) returns no force rather
//!   than a garbage number.

use nufor_core::body_force::{nearest_fluid_pressure, planar_surface_force, SurfaceForce};
use nufor_core::{grid2d, Grid2d};

fn square() -> Vec<(f64, f64)> {
    vec![(-0.4, -0.4), (0.4, -0.4), (0.4, 0.4), (-0.4, 0.4)]
}

/// the load on a closed body under p = p0 + px*x + py*y, from Green's theorem.
///
/// for a counter-clockwise polygon the outward normal of an edge (ex, ey) is
/// (ey, -ex)/len, so n_x ds = dy and n_y ds = -dx. the pressure force is
/// F = -integral(p n ds), so F_x = -integral(p dy) and F_y = +integral(p dx).
/// green's theorem turns those into area integrals of the field's slope.
fn green_reference(_p0: f64, px: f64, py: f64, verts: &[(f64, f64)]) -> (f64, f64) {
    let n = verts.len();
    let mut area2 = 0.0;
    for i in 0..n {
        let (x1, y1) = verts[i];
        let (x2, y2) = verts[(i + 1) % n];
        area2 += x1 * y2 - x2 * y1;
    }
    let area = area2 * 0.5;
    // F_x = -integral(p dy) = -integral(px * x dy) = -px * area
    // F_y = +integral(p dx) = +integral(py * y dx) = -py * area
    // (the p0 and the linear-in-the-other-coordinate terms vanish around a
    // closed loop).
    (-px * area, -py * area)
}

/// a pressure sampler that reads the cell containing the point.
fn cell_pressure<'a>(g: &'a Grid2d, p_field: &'a [f64]) -> impl Fn(f64, f64) -> f64 + 'a {
    move |x: f64, y: f64| {
        let i = ((x - g.xmin) / g.dx).floor().clamp(0.0, (g.nx - 1) as f64) as usize;
        let j = ((y - g.ymin) / g.dy).floor().clamp(0.0, (g.ny - 1) as f64) as usize;
        p_field[j * g.nx + i]
    }
}

#[test]
fn a_uniform_pressure_body_carries_no_net_force() {
    let g = grid2d(64, 64, -1.0, 1.0, -1.0, 1.0).unwrap();
    let p_field = vec![101325.0; g.nx * g.ny];
    let p = cell_pressure(&g, &p_field);
    let got: SurfaceForce = planar_surface_force(&g, &square(), &p);
    assert!(
        got.fx.abs() < 1.0 && got.fy.abs() < 1.0,
        "uniform pressure must cancel around the closed body: fx {}, fy {}",
        got.fx,
        got.fy
    );
    assert!(
        (got.surface - 3.2).abs() < 0.02,
        "perimeter {} should be the square's 3.2 m",
        got.surface
    );
}

#[test]
fn the_load_matches_greens_theorem() {
    let g = grid2d(160, 160, -1.0, 1.0, -1.0, 1.0).unwrap();
    let verts = square();
    // a linear pressure field: the closed-body load is exactly the area
    // integral of the field's slope.
    let p_field: Vec<f64> = (0..g.nx * g.ny)
        .map(|k| 1000.0 + 10.0 * g.centers_x[k] + 5.0 * g.centers_y[k])
        .collect();
    let p = cell_pressure(&g, &p_field);
    let got = planar_surface_force(&g, &verts, &p);
    let (ex, ey) = green_reference(1000.0, 10.0, 5.0, &verts);
    assert!(
        (got.fx - ex).abs() < 0.05 * ex.abs().max(1.0),
        "fx {} vs Green's theorem {}",
        got.fx,
        ex
    );
    assert!(
        (got.fy - ey).abs() < 0.05 * ey.abs().max(1.0),
        "fy {} vs Green's theorem {}",
        got.fy,
        ey
    );
}

#[test]
fn the_surface_pressure_comes_from_the_fluid_cell() {
    // a solid patch holding a different pressure than the flow around it:
    // the integral must read the fluid side, or the solid fill leaks into
    // the coefficient.
    let g = grid2d(80, 80, -1.0, 1.0, -1.0, 1.0).unwrap();
    let verts = square();
    // the body interior (|x| < 0.4, |y| < 0.4) holds a bogus pressure;
    // everything else holds the freestream.
    let mut p_field = vec![101325.0; g.nx * g.ny];
    let mut solid = vec![false; g.nx * g.ny];
    for j in 0..g.ny {
        for i in 0..g.nx {
            let (x, y) = (g.centers_x[j * g.nx + i], g.centers_y[j * g.nx + i]);
            if x.abs() < 0.4 && y.abs() < 0.4 {
                solid[j * g.nx + i] = true;
                p_field[j * g.nx + i] = 1.0;
            }
        }
    }
    let p = nearest_fluid_pressure(&g, &p_field, &solid);
    let got = planar_surface_force(&g, &verts, &p);
    // a uniform freestream around the body cancels, whatever the interior
    // holds.
    assert!(
        got.fx.abs() < 5.0 && got.fy.abs() < 5.0,
        "the solid fill leaked into the force: fx {}, fy {}",
        got.fx,
        got.fy
    );
}

#[test]
fn refining_the_grid_converges_the_load() {
    // the load must converge as the grid refines, not scale with the cell
    // count the way the band-cell proxy did.
    let verts = square();
    let (ex, ey) = green_reference(1000.0, 10.0, 5.0, &verts);
    let mut errs = Vec::new();
    for n in [64usize, 128, 256] {
        let g = grid2d(n, n, -1.0, 1.0, -1.0, 1.0).unwrap();
        let p_field: Vec<f64> = (0..g.nx * g.ny)
            .map(|k| 1000.0 + 10.0 * g.centers_x[k] + 5.0 * g.centers_y[k])
            .collect();
        let p = cell_pressure(&g, &p_field);
        let got = planar_surface_force(&g, &verts, &p);
        errs.push(((got.fx - ex).abs(), (got.fy - ey).abs()));
    }
    assert!(
        errs[0].0 > errs[2].0 && errs[0].1 > errs[2].1,
        "the load did not converge with the grid: {:?}",
        errs
    );
    assert!(
        errs[2].0 < 0.03 * ex.abs() && errs[2].1 < 0.03 * ey.abs(),
        "the finest grid is still far off: {:?}",
        errs
    );
}

#[test]
fn a_degenerate_body_reports_no_force() {
    let g = grid2d(32, 32, -1.0, 1.0, -1.0, 1.0).unwrap();
    let p_field = vec![101325.0; g.nx * g.ny];
    let p = cell_pressure(&g, &p_field);
    // two points make no closed body.
    let got = planar_surface_force(&g, &[(0.0, 0.0), (0.1, 0.0)], &p);
    assert!(got.fx == 0.0 && got.fy == 0.0 && got.surface == 0.0);
}
