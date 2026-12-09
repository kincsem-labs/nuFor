//! behaviour contracts for the planar cut-cell surface force.
//!
//! the cut lane reads the pressure from the cut cell that owns each exact
//! wall segment and adds the no-slip wall's viscous traction over the same
//! segment. the contracts cover closed-polygon cancellation, the projected
//! area, agreement with the staircase lane, and the sign of wall drag.

use nufor_core::body_force::polygon_body_force;
use nufor_core::cutcell_planar_force::planar_cut_surface_force;
use nufor_core::cutcell_planar_geom::{point_in_polygon, PlanarCutGeom};
use nufor_core::grid2d::{grid2d, Grid2d};
use nufor_core::state2d::ConservedState2d;

/// a square body centred in the domain.
fn square(half: f64) -> Vec<(f64, f64)> {
    vec![(-half, -half), (half, -half), (half, half), (-half, half)]
}

/// a uniform tangential velocity field.
fn uniform_state(g: &Grid2d, rho: f64, u: f64, v: f64) -> ConservedState2d {
    let n = g.nx * g.ny;
    let p = 101325.0;
    let gamma = 1.4;
    let et = p / (gamma - 1.0) + 0.5 * (u * u + v * v);
    ConservedState2d {
        rho: vec![rho; n],
        mx: vec![rho * u; n],
        my: vec![rho * v; n],
        e: vec![rho * et; n],
    }
}

/// the naca 768 section with 479 vertices.
fn naca768(chord: f64) -> Vec<(f64, f64)> {
    let thickness = |t: f64| {
        5.0 * chord
            * (0.2969 * t.sqrt() - 0.1260 * t - 0.3516 * t * t + 0.2843 * t * t * t
                - 0.1036 * t * t * t * t)
    };
    let mut upper = Vec::new();
    let mut lower = Vec::new();
    for k in 0..240 {
        let t = k as f64 / 239.0;
        upper.push((t * chord, thickness(t)));
        lower.push((t * chord, -thickness(t)));
    }
    upper.reverse();
    lower.pop();
    upper.extend(lower);
    upper
}

/// the staircase solid mask for a polygon.
fn solid_mask(g: &Grid2d, poly: &[(f64, f64)]) -> Vec<bool> {
    (0..g.nx * g.ny)
        .map(|k| point_in_polygon(poly, (g.centers_x[k], g.centers_y[k])))
        .collect()
}

#[test]
fn uniform_pressure_cancels_around_a_closed_polygon() {
    let g = grid2d(64, 64, -1.0, 1.0, -1.0, 1.0).expect("grid");
    let body = square(0.37);
    let cut = PlanarCutGeom::from_polygon(&body, g.nx, g.ny, &g.faces_x, &g.faces_y);
    let wall_count: usize = (0..g.nx * g.ny).map(|k| cut.wall_segments(k).len()).sum();
    assert!(
        wall_count > 0,
        "the cut geometry must contain wall segments"
    );
    let pressure = vec![101325.0; g.nx * g.ny];
    let force = planar_cut_surface_force(&g, &cut, &pressure, None, 0.0).expect("force");
    assert!(
        force.fx.abs() < 1.0e-6 * 101325.0 * body.len() as f64,
        "uniform pressure must cancel in x, got {}",
        force.fx
    );
    assert!(
        force.fy.abs() < 1.0e-6 * 101325.0 * body.len() as f64,
        "uniform pressure must cancel in y, got {}",
        force.fy
    );
    assert!(
        (force.surface - 2.96).abs() < 1.0e-10,
        "the exact wall length must be the square perimeter, got {}",
        force.surface
    );
}

#[test]
fn the_cut_lane_agrees_with_the_staircase_lane_on_the_same_naca_field() {
    let g = grid2d(320, 320, -0.1, 0.3, -0.1, 0.1).expect("grid");
    let body = naca768(0.1);
    assert_eq!(body.len(), 479);
    let cut = PlanarCutGeom::from_polygon(&body, g.nx, g.ny, &g.faces_x, &g.faces_y);
    let pressure: Vec<f64> = (0..g.nx * g.ny)
        .map(|k| 1000.0 + 10.0 * g.centers_x[k] + 5.0 * g.centers_y[k])
        .collect();
    let cut_force = planar_cut_surface_force(&g, &cut, &pressure, None, 0.0).expect("cut force");
    let solid = solid_mask(&g, &body);
    let stair_force = polygon_body_force(&g, &body, &pressure, &solid);
    let stair_mag = (stair_force.fx * stair_force.fx + stair_force.fy * stair_force.fy).sqrt();
    let error =
        ((cut_force.fx - stair_force.fx).powi(2) + (cut_force.fy - stair_force.fy).powi(2)).sqrt();
    let relative = error / stair_mag.max(1.0e-30);
    eprintln!(
        "naca cut versus staircase force: relative error {relative:.12}, cut ({}, {}), staircase ({}, {})",
        cut_force.fx, cut_force.fy, stair_force.fx, stair_force.fy
    );
    assert!(
        relative <= 1.0e-2,
        "naca cut force ({}, {}) and staircase force ({}, {}) differ by {} relative",
        cut_force.fx,
        cut_force.fy,
        stair_force.fx,
        stair_force.fy,
        relative
    );
}

#[test]
fn the_cut_lane_agrees_with_the_staircase_lane_on_the_same_field() {
    let g = grid2d(320, 320, -1.0, 1.0, -1.0, 1.0).expect("grid");
    let body = square(0.37);
    let cut = PlanarCutGeom::from_polygon(&body, g.nx, g.ny, &g.faces_x, &g.faces_y);
    let pressure: Vec<f64> = (0..g.nx * g.ny)
        .map(|k| 1000.0 + 10.0 * g.centers_x[k] + 5.0 * g.centers_y[k])
        .collect();
    let cut_force = planar_cut_surface_force(&g, &cut, &pressure, None, 0.0).expect("cut force");
    let solid = solid_mask(&g, &body);
    let stair_force = polygon_body_force(&g, &body, &pressure, &solid);
    let stair_mag = (stair_force.fx * stair_force.fx + stair_force.fy * stair_force.fy).sqrt();
    let error =
        ((cut_force.fx - stair_force.fx).powi(2) + (cut_force.fy - stair_force.fy).powi(2)).sqrt();
    let relative = error / stair_mag.max(1.0e-30);
    eprintln!(
        "cut versus staircase force: relative error {relative:.12}, cut ({}, {}), staircase ({}, {})",
        cut_force.fx, cut_force.fy, stair_force.fx, stair_force.fy
    );
    assert!(
        relative <= 5.0e-3,
        "cut force ({}, {}) and staircase force ({}, {}) differ by {} relative",
        cut_force.fx,
        cut_force.fy,
        stair_force.fx,
        stair_force.fy,
        relative
    );
}

#[test]
fn a_tilted_polygon_cancels_uniform_pressure_and_matches_a_linear_field() {
    let g = grid2d(320, 320, -1.0, 1.0, -1.0, 1.0).expect("grid");
    let angle = 0.4f64;
    let (ca, sa) = (angle.cos(), angle.sin());
    let half = 0.3f64;
    let body = vec![
        (-half * ca - half * sa, -half * sa + half * ca),
        (half * ca - half * sa, half * sa + half * ca),
        (half * ca + half * sa, half * sa - half * ca),
        (-half * ca + half * sa, -half * sa - half * ca),
    ];
    let cut = PlanarCutGeom::from_polygon(&body, g.nx, g.ny, &g.faces_x, &g.faces_y);
    let p0 = 1000.0;
    let uniform = vec![p0; g.nx * g.ny];
    let uniform_force =
        planar_cut_surface_force(&g, &cut, &uniform, None, 0.0).expect("uniform force");
    assert!(
        uniform_force.fx.abs() < 1.0e-6 * p0 * body.len() as f64,
        "uniform pressure must cancel on the tilted polygon, got {}",
        uniform_force.fx
    );
    assert!(
        uniform_force.fy.abs() < 1.0e-6 * p0 * body.len() as f64,
        "uniform pressure must cancel on the tilted polygon, got {}",
        uniform_force.fy
    );

    let px = 10.0;
    let py = 5.0;
    let linear: Vec<f64> = (0..g.nx * g.ny)
        .map(|k| p0 + px * g.centers_x[k] + py * g.centers_y[k])
        .collect();
    let force = planar_cut_surface_force(&g, &cut, &linear, None, 0.0).expect("linear force");
    let area = 4.0 * half * half;
    let expected = (-px * area, -py * area);
    let relative = ((force.fx - expected.0).powi(2) + (force.fy - expected.1).powi(2)).sqrt()
        / (expected.0.powi(2) + expected.1).powi(2).sqrt();
    assert!(
        relative <= 1.0e-3,
        "tilted linear-field force ({}, {}) must match ({}, {})",
        force.fx,
        force.fy,
        expected.0,
        expected.1
    );
}

#[test]
fn viscous_wall_drag_has_the_correct_sign() {
    let g = grid2d(80, 80, -1.0, 1.0, -1.0, 1.0).expect("grid");
    let body = square(0.27);
    let cut = PlanarCutGeom::from_polygon(&body, g.nx, g.ny, &g.faces_x, &g.faces_y);
    let pressure = vec![0.0; g.nx * g.ny];
    let state = uniform_state(&g, 1.225, 20.0, 0.0);
    let mu = 1.716e-5;
    let force = planar_cut_surface_force(&g, &cut, &pressure, Some(&state), mu).expect("force");
    assert!(
        force.fx > 0.0,
        "the body must be dragged in the flow direction, got {}",
        force.fx
    );
    assert!(
        force.fy.abs() <= 1.0e-12 * force.fx.abs(),
        "a horizontal wall must not drag sideways, got {}",
        force.fy
    );
}
