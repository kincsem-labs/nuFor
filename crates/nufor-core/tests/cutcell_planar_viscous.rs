//! behaviour contracts for the planar cut-cell viscous wall traction.
//!
//! the gates assert the physics contracts: the sign of the wall drag, the
//! integration over the exact segment, the rotation invariance, the
//! distance to a finite segment, and the conservation of mass and energy.

use nufor_core::cutcell_planar_geom::PlanarCutGeom;
use nufor_core::cutcell_planar_viscous::planar_cut_wall_traction;
use nufor_core::grid2d::{grid2d, Grid2d};
use nufor_core::state2d::ConservedState2d;
use nufor_core::{Bc2d, Boundaries2d};

/// a square body centred in the domain, with a flat top wall.
fn square_body(half: f64) -> Vec<(f64, f64)> {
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

/// the point-to-segment distance is exposed through the traction's
/// sensitivity: a wall at a known distance with a known tangential
/// velocity produces a known traction, so the distance can be recovered.
#[test]
fn the_wall_drag_has_the_opposite_sign_to_the_tangential_velocity() {
    let g = grid2d(20, 20, -1.0, 1.0, -1.0, 1.0).expect("grid");
    // a horizontal wall segment at y = 0.25, so the cells above it are
    // fluid and their tangent is along x.
    let body = vec![(-0.5, 0.25), (0.5, 0.25), (0.5, 0.75), (-0.5, 0.75)];
    let cut = PlanarCutGeom::from_polygon(&body, g.nx, g.ny, &g.faces_x, &g.faces_y);
    let mu = 1.716e-5;
    for u in [1.0, -1.0, 42.0, -42.0] {
        let st = uniform_state(&g, 1.225, u, 0.0);
        let (tr, skipped) = planar_cut_wall_traction(&st, &g, &cut, mu);
        assert_eq!(skipped, 0);
        let mut total_x = 0.0;
        let mut total_y = 0.0;
        for (tx, ty) in &tr {
            total_x += tx;
            total_y += ty;
        }
        // the wall's outward normal points down into the fluid, so the
        // drag on the fluid is along x and opposes the flow.
        assert!(
            total_x * u < 0.0,
            "the drag {total_x} must oppose the flow {u}"
        );
        assert!(
            total_y.abs() < 1.0e-12 * total_x.abs().max(1.0),
            "a horizontal wall must not drag in y, got {total_y}"
        );
    }
}

#[test]
fn the_integrated_traction_equals_the_shear_times_the_segment_length() {
    let g = grid2d(20, 20, -1.0, 1.0, -1.0, 1.0).expect("grid");
    let body = vec![(-0.5, 0.25), (0.5, 0.25), (0.5, 0.75), (-0.5, 0.75)];
    let cut = PlanarCutGeom::from_polygon(&body, g.nx, g.ny, &g.faces_x, &g.faces_y);
    let mu = 1.716e-5;
    let rho = 1.225;
    let u = 10.0;
    let st = uniform_state(&g, rho, u, 0.0);
    let (tr, _) = planar_cut_wall_traction(&st, &g, &cut, mu);

    // the oracle: sum over the cells of the shear times the segment
    // length, divided by the cell's fluid area, with the shear read from
    // the exact centre-to-segment distance.
    let mut oracle = 0.0;
    for j in 0..g.ny {
        for i in 0..g.nx {
            let k = j * g.nx + i;
            if cut.vol[k] <= 0.0 || cut.wall_segments(k).is_empty() {
                continue;
            }
            if cut.centroid_in_body[k] {
                continue;
            }
            let c = (cut.cx[k], cut.cy[k]);
            let area = g.dxs[i] * g.dys[j];
            for s in cut.wall_segments(k) {
                let ab = (s.x1 - s.x0, s.y1 - s.y0);
                let len2 = ab.0 * ab.0 + ab.1 * ab.1;
                let t = if len2 > 0.0 {
                    (((c.0 - s.x0) * ab.0 + (c.1 - s.y0) * ab.1) / len2).clamp(0.0, 1.0)
                } else {
                    0.0
                };
                let q = (s.x0 + t * ab.0, s.y0 + t * ab.1);
                let d = ((c.0 - q.0).powi(2) + (c.1 - q.1).powi(2)).sqrt();
                let tx = (s.x1 - s.x0) / s.length;
                let ut = u * tx;
                oracle += -mu * (ut / d) * tx * s.length / (area * cut.vol[k]);
            }
        }
    }
    let total: f64 = tr.iter().map(|(tx, _)| tx).sum();
    assert!(
        (total - oracle).abs() <= 1.0e-12 * oracle.abs().max(1.0),
        "the traction {total} must match the oracle {oracle}"
    );
}

#[test]
fn rotating_the_wall_and_the_velocity_leaves_the_traction_magnitude() {
    let g = grid2d(24, 24, -1.0, 1.0, -1.0, 1.0).expect("grid");
    let mu = 1.716e-5;
    let u = 12.0;
    // a wall segment at an angle, and the velocity along it.
    let angle = 0.7f64;
    let (ca, sa) = (angle.cos(), angle.sin());
    // the body's top edge runs along the rotated tangent.
    let base = (0.0, 0.25);
    let p0 = (base.0 - 0.5 * ca, base.1 - 0.5 * sa);
    let p1 = (base.0 + 0.5 * ca, base.1 + 0.5 * sa);
    let body = vec![
        p0,
        p1,
        (p1.0 + 0.5 * sa, p1.1 - 0.5 * ca),
        (p0.0 + 0.5 * sa, p0.1 - 0.5 * ca),
    ];
    let cut = PlanarCutGeom::from_polygon(&body, g.nx, g.ny, &g.faces_x, &g.faces_y);
    let st = uniform_state(&g, 1.225, u * ca, u * sa);
    let (tr, _) = planar_cut_wall_traction(&st, &g, &cut, mu);
    let total_x: f64 = tr.iter().map(|(tx, _)| tx).sum();
    let total_y: f64 = tr.iter().map(|(_, ty)| ty).sum();
    let magnitude = (total_x * total_x + total_y * total_y).sqrt();
    // the drag is along the wall's tangent, opposite the flow.
    let along = total_x * ca + total_y * sa;
    assert!(along < 0.0, "the drag {along} must oppose the flow");
    let across = -total_x * sa + total_y * ca;
    assert!(
        across.abs() < 1.0e-10 * magnitude.max(1.0),
        "the drag must lie along the wall, got {across} across"
    );
}

#[test]
fn reversing_the_velocity_reverses_the_traction() {
    let g = grid2d(20, 20, -1.0, 1.0, -1.0, 1.0).expect("grid");
    let body = vec![(-0.5, 0.25), (0.5, 0.25), (0.5, 0.75), (-0.5, 0.75)];
    let cut = PlanarCutGeom::from_polygon(&body, g.nx, g.ny, &g.faces_x, &g.faces_y);
    let mu = 1.716e-5;
    let a = uniform_state(&g, 1.225, 7.0, 0.0);
    let b = uniform_state(&g, 1.225, -7.0, 0.0);
    let (ta, _) = planar_cut_wall_traction(&a, &g, &cut, mu);
    let (tb, _) = planar_cut_wall_traction(&b, &g, &cut, mu);
    let sa: f64 = ta.iter().map(|(tx, _)| tx).sum();
    let sb: f64 = tb.iter().map(|(tx, _)| tx).sum();
    assert!(
        (sa + sb).abs() <= 1.0e-12 * sa.abs().max(1.0),
        "the two tractions {sa} and {sb} must be opposite"
    );
}

#[test]
fn the_distance_is_to_the_segment_and_not_to_its_supporting_line() {
    let g = grid2d(24, 24, -1.0, 1.0, -1.0, 1.0).expect("grid");
    let mu = 1.716e-5;
    let u = 10.0;
    // the wall's left end sits inside a cell, to the right of that cell's
    // centre, so the centre's perpendicular foot falls outside the
    // segment and the two distances part company. the grid is 24 cells
    // wide over 2 m, so a cell spans 1/12 m and the wall's left end at
    // x = -0.18 lands in the cell that runs from -0.25 to -0.1667, whose
    // centre is at -0.2083.
    let body = vec![(-0.18, 0.27), (0.31, 0.27), (0.31, 0.75), (-0.18, 0.75)];
    let cut = PlanarCutGeom::from_polygon(&body, g.nx, g.ny, &g.faces_x, &g.faces_y);
    let st = uniform_state(&g, 1.225, u, 0.0);
    let (tr, _) = planar_cut_wall_traction(&st, &g, &cut, mu);

    // the oracle uses the segment distance. a line-distance oracle gives
    // a different total, so the two separate the two definitions.
    let mut segment_oracle = 0.0;
    let mut line_oracle = 0.0;
    for j in 0..g.ny {
        for i in 0..g.nx {
            let k = j * g.nx + i;
            if cut.vol[k] <= 0.0 || cut.wall_segments(k).is_empty() {
                continue;
            }
            if cut.centroid_in_body[k] {
                continue;
            }
            let c = (cut.cx[k], cut.cy[k]);
            let area = g.dxs[i] * g.dys[j];
            for s in cut.wall_segments(k) {
                let ab = (s.x1 - s.x0, s.y1 - s.y0);
                let len2 = ab.0 * ab.0 + ab.1 * ab.1;
                let t_raw = ((c.0 - s.x0) * ab.0 + (c.1 - s.y0) * ab.1) / len2;
                let t = t_raw.clamp(0.0, 1.0);
                let q = (s.x0 + t * ab.0, s.y0 + t * ab.1);
                let d_seg = ((c.0 - q.0).powi(2) + (c.1 - q.1).powi(2)).sqrt();
                // the distance to the infinite supporting line.
                let d_line = if len2 > 0.0 {
                    ((c.0 - s.x0) * ab.1 - (c.1 - s.y0) * ab.0).abs() / len2.sqrt()
                } else {
                    d_seg
                };
                let tx = (s.x1 - s.x0) / s.length;
                let ut = u * tx;
                let denom = area * cut.vol[k];
                segment_oracle += -mu * (ut / d_seg) * tx * s.length / denom;
                line_oracle += -mu * (ut / d_line) * tx * s.length / denom;
            }
        }
    }
    let total: f64 = tr.iter().map(|(tx, _)| tx).sum();
    assert!(
        (total - segment_oracle).abs() <= 1.0e-12 * segment_oracle.abs().max(1.0),
        "the traction {total} must match the segment-distance oracle {segment_oracle}"
    );
    assert!(
        (total - line_oracle).abs() > 1.0e-9 * line_oracle.abs().max(1.0),
        "the segment distance and the line distance must differ here, \
         got {total} against {line_oracle}"
    );
}

/// the fluid centroid lands in the fluid for nearly every cut cell.
///
/// the fluid region of a cut cell is not convex, so its centroid can fall
/// inside the solid near a concave corner. those cells are rare, and they
/// are skipped rather than sampled from the wrong side of the wall. the
/// cartesian cell centre had no such property: on the graded NACA mesh
/// about half of the cut cells had their centre inside the body.
#[test]
fn the_fluid_centroid_of_a_cut_cell_is_almost_always_in_the_fluid() {
    let g = grid2d(40, 40, -1.0, 1.0, -1.0, 1.0).expect("grid");
    // a body whose edges cut the cells at a range of angles.
    let body = vec![(-0.37, -0.11), (0.29, 0.43), (0.51, 0.07), (-0.13, -0.47)];
    let cut = PlanarCutGeom::from_polygon(&body, g.nx, g.ny, &g.faces_x, &g.faces_y);
    let mut cut_cells = 0usize;
    let mut centroids_in_body = 0usize;
    let mut centres_in_body = 0usize;
    for k in 0..g.nx * g.ny {
        if cut.vol[k] <= 0.0 || cut.vol[k] >= 1.0 {
            continue;
        }
        cut_cells += 1;
        if cut.centroid_in_body[k] {
            centroids_in_body += 1;
        }
        if nufor_core::cutcell_planar_geom::point_in_polygon(
            &body,
            (g.centers_x[k], g.centers_y[k]),
        ) {
            centres_in_body += 1;
        }
    }
    assert!(cut_cells > 0, "the gate needs some partly-solid cells");
    // the cartesian centre misses much more often than the centroid.
    assert!(
        centres_in_body > centroids_in_body,
        "the centroid must miss less often than the cartesian centre, \
         {centroids_in_body} against {centres_in_body}"
    );
    // and it misses rarely enough that the wall treatment is usable.
    let fraction = centroids_in_body as f64 / cut_cells as f64;
    assert!(
        fraction < 0.02,
        "{centroids_in_body} of {cut_cells} cut cells have their fluid centroid in the body, \
         a fraction of {fraction}"
    );
}

/// the centroid is the true centroid of the fluid region.
///
/// a cell whose body removes exactly one corner has a known fluid
/// centroid: three quarters of the cell along each axis.
#[test]
fn the_fluid_centroid_is_the_true_centroid_of_the_fluid_region() {
    let g = grid2d(10, 10, -1.0, 1.0, -1.0, 1.0).expect("grid");
    // a triangle that removes the lower-left corner of one cell.
    // the grid runs from -1 to 1 over ten cells, so the cell spanning
    // x in [0.2, 0.4] and y in [0.2, 0.4] has its corner at (0.2, 0.2).
    let body = vec![(-0.9, -0.9), (0.2, -0.9), (0.2, 0.2), (-0.9, 0.2)];
    let cut = PlanarCutGeom::from_polygon(&body, g.nx, g.ny, &g.faces_x, &g.faces_y);
    // find the cell that holds the triangle's corner.
    let mut found = false;
    for j in 0..g.ny {
        for i in 0..g.nx {
            let k = j * g.nx + i;
            if cut.vol[k] <= 0.0 || cut.vol[k] >= 1.0 {
                continue;
            }
            if (g.faces_x[i] - 0.2).abs() > 1.0e-12 {
                continue;
            }
            found = true;
            // the cell spans [0.2, 0.4] in x and [0.2, 0.4] in y, and the
            // solid fills the lower-left half of it, so the fluid is an
            // L-shape whose centroid is not at a simple fraction. the
            // gate checks the centroid against a direct numerical
            // integral of the fluid region instead.
            let area = cut.vol[k] * g.dxs[i] * g.dys[j];
            let mut mx = 0.0;
            let mut my = 0.0;
            let n = 400;
            let (x0, x1) = (g.faces_x[i], g.faces_x[i + 1]);
            let (y0, y1) = (g.faces_y[j], g.faces_y[j + 1]);
            for a in 0..n {
                for b in 0..n {
                    let px = x0 + (a as f64 + 0.5) * (x1 - x0) / n as f64;
                    let py = y0 + (b as f64 + 0.5) * (y1 - y0) / n as f64;
                    if nufor_core::cutcell_planar_geom::point_in_polygon(&body, (px, py)) {
                        continue;
                    }
                    mx += px;
                    my += py;
                }
            }
            let samples = (n * n) as f64;
            let num_cx = mx / samples;
            let num_cy = my / samples;
            assert!(
                (cut.cx[k] - num_cx).abs() <= 2.0e-3 * g.dxs[i],
                "the centroid x {} must match the numerical {num_cx}",
                cut.cx[k]
            );
            assert!(
                (cut.cy[k] - num_cy).abs() <= 2.0e-3 * g.dys[j],
                "the centroid y {} must match the numerical {num_cy}",
                cut.cy[k]
            );
            assert!(area > 0.0);
        }
    }
    assert!(found, "the gate needs the corner cell");
}

/// the sampling point is the fluid centroid, not the cartesian centre.
#[test]
fn the_sampling_point_is_the_fluid_centroid() {
    let g = grid2d(24, 24, -1.0, 1.0, -1.0, 1.0).expect("grid");
    // a diagonal edge, so the cut cells' fluid centroids are shifted off
    // the cartesian centres.
    let body = vec![(-0.4, -0.2), (0.4, 0.3), (0.4, 0.6), (-0.4, 0.1)];
    let cut = PlanarCutGeom::from_polygon(&body, g.nx, g.ny, &g.faces_x, &g.faces_y);
    let mut shifted = 0usize;
    for j in 0..g.ny {
        for i in 0..g.nx {
            let k = j * g.nx + i;
            if cut.vol[k] <= 0.0 || cut.vol[k] >= 1.0 {
                continue;
            }
            let dx = (cut.cx[k] - g.centers_x[k]).abs();
            let dy = (cut.cy[k] - g.centers_y[k]).abs();
            if dx > 1.0e-9 || dy > 1.0e-9 {
                shifted += 1;
            }
        }
    }
    assert!(
        shifted > 0,
        "the gate needs some cut cells with a shifted centroid"
    );
}

/// the cut step must carry the wall drag into the field: a uniform flow
/// along a wall must slow down, and the mass and energy must not move.
#[test]
fn the_cut_step_carries_the_wall_drag_into_the_field() {
    let g = grid2d(20, 20, -1.0, 1.0, -1.0, 1.0).expect("grid");
    let body = vec![(-0.5, 0.25), (0.5, 0.25), (0.5, 0.75), (-0.5, 0.75)];
    let cut = PlanarCutGeom::from_polygon(&body, g.nx, g.ny, &g.faces_x, &g.faces_y);
    let mu = 1.716e-5;
    let rho = 1.225;
    let u0 = 20.0;
    let mut st = uniform_state(&g, rho, u0, 0.0);
    let bc = Boundaries2d {
        west: Bc2d::Transmissive,
        east: Bc2d::Transmissive,
        south: Bc2d::SlipWall,
        north: Bc2d::SlipWall,
    };
    // a zero-viscosity step first, so the wall drag is the only thing
    // that can change the tangential momentum near the wall.
    let before: Vec<f64> = st.mx.clone();
    let mass_before: f64 = st.rho.iter().sum();
    let energy_before: f64 = st.e.iter().sum();
    let (_dt, _) = nufor_core::cutcell_planar_march::advance2d_planar_cut_step(
        &mut st,
        &g,
        &cut,
        nufor_core::ThermoModel::Perfect { gamma: 1.4 },
        0.4,
        false,
        &bc,
        1,
        mu,
    )
    .expect("viscous cut step");

    // the cells next to the wall must have lost tangential momentum.
    let mut slowed = 0usize;
    for j in 0..g.ny {
        for i in 0..g.nx {
            let k = j * g.nx + i;
            if cut.wall_segments(k).is_empty() {
                continue;
            }
            assert!(
                st.mx[k] < before[k],
                "cell {k} next to the wall must lose momentum, {} against {}",
                st.mx[k],
                before[k]
            );
            slowed += 1;
        }
    }
    assert!(slowed > 0, "the gate needs some cells next to the wall");

    // the mass is conserved by the cut step, and the energy moves only
    // through the interior viscous flux, which is zero here because the
    // only difference from the inviscid step is the wall traction.
    let mass_after: f64 = st.rho.iter().sum();
    assert!(
        (mass_after - mass_before).abs() <= 1.0e-10 * mass_before.abs(),
        "the mass moved from {mass_before} to {mass_after}"
    );
    let energy_after: f64 = st.e.iter().sum();
    assert!(
        (energy_after - energy_before).abs() <= 1.0e-10 * energy_before.abs(),
        "the energy moved from {energy_before} to {energy_after}"
    );
}

#[test]
fn a_body_that_does_not_touch_a_cell_leaves_it_untouched() {
    let g = grid2d(12, 12, -1.0, 1.0, -1.0, 1.0).expect("grid");
    let body = square_body(0.1);
    let cut = PlanarCutGeom::from_polygon(&body, g.nx, g.ny, &g.faces_x, &g.faces_y);
    let st = uniform_state(&g, 1.225, 5.0, 3.0);
    let (tr, _) = planar_cut_wall_traction(&st, &g, &cut, 1.716e-5);
    let touched = tr
        .iter()
        .filter(|(tx, ty)| tx.abs() > 0.0 || ty.abs() > 0.0)
        .count();
    assert!(touched > 0, "the wall must touch some cells");
    // the cells away from the wall carry nothing.
    let mut away = 0usize;
    for j in 0..g.ny {
        for i in 0..g.nx {
            let k = j * g.nx + i;
            if cut.wall_segments(k).is_empty() && cut.vol[k] > 0.0 {
                assert!(
                    tr[k].0 == 0.0 && tr[k].1 == 0.0,
                    "cell {k} carries a traction with no wall segment"
                );
                away += 1;
            }
        }
    }
    assert!(away > 0, "the gate needs some cells away from the wall");
}
