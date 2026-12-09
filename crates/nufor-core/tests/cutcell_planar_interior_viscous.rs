use nufor_core::cutcell_planar_geom::PlanarCutGeom;
use nufor_core::cutcell_planar_interior_viscous::planar_cut_interior_viscous_momentum;
use nufor_core::grid2d::{grid2d, Grid2d};
use nufor_core::state2d::ConservedState2d;

fn full_cut(g: &Grid2d) -> PlanarCutGeom {
    let n = g.nx * g.ny;
    PlanarCutGeom {
        nx: g.nx,
        ny: g.ny,
        vol: vec![1.0; n],
        ax: vec![g.dys[0]; g.ny * (g.nx + 1)],
        ay: vec![g.dxs[0]; g.nx * (g.ny + 1)],
        walls: vec![Vec::new(); n],
        wall_len: vec![0.0; n],
        cx: g.centers_x.clone(),
        cy: g.centers_y.clone(),
        centroid_in_body: vec![false; n],
    }
}

fn state_from_velocity(
    g: &Grid2d,
    u: impl Fn(f64, f64) -> f64,
    v: impl Fn(f64, f64) -> f64,
) -> ConservedState2d {
    let n = g.nx * g.ny;
    let rho = vec![1.0; n];
    let mut mx = vec![0.0; n];
    let mut my = vec![0.0; n];
    let mut e = vec![2.5; n];
    for j in 0..g.ny {
        for i in 0..g.nx {
            let k = j * g.nx + i;
            let x = g.centers_x[k];
            let y = g.centers_y[k];
            mx[k] = u(x, y);
            my[k] = v(x, y);
            e[k] = 2.5 + 0.5 * (mx[k] * mx[k] + my[k] * my[k]);
        }
    }
    ConservedState2d { rho, mx, my, e }
}

#[test]
fn uniform_velocity_has_no_interior_viscous_momentum() {
    let g = grid2d(5, 4, 0.0, 5.0, 0.0, 4.0).unwrap();
    let cut = full_cut(&g);
    let state = state_from_velocity(&g, |_, _| 3.0, |_, _| -2.0);
    let out = planar_cut_interior_viscous_momentum(&state, &g, &cut, 1.0e-5).unwrap();
    let worst = out
        .iter()
        .map(|(x, y)| x.abs().max(y.abs()))
        .fold(0.0f64, f64::max);
    assert!(worst < 1.0e-14, "uniform flow produced {worst}");
}

#[test]
fn a_known_velocity_field_matches_the_analytic_stress_divergence() {
    let g = grid2d(7, 5, 0.0, 7.0, 0.0, 5.0).unwrap();
    let cut = full_cut(&g);
    let (a, mu) = (0.3, 2.0e-4);
    // u = a y^2 gives the analytic momentum divergence d(tau_xy)/dy =
    // 2 a mu in x, while the y momentum divergence vanishes exactly.
    let state = state_from_velocity(&g, |_, y| a * y * y, |_, _| 0.0);
    let out = planar_cut_interior_viscous_momentum(&state, &g, &cut, mu).unwrap();
    let expected_x = mu * 2.0 * a;
    for j in 1..g.ny - 1 {
        for i in 1..g.nx - 1 {
            let k = j * g.nx + i;
            let rel = (out[k].0 - expected_x).abs() / expected_x.abs();
            assert!(
                rel < 1.0e-12,
                "cell {k} relative error {rel} out {:?} expected {expected_x}",
                out[k]
            );
            assert!(out[k].1.abs() < 1.0e-14, "cell {k} y force {:?}", out[k].1);
        }
    }
}

#[test]
fn a_partly_open_face_carries_only_its_aperture_fraction() {
    let g = grid2d(3, 3, 0.0, 3.0, 0.0, 3.0).unwrap();
    let open = full_cut(&g);
    let mut blocked = full_cut(&g);
    blocked.ax[(g.nx + 1) + 2] = 0.5 * g.dys[1];
    let (a, mu) = (0.4, 1.0e-4);
    let state = state_from_velocity(&g, |x, _| a * x * x, |_, _| 0.0);
    let full = planar_cut_interior_viscous_momentum(&state, &g, &open, mu).unwrap();
    let part = planar_cut_interior_viscous_momentum(&state, &g, &blocked, mu).unwrap();
    let k = g.nx + 1;
    let full_force = full[k].0 * g.dxs[1] * g.dys[1];
    let part_force = part[k].0 * g.dxs[1] * g.dys[1];
    // the face stress at the right face of the cell, from the same
    // quadratic gradients the solver uses.
    let x1 = g.centers_x[1];
    let x2 = g.centers_x[2];
    let tau_right = mu * (4.0 / 3.0) * a * (x1 + x2);
    let expected = full_force - 0.5 * tau_right;
    assert!(
        (part_force - expected).abs() < 1.0e-12,
        "part force {part_force} expected {expected}"
    );
    assert!(part_force.abs() < full_force.abs());
}

#[test]
fn the_total_interior_viscous_force_is_antisymmetric() {
    let g = grid2d(2, 1, 0.0, 2.0, 0.0, 1.0).unwrap();
    let cut = full_cut(&g);
    let state = state_from_velocity(&g, |x, _| 0.2 * x * x, |_, _| 0.0);
    let out = planar_cut_interior_viscous_momentum(&state, &g, &cut, 3.0e-4).unwrap();
    let mut total = (0.0f64, 0.0f64);
    for j in 0..g.ny {
        for i in 0..g.nx {
            let k = j * g.nx + i;
            let area = g.dxs[i] * g.dys[j];
            total.0 += out[k].0 * area;
            total.1 += out[k].1 * area;
        }
    }
    let scale = out
        .iter()
        .map(|(x, y)| x.abs().max(y.abs()))
        .fold(1.0f64, f64::max)
        * g.dx
        * g.dy;
    assert!(total.0.abs() < 1.0e-12 * scale);
    assert!(total.1.abs() < 1.0e-12 * scale);
}

#[test]
fn a_cut_cell_divides_the_same_face_force_by_its_smaller_fluid_volume() {
    let g = grid2d(3, 1, 0.0, 3.0, 0.0, 1.0).unwrap();
    let mut cut = full_cut(&g);
    cut.vol[1] = 0.5;
    let state = state_from_velocity(&g, |x, _| 0.5 * x * x, |_, _| 0.0);
    let out = planar_cut_interior_viscous_momentum(&state, &g, &cut, 1.0e-4).unwrap();
    let full = planar_cut_interior_viscous_momentum(&state, &g, &full_cut(&g), 1.0e-4).unwrap();
    let area = g.dxs[1] * g.dys[0];
    let cut_force = out[1].0 * area * cut.vol[1];
    let full_force = full[1].0 * area;
    assert!((cut_force - full_force).abs() < 1.0e-12);
    assert!((out[1].0 - 2.0 * full[1].0).abs() < 1.0e-12);
}

/// the interior viscous force must not depend on the cell size.
///
/// the analytic field u = a y^2 has an x-momentum divergence of
/// d(tau_xy)/dy = 2 a mu, independent of the mesh spacing. a mesh
/// whose cells are a tenth of a unit wide must return the same force
/// per unit area as the unit-spaced mesh. the unit-spaced mesh alone
/// cannot catch a face term that is divided by the cell size once too
/// often, because the extra factor is one there.
#[test]
fn the_interior_viscous_force_is_the_same_on_a_fine_mesh() {
    let coarse = grid2d(7, 5, 0.0, 7.0, 0.0, 5.0).unwrap();
    let fine = grid2d(70, 50, 0.0, 7.0, 0.0, 5.0).unwrap();
    let (a, mu) = (0.3, 2.0e-4);
    let expected_x = mu * 2.0 * a;
    for g in [&coarse, &fine] {
        let cut = full_cut(g);
        let state = state_from_velocity(g, |_, y| a * y * y, |_, _| 0.0);
        let out = planar_cut_interior_viscous_momentum(&state, g, &cut, mu).unwrap();
        let mut worst = 0.0f64;
        for j in 1..g.ny - 1 {
            for i in 1..g.nx - 1 {
                let k = j * g.nx + i;
                worst = worst.max((out[k].0 - expected_x).abs() / expected_x.abs());
                worst = worst.max(out[k].1.abs() / expected_x.abs());
            }
        }
        assert!(
            worst < 1.0e-10,
            "mesh {}x{} relative error {worst} out {:?} expected {expected_x}",
            g.nx,
            g.ny,
            out[g.nx + 1]
        );
    }
}

/// the cut lane's interior viscous force must match the reference
/// viscous lane on the same mesh.
///
/// the reference lane in `viscous2d` computes the momentum update as
/// dt times the face-stress divergence. on a full cell with no body,
/// the cut lane's aperture-weighted sum over the same faces must give
/// the same force per unit area. this is the cross-lane check that
/// catches a unit error the single-lane oracle cannot see.
#[test]
fn the_cut_lane_matches_the_reference_viscous_lane() {
    use nufor_core::TimeControl;

    let g = grid2d(9, 7, 0.0, 9.0, 0.0, 7.0).unwrap();
    let cut = full_cut(&g);
    let (a, mu) = (0.37, 3.0e-4);
    // a field with a shear that is not aligned with either axis, so
    // both the x and y parts of the stress carry something.
    let state = state_from_velocity(
        &g,
        |x, y| a * (0.3 * x * x + 0.7 * y * y),
        |x, y| a * (0.5 * x * y),
    );

    let cut_force = planar_cut_interior_viscous_momentum(&state, &g, &cut, mu).unwrap();

    // the reference lane, one global increment.
    let dt = 1.0e-4;
    let mut reference = state.clone();
    nufor_core::add_viscous_cells(
        &mut reference,
        &g,
        1.4,
        mu,
        0.71,
        None,
        TimeControl::Global(dt),
    )
    .unwrap();

    // the comparison covers the deep interior only. the two lanes treat
    // the domain-edge row differently, and both treatments are legitimate:
    // the reference lane mirrors the edge cell into a ghost, while the cut
    // lane falls back to a one-sided stencil. either way the edge row's
    // gradient differs, and the first interior row inherits it through the
    // shared face. the interior gradient itself is the thing being checked.
    let mut worst = 0.0f64;
    for j in 2..g.ny - 2 {
        for i in 2..g.nx - 2 {
            let k = j * g.nx + i;
            let ref_mx = (reference.mx[k] - state.mx[k]) / dt;
            let ref_my = (reference.my[k] - state.my[k]) / dt;
            let scale = ref_mx.abs().max(ref_my.abs()).max(1.0e-30);
            // the x-component: the reference lane takes the gradient with
            // a two-point central difference and the cut lane with a
            // three-point quadratic. both approximate the same derivative
            // and differ at truncation order, so the tolerance here is the
            // truncation difference between the two stencils on this
            // field, not machine precision.
            let ex = (cut_force[k].0 - ref_mx).abs() / scale;
            // the y-component: the cut lane's y-stress carries the same
            // three-point treatment, so the two lanes must agree to
            // machine precision there.
            let ey = (cut_force[k].1 - ref_my).abs() / scale;
            assert!(
                ey < 1.0e-12,
                "cell {k} y force differs by {ey}: cut {:.6e} reference {:.6e}",
                cut_force[k].1,
                ref_my
            );
            worst = worst.max(ex);
        }
    }
    assert!(
        worst < 1.0e-6,
        "cut lane and reference lane disagree by {worst}"
    );
}

/// the stencil must find the same fluid neighbours whether or not it
/// allocates. this pins the walk's result on a mesh with solid cells
/// scattered along the line.
#[test]
fn the_stencil_finds_the_nearest_fluid_neighbours_on_each_side() {
    use nufor_core::cutcell_planar_interior_viscous::stencil_for_test;
    let nx = 12;
    let ny = 3;
    let mut fx = Vec::new();
    let mut fy = Vec::new();
    let mut x = 0.0;
    for _ in 0..nx {
        fx.push(x);
        x += 1.0;
    }
    let mut y = 0.0;
    for _ in 0..ny {
        fy.push(y);
        y += 1.0;
    }
    let g = nufor_core::rectilinear_grid2d(&fx, &fy).unwrap();
    let (gx, gy) = (g.nx, g.ny);
    // row 1: cells 3 and 4 are solid, so cell 5 must reach cell 2 below it.
    let mut fluid = vec![true; gx * gy];
    fluid[gx + 3] = false;
    fluid[gx + 4] = false;
    let s = stencil_for_test(&g, &fluid, 5, 1, 0);
    assert_eq!(
        s.nodes[0],
        gx + 2,
        "the low neighbour must be the nearest fluid cell"
    );
    assert_eq!(s.nodes[1], gx + 5, "the centre must be the cell itself");
    assert_eq!(
        s.nodes[2],
        gx + 6,
        "the high neighbour must be the nearest fluid cell"
    );
    assert!(
        !s.two_point,
        "a cell with fluid on both sides uses the three-point form"
    );
}
