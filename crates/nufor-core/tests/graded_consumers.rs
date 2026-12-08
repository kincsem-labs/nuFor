//! contract tests: the graded-grid consumers that the showcase's own
//! coefficients depend on.
//!
//! two consumers assumed a uniform grid and are wrong on a graded one:
//!
//! - the surface-force pressure sampler seeded its cell search with
//!   uniform-index arithmetic (`(x - xmin) / dx`), so on a graded axis it
//!   started the search in the wrong cell and could read the pressure from
//!   a cell metres away from the wall.
//! - the 2d restart file identified its mesh by cell count alone, so a
//!   restart written on one graded grid could be read onto a different
//!   graded grid of the same shape, silently moving the field.
//!
//! the contracts:
//! - the pressure sampler reads the first fluid cell off the wall on a
//!   graded grid, and the cell it picks is the one whose centre is nearest
//!   the query point.
//! - a restart written on one graded grid is rejected on another grid with
//!   the same cell count but different geometry, and accepted on the grid
//!   it was written from.

use nufor_core::body_force::nearest_fluid_pressure;
use nufor_core::{
    mesh_matches, read_restart2d, rectilinear_grid2d, write_restart2d, ConservedState2d, Grid2d,
    Restart2dMeta,
};

/// a graded grid: 24 x columns whose widths grow, 24 y rows whose widths
/// shrink toward the top, so a single scalar width is wrong in both axes.
fn graded() -> Grid2d {
    let mut fx = vec![0.0f64];
    let mut x = 0.0;
    let mut w = 0.01;
    for _ in 0..24 {
        x += w;
        fx.push(x);
        w *= 1.07;
    }
    let mut fy = vec![0.0f64];
    let mut y = 0.0;
    let mut w = 0.002;
    for _ in 0..24 {
        y += w;
        fy.push(y);
        w *= 1.08;
    }
    rectilinear_grid2d(&fx, &fy).unwrap()
}

/// a uniform grid with the same cell count as `graded`, so the two differ
/// only in their geometry.
fn uniform_same_shape() -> Grid2d {
    let fx: Vec<f64> = (0..=24).map(|i| i as f64 * 0.02).collect();
    let fy: Vec<f64> = (0..=24).map(|i| i as f64 * 0.02).collect();
    rectilinear_grid2d(&fx, &fy).unwrap()
}

/// the sampler must read the fluid cell beside the query point, not a cell
/// chosen by uniform-index arithmetic.
///
/// on a graded grid the uniform seed `(x - xmin) / dx` lands in a cell
/// whose centre can be far from the query point, so the sampled pressure
/// comes from the wrong part of the field.
#[test]
fn the_pressure_sampler_reads_the_cell_beside_the_query_point() {
    let g = graded();
    let n = g.nx * g.ny;
    // a pressure field with a distinct value in every cell, so the sampler
    // reports WHICH cell it read.
    let p_field: Vec<f64> = (0..n).map(|k| k as f64).collect();
    let solid = vec![false; n];

    // pick a fluid cell well inside the domain, on the graded axis.
    let i = g.nx / 2;
    let j = g.ny / 2;
    let k = j * g.nx + i;
    let (x, y) = (g.centers_x[k], g.centers_y[k]);
    let got = nearest_fluid_pressure(&g, &p_field, &solid)(x, y);
    assert_eq!(
        got, k as f64,
        "the sampler must read the cell containing the query point"
    );

    // a point that falls in the coarse part of the x axis, where the
    // uniform seed would be wrong by many cells.
    let i = 3;
    let j = g.ny - 4;
    let k = j * g.nx + i;
    let (x, y) = (g.centers_x[k], g.centers_y[k]);
    let got = nearest_fluid_pressure(&g, &p_field, &solid)(x, y);
    assert_eq!(
        got, k as f64,
        "the sampler must read the cell containing the query point"
    );
}

/// the sampler must still refuse a solid cell and fall through to the
/// nearest fluid neighbour, on a graded grid.
#[test]
fn the_pressure_sampler_skips_the_solid_cell_on_a_graded_grid() {
    let g = graded();
    let n = g.nx * g.ny;
    let p_field: Vec<f64> = (0..n).map(|k| k as f64).collect();
    let mut solid = vec![false; n];
    let i = g.nx / 2;
    let j = g.ny / 2;
    let k = j * g.nx + i;
    solid[k] = true;
    let (x, y) = (g.centers_x[k], g.centers_y[k]);
    let got = nearest_fluid_pressure(&g, &p_field, &solid)(x, y);
    assert_ne!(got, k as f64, "the sampler must not read a solid cell");
    // it must be one of the real neighbours.
    let neighbours = [k - 1, k + 1, k - g.nx, k + g.nx];
    assert!(
        neighbours.contains(&(got as usize)),
        "the sampler must read a neighbouring fluid cell, got {got}"
    );
}

/// a restart must carry the mesh it was written on.
///
/// two graded grids can have the same cell count and different face
/// coordinates. reading a restart written on one onto the other applies
/// the cell-centred field to the wrong physical locations, with no error.
#[test]
fn a_restart_rejects_a_different_mesh_with_the_same_cell_count() {
    let dir = std::env::temp_dir().join(format!("nufor-graded-restart-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let path = dir.join("g.rst");

    let g = graded();
    let n = g.nx * g.ny;
    let state = ConservedState2d {
        rho: vec![1.0; n],
        mx: vec![0.5; n],
        my: vec![0.1; n],
        e: vec![2.5; n],
    };
    write_restart2d(
        &path,
        &state,
        Restart2dMeta {
            nx: g.nx,
            ny: g.ny,
            gamma: 1.4,
            time: 0.5,
            step: 42,
            mesh_faces: Some(g.faces_x.clone()),
            mesh_faces_y: Some(g.faces_y.clone()),
        },
    )
    .unwrap();

    let rd = read_restart2d(&path).unwrap();
    assert_eq!(
        rd.mesh_faces,
        Some(graded().faces_x.clone()),
        "the restart must record the mesh it was written on"
    );
    assert_eq!(rd.mesh_faces_y, Some(graded().faces_y.clone()));

    // the same cell count on a different geometry must not match.
    let other = uniform_same_shape();
    assert_ne!(
        rd.mesh_faces.as_deref(),
        Some(other.faces_x.as_slice()),
        "a different mesh must not compare equal"
    );

    // the match check is the gate that refuses the wrong mesh.
    assert!(
        mesh_matches(&g, rd.mesh_faces.as_deref(), rd.mesh_faces_y.as_deref()),
        "a restart must match the mesh it was written on"
    );
    assert!(
        !mesh_matches(&other, rd.mesh_faces.as_deref(), rd.mesh_faces_y.as_deref()),
        "a restart written on one graded grid must be refused on another \
         grid with the same cell count"
    );
    assert!(
        !mesh_matches(
            &other,
            Some(other.faces_x.as_slice()),
            rd.mesh_faces_y.as_deref()
        ),
        "a mismatch in either axis must be refused"
    );

    std::fs::remove_dir_all(&dir).unwrap();
}

/// a restart written on a uniform grid and read back on the same uniform
/// grid must still work: the mesh identity is an addition, not a change.
#[test]
fn a_restart_round_trips_on_the_same_uniform_grid() {
    let dir = std::env::temp_dir().join(format!("nufor-uniform-restart-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let path = dir.join("u.rst");
    let g = uniform_same_shape();
    let n = g.nx * g.ny;
    let state = ConservedState2d {
        rho: vec![1.0; n],
        mx: vec![0.5; n],
        my: vec![0.1; n],
        e: vec![2.5; n],
    };
    write_restart2d(
        &path,
        &state,
        Restart2dMeta {
            nx: g.nx,
            ny: g.ny,
            gamma: 1.4,
            time: 0.5,
            step: 42,
            mesh_faces: Some(g.faces_x.clone()),
            mesh_faces_y: Some(g.faces_y.clone()),
        },
    )
    .unwrap();
    let rd = read_restart2d(&path).unwrap();
    assert_eq!(rd.state, state);
    assert_eq!(rd.mesh_faces.as_deref(), Some(g.faces_x.as_slice()));
    std::fs::remove_dir_all(&dir).unwrap();
}
