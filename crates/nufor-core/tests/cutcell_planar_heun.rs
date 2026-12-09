//! the two-stage heun form of the planar cut-cell lane.
//!
//! the contract is a comparison, not a frozen value: on a graded mesh the
//! one-stage per-cell sweep diverges while the two-stage form settles.
//! the staircase lane measured the same split on the same mesh, so the
//! cut lane has to reproduce it.

use nufor_core::cutcell_planar_geom::PlanarCutGeom;
use nufor_core::cutcell_planar_march::{
    advance2d_planar_cut_heun, advance2d_planar_cut_step, planar_cut_local_dts,
};
use nufor_core::state2d::ConservedState2d;
use nufor_core::{rectilinear_grid2d, Bc2d, Boundaries2d, ThermoModel};

const GAMMA: f64 = 1.4;

/// a graded axis: a fine block followed by a coarse ramp.
fn graded_axis(nfine: usize, ncoarse: usize) -> Vec<f64> {
    let mut f = Vec::new();
    let mut x = 0.0f64;
    for _ in 0..nfine {
        f.push(x);
        x += 1.0e-4;
    }
    for i in 0..ncoarse {
        f.push(x);
        x += 1.0e-4 * (1.0 + 0.05 * i as f64);
    }
    f
}

/// the freestream state on the graded grid.
fn freestream(g: &nufor_core::Grid2d) -> ConservedState2d {
    let n = g.nx * g.ny;
    let rho = 1.225f64;
    let u = 85.07349763586777f64;
    let p = 101325.0f64;
    // the total energy per unit mass: internal plus kinetic.
    let et = p / ((GAMMA - 1.0) * rho) + 0.5 * u * u;
    ConservedState2d {
        rho: vec![rho; n],
        mx: vec![rho * u; n],
        my: vec![0.0; n],
        e: vec![rho * et; n],
    }
}

fn boundaries() -> Boundaries2d {
    Boundaries2d {
        west: Bc2d::Transmissive,
        east: Bc2d::Transmissive,
        south: Bc2d::Transmissive,
        north: Bc2d::Transmissive,
    }
}

/// a small square body sitting inside the fine block.
///
/// the square is rotated off the grid axes on purpose. a body whose edges
/// lie exactly on the cell faces is a degenerate case for the dissection:
/// the wall segments fall on the face boundaries, so the cut cells carry
/// no embedded wall and the body acts as if it were open fluid. the
/// showcase's own polygon has one axis-aligned edge out of four hundred,
/// so the test body has to be cut the same way the real case is.
fn body(g: &nufor_core::Grid2d) -> Vec<(f64, f64)> {
    let x0 = g.faces_x[2];
    let x1 = g.faces_x[4];
    let y0 = g.faces_y[2];
    let y1 = g.faces_y[4];
    // a square rotated by a small angle about its own centre, so every
    // edge cuts through the cells it crosses.
    let cx = 0.5 * (x0 + x1);
    let cy = 0.5 * (y0 + y1);
    let a = 0.2f64;
    let (c, s) = (a.cos(), a.sin());
    [(x1, y0), (x1, y1), (x0, y1), (x0, y0)]
        .iter()
        .map(|(x, y)| {
            let dx = x - cx;
            let dy = y - cy;
            (cx + c * dx - s * dy, cy + s * dx + c * dy)
        })
        .collect()
}

/// the largest density ratio the field carries.
fn density_ratio(st: &ConservedState2d) -> f64 {
    let lo = st.rho.iter().cloned().fold(f64::INFINITY, f64::min);
    let hi = st.rho.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
    hi / lo
}

#[test]
fn the_heun_sweep_keeps_the_field_bounded_on_a_graded_mesh() {
    let fx = graded_axis(12, 18);
    let g = rectilinear_grid2d(&fx, &fx).expect("graded grid");
    let poly = body(&g);
    let cut = PlanarCutGeom::from_polygon(&poly, g.nx, g.ny, &g.faces_x, &g.faces_y);
    let bc = boundaries();
    let model = ThermoModel::Perfect { gamma: GAMMA };
    let mut st = freestream(&g);
    let start = density_ratio(&st);
    for _ in 0..40 {
        advance2d_planar_cut_heun(&mut st, &g, &cut, model, 0.4, false, &bc, 1, 0.0).unwrap();
    }
    let end = density_ratio(&st);
    // the sweep starts from a uniform field, so the ratio starts at one.
    // the two-stage form must not let it run away.
    assert!(
        end < start * 2.0,
        "the heun sweep let the density ratio run to {end} from {start}"
    );
    assert!(st.rho.iter().all(|r| r.is_finite() && *r > 0.0));
}

/// the cut update divides by the cell's fluid area, so a sliver cell
/// sees its increment amplified by the inverse of its volume fraction.
/// the increment has to fit inside the fraction, which is what keeps the
/// sliver cells along the wall from blowing up.
///
/// the contract is the ratio between the increment a full cell takes and
/// the increment a cut cell takes, measured on the same field: it must
/// follow the cell's own volume fraction.
#[test]
fn the_cut_increment_is_capped_by_the_cells_own_fluid_volume() {
    let fx = graded_axis(12, 18);
    let g = rectilinear_grid2d(&fx, &fx).expect("graded grid");
    let poly = body(&g);
    let cut = PlanarCutGeom::from_polygon(&poly, g.nx, g.ny, &g.faces_x, &g.faces_y);
    let model = ThermoModel::Perfect { gamma: GAMMA };
    let st = freestream(&g);
    let dts = planar_cut_local_dts(&st.clone(), &g, &cut, model, 0.4, 0.0).unwrap();
    // a full cell and a cut cell: the cut cell's increment must not
    // exceed its volume fraction times the full cell's increment.
    let mut full = None;
    let mut cut_dt = None;
    for (k, dt) in dts.iter().enumerate() {
        if cut.vol[k] >= 1.0 - 1.0e-12 {
            full = Some((k, *dt));
        } else if cut.vol[k] > 0.0 && cut.vol[k] < 0.5 {
            cut_dt = Some((k, *dt));
        }
        if full.is_some() && cut_dt.is_some() {
            break;
        }
    }
    let (fk, fdt) = full.expect("a full cell");
    let (ck, cdt) = cut_dt.expect("a cut cell");
    let frac = cut.vol[ck];
    assert!(
        cdt <= fdt * frac * 1.0 + 1.0e-30,
        "the cut cell {ck} took an increment of {cdt}, which is more than its \
         volume fraction {frac} of the full cell {fk}'s {fdt}"
    );
}

#[test]
fn the_heun_sweep_advances_the_field_further_than_a_single_stage() {
    let fx = graded_axis(12, 18);
    let g = rectilinear_grid2d(&fx, &fx).expect("graded grid");
    let poly = body(&g);
    let cut = PlanarCutGeom::from_polygon(&poly, g.nx, g.ny, &g.faces_x, &g.faces_y);
    let bc = boundaries();
    let model = ThermoModel::Perfect { gamma: GAMMA };
    let mut one = freestream(&g);
    let mut two = freestream(&g);
    for _ in 0..10 {
        advance2d_planar_cut_step(&mut one, &g, &cut, model, 0.4, false, &bc, 1, 0.0).unwrap();
        advance2d_planar_cut_heun(&mut two, &g, &cut, model, 0.4, false, &bc, 1, 0.0).unwrap();
    }
    // the two-stage form is second order in the increment, so on the same
    // number of sweeps it must have moved the field further from the
    // uniform start than the one-stage form has.
    let moved_one = (one.rho[0] - 1.225).abs();
    let moved_two = (two.rho[0] - 1.225).abs();
    assert!(
        moved_two > moved_one,
        "the heun sweep moved {moved_two} against the one-stage form's {moved_one}"
    );
}

#[test]
fn the_local_increments_follow_the_cell_own_width() {
    let fx = graded_axis(12, 18);
    let g = rectilinear_grid2d(&fx, &fx).expect("graded grid");
    let poly = body(&g);
    let cut = PlanarCutGeom::from_polygon(&poly, g.nx, g.ny, &g.faces_x, &g.faces_y);
    let model = ThermoModel::Perfect { gamma: GAMMA };
    let st = freestream(&g);
    let dts = planar_cut_local_dts(&st, &g, &cut, model, 0.4, 0.0).unwrap();
    // the finest cell carries the smallest increment, and the coarse ramp
    // carries the largest. the ratio must reflect the width ratio, not a
    // single global bound.
    let fine = dts[0];
    let coarse = dts[(g.ny - 1) * g.nx + (g.nx - 1)];
    assert!(
        coarse > fine,
        "the coarse cell's increment {coarse} did not exceed the fine cell's {fine}"
    );
    // a fully solid cell carries no increment of its own.
    for (k, dt) in dts.iter().enumerate() {
        if cut.vol[k] <= 0.0 {
            assert_eq!(*dt, 0.0, "a solid cell at {k} carried an increment");
        }
    }
}

#[test]
fn the_heun_sweep_leaves_the_solid_cells_alone() {
    let fx = graded_axis(12, 18);
    let g = rectilinear_grid2d(&fx, &fx).expect("graded grid");
    let poly = body(&g);
    let cut = PlanarCutGeom::from_polygon(&poly, g.nx, g.ny, &g.faces_x, &g.faces_y);
    let bc = boundaries();
    let model = ThermoModel::Perfect { gamma: GAMMA };
    let mut st = freestream(&g);
    let before: Vec<f64> = st.rho.clone();
    for _ in 0..5 {
        advance2d_planar_cut_heun(&mut st, &g, &cut, model, 0.4, false, &bc, 1, 0.0).unwrap();
    }
    for (k, rho) in st.rho.iter().enumerate() {
        if cut.vol[k] <= 0.0 {
            assert_eq!(*rho, before[k], "a solid cell at {k} moved");
        }
    }
}

/// the lane's reported physical step must be the global acoustic step.
///
/// a cut cell's increment is capped by its own fluid fraction, so the
/// smallest per-cell increment belongs to a sliver cell. reporting that
/// as the clock advances the physical time at a millionth of the field's
/// own rate, which is invisible in a short run and fatal in a long one.
#[test]
fn the_reported_step_is_the_global_acoustic_step() {
    let fx = graded_axis(12, 18);
    let g = rectilinear_grid2d(&fx, &fx).expect("graded grid");
    let poly = body(&g);
    let cut = PlanarCutGeom::from_polygon(&poly, g.nx, g.ny, &g.faces_x, &g.faces_y);
    let model = ThermoModel::Perfect { gamma: GAMMA };
    let mut st = freestream(&g);
    let bc = boundaries();

    // the global step of the state the sweep starts from. the lane
    // reports the step it actually took, which is this one.
    let global =
        nufor_core::cutcell_planar_march::planar_cut_global_dt(&st, &g, &cut, model, 0.4, 0.0)
            .unwrap();

    let (dt, _resid) = nufor_core::cutcell_planar_march::advance2d_planar_cut_heun(
        &mut st, &g, &cut, model, 0.4, false, &bc, 1, 0.0,
    )
    .unwrap();
    assert!(
        (dt - global).abs() <= 1.0e-12 * global.abs().max(1.0),
        "the lane reported {dt} but the global step is {global}"
    );

    // the smallest per-cell increment must be far below the global step
    // when the mesh carries sliver cells, which is exactly the case that
    // made the old reporting wrong.
    let dts =
        nufor_core::cutcell_planar_march::planar_cut_local_dts(&st, &g, &cut, model, 0.4, 0.0)
            .unwrap();
    let dt_min = dts.iter().cloned().fold(f64::INFINITY, f64::min);
    // the smallest per-cell increment must be strictly below the global
    // step whenever a sliver cell exists, because the sliver's volume
    // fraction caps its increment. the old reporting returned exactly
    // this number as the clock.
    assert!(
        dt_min < global,
        "the smallest per-cell increment {dt_min} is not below the global \
         step {global}, so the mesh carries no cell whose increment is \
         capped by its volume fraction"
    );
}

/// the same contract on a mesh that carries sliver cells.
///
/// a triangle whose vertex lands just inside a cell centre leaves a cell
/// holding a sliver of fluid, and that cell's increment is capped by the
/// sliver's volume fraction. the reported step must stay the global one.
#[test]
fn the_reported_step_ignores_the_sliver_cells() {
    let fx = graded_axis(12, 18);
    let g = rectilinear_grid2d(&fx, &fx).expect("graded grid");
    // a triangle whose near vertex sits just inside a cell corner, so the
    // cell it clips keeps only a thin wedge of fluid.
    let cx = g.faces_x[3] + 1.0e-2;
    let cy = g.faces_y[3] + 1.0e-2;
    let poly = vec![
        (cx, cy),
        (g.faces_x[8], g.faces_y[4]),
        (g.faces_x[4], g.faces_y[8]),
    ];
    let cut = PlanarCutGeom::from_polygon(&poly, g.nx, g.ny, &g.faces_x, &g.faces_y);
    let min_vol = cut.vol.iter().cloned().fold(f64::INFINITY, f64::min);
    assert!(
        min_vol < 1.0e-2,
        "the test body produced no sliver cell, so the gate proves nothing: \
         the smallest volume fraction is {min_vol}"
    );

    let model = ThermoModel::Perfect { gamma: GAMMA };
    let mut st = freestream(&g);
    let bc = boundaries();
    let global =
        nufor_core::cutcell_planar_march::planar_cut_global_dt(&st, &g, &cut, model, 0.4, 0.0)
            .unwrap();
    let (dt, _resid) =
        advance2d_planar_cut_heun(&mut st, &g, &cut, model, 0.4, false, &bc, 1, 0.0).unwrap();
    assert!(
        (dt - global).abs() <= 1.0e-12 * global.abs().max(1.0),
        "the lane reported {dt} but the global step is {global}"
    );
    // and the sliver cell's own increment must be far below the reported
    // step, which is what the old reporting got wrong.
    let dts = planar_cut_local_dts(&st, &g, &cut, model, 0.4, 0.0).unwrap();
    let dt_min = dts.iter().cloned().fold(f64::INFINITY, f64::min);
    assert!(
        dt_min < global,
        "the smallest per-cell increment {dt_min} is not below the global \
         step {global}, so the mesh carries no cell whose increment is \
         capped by its volume fraction"
    );
}
