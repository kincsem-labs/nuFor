//! the damping sponge's rate model: the band must absorb a configured
//! number of e-folds of acoustic amplitude per one transit.

use nufor_core::{
    grid2d, prim_to_cons2d, rectilinear_grid2d, ConservedState2d, Grid2d, Sponge, SpongeSide,
    SpongeTarget,
};

const GAMMA: f64 = 1.4;

/// a uniform state on an n x n grid.
fn uniform(n: usize, rho: f64, u: f64, v: f64, p: f64) -> (ConservedState2d, Grid2d) {
    let g = grid2d(n, n, 0.0, 1.0, 0.0, 1.0).unwrap();
    let rr = vec![rho; n * n];
    let uu = vec![u; n * n];
    let vv = vec![v; n * n];
    let et = vec![p / (rho * (GAMMA - 1.0)) + 0.5 * (u * u + v * v); n * n];
    let (mx, my, e) = prim_to_cons2d(&rr, &uu, &vv, &et).unwrap();
    (ConservedState2d { rho: rr, mx, my, e }, g)
}

/// the target the band relaxes toward.
fn target(rho: f64, u: f64, p: f64) -> SpongeTarget {
    SpongeTarget {
        rho,
        u,
        v: 0.0,
        p,
        gamma: GAMMA,
    }
}

/// a cell's deviation from the target, which the band drives to zero.
fn dev(st: &ConservedState2d, g: &Grid2d, i: usize, j: usize, rho: f64) -> f64 {
    st.rho[j * g.nx + i] - rho
}

/// a cell's deviation must decay exponentially at the band's local rate.
///
/// this is the physical contract of the damping law: a perturbation in the
/// band is removed at the rate the band prescribes, so the rate and the
/// elapsed time determine the remaining amplitude.
#[test]
fn sponge_deviation_decays_at_the_prescribed_rate() {
    let (mut st, g) = uniform(40, 1.225, 85.0, 0.0, 101_325.0);
    let rho0 = 1.225;
    // perturb one cell in the band so its deviation is measurable.
    st.rho[3 * g.nx + 5] = rho0 * 1.01;

    let depth = 20;
    let absorption = 2.0;
    let sp = Sponge::new(depth, absorption, Some(vec![SpongeSide::Left]));
    let tg = target(rho0, 85.0, 101_325.0);
    let c = tg.sound_speed();

    let dt = 1.0e-6;
    let before = dev(&st, &g, 5, 3, rho0);
    sp.relax(&mut st, &g, &tg, dt);
    let after = dev(&st, &g, 5, 3, rho0);

    let d = 5;
    let rate = sp.rate_at(&g, SpongeSide::Left, d, c);
    let expected = before * (-rate * dt).exp();
    assert!(
        (after - expected).abs() < 1.0e-14,
        "the band must relax at the prescribed rate: got {after:.12e}, expected {expected:.12e}"
    );
}

/// the band-integrated rate must reproduce the configured absorption.
///
/// the physical contract: a wave crossing the band collects the exponent
/// `integral of rate / c` along its path, and that exponent is what the
/// configured absorption means. this pins the rate model's geometry, so a
/// band on a different grid or a different depth absorbs the same amount.
#[test]
fn sponge_band_absorbs_the_configured_exponent_per_transit() {
    let rho = 1.225;
    let p = 101_325.0;
    let u = 85.0;
    let (_st, g) = uniform(40, rho, u, 0.0, p);
    let tg = target(rho, u, p);
    let c = tg.sound_speed();

    for depth in [10usize, 20, 40] {
        let absorption = 2.0;
        let sp = Sponge::new(depth, absorption, Some(vec![SpongeSide::Left]));
        let exponent = sp.exponent_per_transit(&g, SpongeSide::Left, c);
        assert!(
            (exponent - absorption).abs() < 1.0e-9,
            "a band of depth {depth} must absorb {absorption} e-folds per transit, got {exponent:.9e}"
        );
    }
}

/// the same configured absorption must hold on a different grid.
///
/// the point of the parameterization: a rate in 1/s would absorb a
/// different amount on every grid, so the configuration would not mean
/// anything. the absorption is a physical quantity and must not move.
#[test]
fn sponge_absorption_is_grid_independent() {
    let rho = 1.225;
    let p = 101_325.0;
    let u = 85.0;
    let tg = target(rho, u, p);
    let c = tg.sound_speed();
    let absorption = 2.0;

    for n in [20usize, 40, 80] {
        let (_, g) = uniform(n, rho, u, 0.0, p);
        let depth = n / 4;
        let sp = Sponge::new(depth, absorption, Some(vec![SpongeSide::Left]));
        let exponent = sp.exponent_per_transit(&g, SpongeSide::Left, c);
        assert!(
            (exponent - absorption).abs() < 1.0e-9,
            "on a {n}x{n} grid the band must still absorb {absorption} e-folds, got {exponent:.9e}"
        );
    }
}

/// the band must not touch cells outside its depth.
#[test]
fn sponge_leaves_the_interior_untouched() {
    let (mut st, g) = uniform(40, 1.225, 85.0, 0.0, 101_325.0);
    let rho0 = 1.225;
    let depth = 8;
    let sp = Sponge::new(depth, 2.0, Some(vec![SpongeSide::Left]));
    let tg = target(rho0, 85.0, 101_325.0);
    // perturb a cell well inside the domain.
    st.rho[20 * g.nx + 20] = rho0 * 1.05;
    let before = st.rho[20 * g.nx + 20];
    sp.relax(&mut st, &g, &tg, 1.0e-6);
    assert!(
        (st.rho[20 * g.nx + 20] - before).abs() < 1.0e-14,
        "the band must not reach past its depth"
    );
}

/// an inactive edge must leave its whole column untouched.
#[test]
fn sponge_only_damps_the_edges_it_names() {
    let (mut st, g) = uniform(40, 1.225, 85.0, 0.0, 101_325.0);
    let rho0 = 1.225;
    // perturb the last column, which is not in the active set.
    for j in 0..g.ny {
        st.rho[j * g.nx + (g.nx - 1)] = rho0 * 1.05;
    }
    let before: Vec<f64> = (0..g.ny).map(|j| st.rho[j * g.nx + (g.nx - 1)]).collect();
    let sp = Sponge::new(8, 2.0, Some(vec![SpongeSide::Left]));
    let tg = target(rho0, 85.0, 101_325.0);
    sp.relax(&mut st, &g, &tg, 1.0e-6);
    for (j, &was) in before.iter().enumerate() {
        assert!(
            (st.rho[j * g.nx + (g.nx - 1)] - was).abs() < 1.0e-14,
            "an edge outside the active set must not be damped"
        );
    }
}

/// the per-step relaxation must stay stable per step.
///
/// the peak rate is large by construction: absorbing e-folds across a thin
/// band needs a fast rate. the rate times the step must remain small
/// enough that the per-cell update does not overshoot the target.
#[test]
fn sponge_relaxation_is_stable_per_step() {
    let rho = 1.225;
    let p = 101_325.0;
    let u = 85.0;
    let tg = target(rho, u, p);
    let c = tg.sound_speed();
    let (mut st, g) = uniform(40, rho, u, 0.0, p);
    let depth = 8;
    let sp = Sponge::new(depth, 2.0, Some(vec![SpongeSide::Left]));
    // a perturbation the band must remove without overshooting.
    st.rho[0] = rho * 1.5;
    let dt = 1.0e-6;
    sp.relax(&mut st, &g, &tg, dt);
    assert!(
        st.rho[0] < rho * 1.5 && st.rho[0] > rho,
        "the band must relax toward the target without overshooting: got {}",
        st.rho[0]
    );
    let rate = sp.rate_at(&g, SpongeSide::Left, 0, c);
    assert!(
        rate * dt < 0.5,
        "the per-step relaxation must stay well below one, got rate*dt = {}",
        rate * dt
    );
}

/// a graded grid: the band must absorb the configured exponent along its
/// own physical width.
///
/// the contract is the integral of the rate over the band's real extent,
/// divided by the sound speed. on a graded grid the band's rows have
/// different widths, so the peak rate has to be built from those widths.
/// a rate scaled by the grid's finest cell instead would make the band
/// absorb many times its configured exponent.
#[test]
fn sponge_absorbs_the_configured_exponent_on_a_graded_grid() {
    // 40 rows whose widths grow geometrically from 1 mm to 100 mm.
    let mut faces = vec![0.0f64];
    let mut y = 0.0;
    let mut w = 1.0e-3;
    for _ in 0..40 {
        y += w;
        faces.push(y);
        w *= 1.07;
    }
    let fx: Vec<f64> = (0..=8).map(|i| i as f64 * 0.01).collect();
    let g = rectilinear_grid2d(&fx, &faces).unwrap();
    let tg = target(1.225, 85.0, 101_325.0);
    let c = tg.sound_speed();
    let absorption = 2.0;
    let depth = 20;

    for side in [SpongeSide::Bottom, SpongeSide::Top] {
        let sp = Sponge::new(depth, absorption, Some(vec![side]));
        // the physical rate integral along the band, per sound speed.
        let mut integral = 0.0;
        for d in 0..depth {
            let width = match side {
                SpongeSide::Bottom => g.dys[d],
                SpongeSide::Top => g.dys[g.ny - 1 - d],
                _ => unreachable!(),
            };
            integral += sp.rate_at(&g, side, d, c) * width;
        }
        let exponent = integral / c;
        assert!(
            (exponent - absorption).abs() < 1.0e-9,
            "a graded band must absorb {absorption} e-folds, got {exponent:.9e}"
        );
    }
}

/// the graded band must not crush the state: a per-step relaxation on a
/// fine row inside a wide band stays gentle.
///
/// the sponge runs once per step with the step's dt. if the peak rate were
/// built from the grid's finest cell instead of the band's own width, the
/// first fine row of a graded band would see a rate hundreds of times too
/// large and snap to the freestream in a single step.
#[test]
fn sponge_relaxation_stays_gentle_on_a_graded_grid() {
    let mut faces = vec![0.0f64];
    let mut y = 0.0;
    let mut w = 1.0e-5;
    for _ in 0..60 {
        y += w;
        faces.push(y);
        w *= 1.12;
    }
    let fx: Vec<f64> = (0..=8).map(|i| i as f64 * 0.01).collect();
    let g = rectilinear_grid2d(&fx, &faces).unwrap();
    let n = g.nx * g.ny;
    let rho = 1.225;
    let u = 85.0;
    let p = 101_325.0;
    let mut st = ConservedState2d {
        rho: vec![rho; n],
        mx: vec![rho * u; n],
        my: vec![0.0; n],
        e: vec![p / (GAMMA - 1.0) + 0.5 * rho * u * u; n],
    };
    // a 10% perturbation on the finest row of the band.
    let row = 0;
    for i in 0..g.nx {
        st.rho[row * g.nx + i] = rho * 1.1;
    }
    let sp = Sponge::new(30, 2.0, Some(vec![SpongeSide::Bottom]));
    let tg = target(rho, u, p);
    // a plausible march step for this grid.
    let dt = 1.0e-7;
    sp.relax(&mut st, &g, &tg, dt);
    let after = st.rho[row * g.nx] / rho;
    assert!(
        after > 1.02,
        "the finest row of a graded band must relax gently, got {after:.6} of the target"
    );
}

/// a physical-depth band must stop at its configured width on a graded
/// axis, not at the configured cell count.
///
/// the failure this guards against: on a graded axis the outer cells are
/// the coarse ones, so a band of N cells can span metres and reach past
/// the body. the cell count stays as the upper limit, but the physical
/// width is what actually cuts the band.
#[test]
fn a_physical_depth_band_stops_at_its_width_on_a_graded_axis() {
    // the showcase's graded axis: 80 rows whose widths grow outward, so
    // the top boundary cells are large. a band of 80 cells there spans
    // metres and reaches into the body region.
    let mut faces = vec![0.0f64];
    let mut y = 0.0;
    let mut w = 1.0e-4;
    for _ in 0..80 {
        y += w;
        faces.push(y);
        w *= 1.12;
    }
    let fx: Vec<f64> = (0..=8).map(|i| i as f64 * 0.01).collect();
    let g = rectilinear_grid2d(&fx, &faces).unwrap();
    let limit = 0.5; // 500 mm
    let sp = Sponge::with_depth_m(80, limit, 2.0, Some(vec![SpongeSide::Top]));
    let tg = target(1.225, 85.0, 101_325.0);
    let c = tg.sound_speed();

    // the innermost row the band applies a rate to must be inside the
    // limit. the rate profile is the contract: it says exactly which
    // rows the sponge touches.
    let mut innermost = None;
    for d in 0..g.ny {
        if sp.rate_at(&g, SpongeSide::Top, d, c) > 0.0 {
            innermost = Some(d);
        }
    }
    let d = innermost.expect("the band must damp at least the boundary row");
    // the top side's depth d counts inward from the top, so row
    // g.ny - 1 - d is the one it touches.
    let row = g.ny - 1 - d;
    // the limit is a depth measured inward from the boundary face, so the
    // damped cell's distance from the top face is what must fit.
    let top_face = g.faces_y[g.ny];
    let centre = 0.5 * (g.faces_y[row] + g.faces_y[row + 1]);
    let depth = top_face - centre;
    assert!(
        depth <= limit,
        "the band damps row {row} at {depth:.6} m below the top face, \
         past the {limit} m limit"
    );
    // and the next row inward must carry no rate at all.
    assert!(
        sp.rate_at(&g, SpongeSide::Top, d + 1, c) == 0.0,
        "row {} must be outside the band",
        g.ny - 2 - d
    );

    // the cell-count band would have reached much further: the same cell
    // count with no physical limit covers the whole coarse region.
    let unbounded = Sponge::new(80, 2.0, Some(vec![SpongeSide::Top]));
    let mut unbounded_innermost = None;
    for d in 0..g.ny {
        if unbounded.rate_at(&g, SpongeSide::Top, d, c) > 0.0 {
            unbounded_innermost = Some(d);
        }
    }
    let ud = unbounded_innermost.expect("the cell-count band must cover rows");
    let urow = g.ny - 1 - ud;
    let ucentre = 0.5 * (g.faces_y[urow] + g.faces_y[urow + 1]);
    let udepth = top_face - ucentre;
    assert!(
        udepth > limit,
        "the cell-count band must reach past the limit, or the physical \
         depth is not constraining it: it reached {udepth:.6} m"
    );

    // a relaxation pass must leave the row outside the band untouched.
    let n = g.nx * g.ny;
    let mut st = ConservedState2d {
        rho: vec![1.225 * 1.1; n],
        mx: vec![1.225 * 85.0; n],
        my: vec![0.0; n],
        e: vec![101_325.0 / (GAMMA - 1.0) + 0.5 * 1.225 * 85.0 * 85.0; n],
    };
    sp.relax(&mut st, &g, &tg, 1.0e-3);
    // the first row whose centre lies deeper than the limit must be
    // untouched.
    let first_outside = (0..g.ny)
        .find(|&j| top_face - 0.5 * (g.faces_y[j] + g.faces_y[j + 1]) > limit)
        .expect("the axis must extend past the limit");
    let k = first_outside * g.nx;
    assert!(
        (st.rho[k] - 1.225 * 1.1).abs() < 1.0e-12,
        "row {first_outside} is outside the {limit} m band and must be untouched"
    );
}

/// a physical-depth band must still absorb the configured exponent per
/// transit: cutting the band short must not change the absorption
/// contract, only the band's extent.
#[test]
fn a_physical_depth_band_still_absorbs_the_configured_exponent() {
    let mut faces = vec![0.0f64];
    let mut y = 0.0;
    let mut w = 1.0e-3;
    for _ in 0..40 {
        y += w;
        faces.push(y);
        w *= 1.07;
    }
    let fx: Vec<f64> = (0..=8).map(|i| i as f64 * 0.01).collect();
    let g = rectilinear_grid2d(&fx, &faces).unwrap();
    let tg = target(1.225, 85.0, 101_325.0);
    let c = tg.sound_speed();
    let absorption = 2.0;
    let sp = Sponge::with_depth_m(20, 0.05, absorption, Some(vec![SpongeSide::Bottom]));

    let exponent = sp.exponent_per_transit(&g, SpongeSide::Bottom, c);
    assert!(
        (exponent - absorption).abs() < 1.0e-9,
        "a physical-depth band must absorb {absorption} e-folds, got {exponent:.9e}"
    );
}
