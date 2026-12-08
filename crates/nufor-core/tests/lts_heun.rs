//! the two-stage local scheme must hold a tighter field than the one-stage
//! form on the same mesh. the one-stage form advances each cell at its own
//! increment over a shared flux field through a single forward-euler stage,
//! which turns upward on a graded mesh; the two-stage form re-evaluates the
//! operator at the stage-one state and converges. the contract is measured
//! as the residual the two forms leave behind over the same sweeps, on a
//! mesh whose cell widths span the range the showcase uses.

use nufor_core::{
    advance2d_model_visc_lts, advance2d_model_visc_lts_heun, cons_to_prim2d, prim_to_cons2d, Bc2d,
    Boundaries2d, ConservedState2d, ThermoModel,
};

const GAMMA: f64 = 1.4;

/// a graded axis pair: a fine block at the wall and a coarse ramp away
/// from it, the shape the showcase's stretched mesh has. the faces are
/// built directly so the width ratio is the one under test.
fn graded_grid(nfine: usize, ncoarse: usize) -> nufor_core::Grid2d {
    let mut fx = Vec::new();
    let mut x = 0.0f64;
    for _ in 0..nfine {
        fx.push(x);
        x += 1.0e-4;
    }
    for i in 0..ncoarse {
        fx.push(x);
        x += 1.0e-4 * (1.0 + 0.05 * i as f64);
    }
    nufor_core::rectilinear_grid2d(&fx, &fx).expect("graded grid")
}

/// the freestream state on the graded grid.
fn freestream(g: &nufor_core::Grid2d) -> ConservedState2d {
    let n = g.nx * g.ny;
    let rho = 1.225f64;
    let u = 85.07349763586777f64;
    let p = 101325.0f64;
    let et = p / (GAMMA - 1.0) + 0.5 * u * u;
    let (mx, my, e) =
        prim_to_cons2d(&vec![rho; n], &vec![u; n], &vec![0.0; n], &vec![et; n]).unwrap();
    ConservedState2d {
        rho: vec![rho; n],
        mx,
        my,
        e,
    }
}

fn boundaries() -> Boundaries2d {
    Boundaries2d {
        west: Bc2d::SupersonicInflow {
            rho: 1.225,
            u: 85.07349763586777,
            v: 0.0,
            p: 101325.0,
            t: None,
        },
        east: Bc2d::SupersonicOutflow,
        south: Bc2d::SupersonicOutflow,
        north: Bc2d::SupersonicOutflow,
    }
}

/// the density ratio the field carries after the given sweeps.
fn density_ratio(st: &ConservedState2d) -> f64 {
    let rmax = st.rho.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
    let rmin = st.rho.iter().cloned().fold(f64::INFINITY, f64::min);
    rmax / rmin
}

/// the two-stage local scheme must leave a tighter field than the one-stage
/// form after the same number of sweeps on the same graded mesh.
#[test]
fn the_two_stage_local_scheme_holds_a_tighter_field_than_the_one_stage_form() {
    let g = graded_grid(24, 24);
    let bc = boundaries();

    let mut one = freestream(&g);
    let mut one_resid = 0.0f64;
    for _ in 0..40 {
        let (_dt, resid) = advance2d_model_visc_lts(
            &mut one,
            &g,
            ThermoModel::Perfect { gamma: GAMMA },
            0.4,
            true,
            &bc,
            1.716e-5,
            273.15,
            110.4,
            0.72,
            0.0,
            1,
            None,
        )
        .expect("one-stage local step");
        one_resid = resid;
    }

    let mut two = freestream(&g);
    let mut two_resid = 0.0f64;
    for _ in 0..40 {
        let (_dt, resid) = advance2d_model_visc_lts_heun(
            &mut two,
            &g,
            ThermoModel::Perfect { gamma: GAMMA },
            0.4,
            true,
            &bc,
            1.716e-5,
            273.15,
            110.4,
            0.72,
            0.0,
            1,
            None,
        )
        .expect("two-stage local step");
        two_resid = resid;
    }

    let one_ratio = density_ratio(&one);
    let two_ratio = density_ratio(&two);
    assert!(
        two_ratio < one_ratio,
        "two-stage density ratio {two_ratio} must be tighter than one-stage {one_ratio}"
    );
    assert!(
        two_resid < one_resid,
        "two-stage residual {two_resid} must be smaller than one-stage {one_resid}"
    );
}

/// the two-stage local scheme must stay physical: positive density and
/// positive internal energy everywhere.
#[test]
fn the_two_stage_local_scheme_keeps_the_state_physical() {
    let g = graded_grid(24, 24);
    let bc = boundaries();
    let mut st = freestream(&g);
    for _ in 0..40 {
        advance2d_model_visc_lts_heun(
            &mut st,
            &g,
            ThermoModel::Perfect { gamma: GAMMA },
            0.4,
            true,
            &bc,
            1.716e-5,
            273.15,
            110.4,
            0.72,
            0.0,
            1,
            None,
        )
        .expect("two-stage local step");
    }
    let (u, v, et) = cons_to_prim2d(&st.rho, &st.mx, &st.my, &st.e).expect("primitives");
    for k in 0..st.rho.len() {
        assert!(st.rho[k] > 0.0, "density {k} must stay positive");
        assert!(u[k].is_finite() && v[k].is_finite() && et[k].is_finite());
        let e_int = et[k] - 0.5 * (u[k] * u[k] + v[k] * v[k]);
        assert!(
            e_int > 0.0,
            "internal energy {k} must stay positive, got {e_int}"
        );
    }
}

/// the two-stage local scheme must be settling: the field's change over a
/// later batch of sweeps must be smaller than over the first batch. this
/// is the property the graded march needs, because the global increment on
/// a wall-clustered mesh is set by the finest cell.
#[test]
fn the_two_stage_local_scheme_settles_over_sweeps() {
    let g = graded_grid(24, 24);
    let bc = boundaries();
    let mut st = freestream(&g);
    let mut sweep = || {
        let before = st.clone();
        advance2d_model_visc_lts_heun(
            &mut st,
            &g,
            ThermoModel::Perfect { gamma: GAMMA },
            0.4,
            true,
            &bc,
            1.716e-5,
            273.15,
            110.4,
            0.72,
            0.0,
            1,
            None,
        )
        .expect("two-stage local step");
        nufor_core::state_change2d(&before, &st)
    };
    // the first batch carries the startup transient, the second the
    // settling. the second must be the smaller of the two.
    let mut first = 0.0f64;
    for _ in 0..30 {
        first = sweep();
    }
    let mut second = 0.0f64;
    for _ in 0..30 {
        second = sweep();
    }
    assert!(
        second < first,
        "the later batch's change {second} must be smaller than the first's {first}"
    );
}
