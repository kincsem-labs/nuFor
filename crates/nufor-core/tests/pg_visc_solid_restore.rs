//! regression guard for the solid restore in the model-aware laminar
//! viscous rk2 lane (`advance2d_model_visc_rk2`).
//!
//! the viscous add applies the body-wall face flux to both cells of a
//! face, so a solid cell picks up the wall shear in its momentum (and
//! the wall conductor in its energy). the euler stage restores the
//! solids before each viscous add, but without a restore AFTER the
//! viscous add the next stage's euler reconstruction reads the solid
//! momentum back and feeds the body-adjacent fluid cells (measured:
//! solid mx worst 5.6e-5 at the body corner; fluid dmx 9.1e-7 after
//! the second euler stage). the restore matches fortran
//! `restore_pg_solids` and the sa lane's `restore_solids`: after every
//! viscous add each solid cell returns to the step-entry rho/e and
//! its mx/my goes to zero.
//!
//! this gate pins the restored state exactly: after every step each
//! solid cell carries mx == my == 0.0 and rho/e bit-equal to the
//! step-entry values, and the viscous lane still moves the fluid, so
//! the gate cannot pass on a no-op solver.

use nufor_core::{
    advance2d_model_rk2, advance2d_model_visc_rk2, body_cache, grid2d, prim_to_cons2d, Bc2d,
    Boundaries2d, ConservedState2d, ThermoModel,
};

/// the perfect-gas gradient seed of the mpi body fixtures: a smooth
/// ramp the body wall sees real shear against. kept local (copied, not
/// shared) so this gate carries no dependency on any other test file.
fn perfect_gradient_state(g: &nufor_core::Grid2d) -> ConservedState2d {
    let n = g.nx * g.ny;
    let gamma = 1.4;
    let mut rho = vec![0.0; n];
    let mut u = vec![0.0; n];
    let mut v = vec![0.0; n];
    let mut et = vec![0.0; n];
    for j in 0..g.ny {
        for i in 0..g.nx {
            let k = j * g.nx + i;
            let x = g.centers_x[k] - g.xmin;
            let y = g.centers_y[k] - g.ymin;
            let xf = (x / (g.xmax - g.xmin)).clamp(0.0, 1.0);
            let yf = (y / (g.ymax - g.ymin)).clamp(0.0, 1.0);
            rho[k] = 0.5 + 0.08 * xf + 0.03 * yf;
            u[k] = 20.0 + 10.0 * xf;
            v[k] = -4.0 + 6.0 * yf;
            let p = 5.0e4 * (1.0 + 0.15 * xf - 0.08 * yf);
            et[k] = p / (gamma - 1.0) + 0.5 * (u[k] * u[k] + v[k] * v[k]);
        }
    }
    let (mx, my, e) = prim_to_cons2d(&rho, &u, &v, &et).unwrap();
    ConservedState2d { rho, mx, my, e }
}

/// freeze the body cells to the inert reference without the normal-aware
/// band projection: the same mask-only contract the mpi viscous body
/// gate uses, so the serial oracle and the march agree on the solid set.
fn apply_mask_solid(state: &mut ConservedState2d, mask: &[bool]) {
    for (k, &is_solid) in mask.iter().enumerate() {
        if is_solid {
            state.rho[k] = 1.0;
            state.mx[k] = 0.0;
            state.my[k] = 0.0;
            state.e[k] = 2.5;
        }
    }
}

#[test]
fn pg_visc_rk2_solid_restore_guard() {
    let g = grid2d(48, 32, 0.0, 1.0, 0.0, 1.0).unwrap();
    let bc = Boundaries2d {
        west: Bc2d::Transmissive,
        east: Bc2d::Transmissive,
        south: Bc2d::Transmissive,
        north: Bc2d::Transmissive,
    };
    let model = ThermoModel::Perfect { gamma: 1.4 };
    let (mu0, t0_ref, s_param, pr, tw) = (1.716e-5, 273.15, 110.4, 0.71, 0.0);
    let nsteps = 6usize;

    // the rectangle lies on exact cell faces: the solid spans x in
    // [1/3, 2/3] and y in [1/4, 3/4] of the [0,1]^2 channel, clear of
    // every domain edge (the mpi perfect viscous body fixture).
    let (cx, cy, hx, hy) = (0.5f64, 0.5f64, 1.0 / 6.0, 0.25f64);
    let dist = move |x: f64, y: f64| {
        let qx = (x - cx).abs() - hx;
        let qy = (y - cy).abs() - hy;
        let outside = qx.max(0.0).hypot(qy.max(0.0));
        outside + qx.max(qy).min(0.0)
    };
    let band = 1.5 * g.dx.min(g.dy);
    let mask = body_cache(&g, &dist, band).mask.clone();
    let n = g.nx * g.ny;
    let nsolid = mask.iter().filter(|&&solid| solid).count();
    assert!(
        nsolid > 0 && nsolid < n,
        "the fixture body must punch into the channel (nsolid = {nsolid})"
    );

    // march step by step: the solids are boundary scaffolding, not
    // flow. after every step (the restore pins them inside the march;
    // the heun average of entry and restored stage then reproduces the
    // entry exactly) each solid cell must carry the step-entry rho/e
    // and exactly zero momentum.
    let mut st = perfect_gradient_state(&g);
    apply_mask_solid(&mut st, &mask);
    for step in 0..nsteps {
        let entry = st.clone();
        advance2d_model_visc_rk2(
            &mut st,
            &g,
            model,
            0.4,
            true,
            &bc,
            mu0,
            t0_ref,
            s_param,
            pr,
            tw,
            1,
            Some(&dist),
        )
        .unwrap();
        for k in 0..n {
            if !mask[k] {
                continue;
            }
            assert_eq!(
                st.mx[k], 0.0,
                "solid mx leaked at step {step} cell {k}: {:e}",
                st.mx[k]
            );
            assert_eq!(
                st.my[k], 0.0,
                "solid my leaked at step {step} cell {k}: {:e}",
                st.my[k]
            );
            assert_eq!(
                st.rho[k].to_bits(),
                entry.rho[k].to_bits(),
                "solid rho drifted at step {step} cell {k}: {:e} vs entry {:e}",
                st.rho[k],
                entry.rho[k]
            );
            assert_eq!(
                st.e[k].to_bits(),
                entry.e[k].to_bits(),
                "solid e drifted at step {step} cell {k}: {:e} vs entry {:e}",
                st.e[k],
                entry.e[k]
            );
        }
    }

    // the viscous lane must actually transport: an inviscid march of
    // the same steps over the same body has to leave the fluid behind,
    // or this gate would pass on a no-op solver.
    let mut st_inviscid = perfect_gradient_state(&g);
    apply_mask_solid(&mut st_inviscid, &mask);
    for _ in 0..nsteps {
        advance2d_model_rk2(&mut st_inviscid, &g, model, 0.4, true, &bc, 1, Some(&dist)).unwrap();
    }
    let mut viscous_effect = 0.0f64;
    for k in 0..n {
        if mask[k] {
            continue;
        }
        viscous_effect = viscous_effect
            .max((st.rho[k] - st_inviscid.rho[k]).abs())
            .max((st.mx[k] - st_inviscid.mx[k]).abs())
            .max((st.my[k] - st_inviscid.my[k]).abs())
            .max((st.e[k] - st_inviscid.e[k]).abs());
    }
    assert!(
        viscous_effect > 1.0e-12,
        "the viscous transport path did not change the body-adjacent state ({viscous_effect:e}); the gate would pass on a no-op solver"
    );
}
