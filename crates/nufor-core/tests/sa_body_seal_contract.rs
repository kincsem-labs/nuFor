//! regression contract for the body-aware sa oracle: `advance2d_sa_model_rk2`
//! with `wall = Some(&dist)` must seal the body the way the fortran lane
//! does (mirror-wall hllc + per-substage solid restore), and the seal must
//! be load-bearing — the same march with `wall = None` (the pre-fix
//! body-unaware configuration) must not seal and must not even see the body.
//!
//! this is the serial half of the pr #87 contract. the mpi gate
//! (`mpi_np1_sa_body_matches_rust`) proves the fortran lane tracks the
//! body-aware oracle to roundoff; this gate proves the oracle's body-aware
//! path is a real seal and not decoration, with no fortran lane in the
//! loop:
//!
//! 1. bit-exact freeze: after every step each sealed cell (the solid +
//!    pocket set of the same `body_cache` classification the oracle
//!    restores through) carries rho and e bit-identical to the step-entry
//!    seed, and its momentum follows the exact heun halving chain
//!    seed/2, seed/4, ... — the restore zeroes mx/my after every substage,
//!    so the heun average halves it exactly (a power of two, bit-exact).
//!    any leak (viscous wall shear surviving a stage, euler drift, a
//!    restore dropped from one substage, or the wall parameter silently
//!    downgraded to None) breaks the chain.
//! 2. liveness: the fluid and the turbulence plane move, so the seal is not
//!    holding on a frozen march.
//! 3. the seal is load-bearing: run body-unaware on the same geometry and
//!    the two arms diverge by a wide full-field band. if the wall parameter
//!    ever becomes a no-op the arms run identical code and converge to
//!    roundoff, so the band floor fails.
//!
//! fixture: the same 48x32 eqair channel, circular body and seed as the
//! mpi sa body gate, so the numbers below are directly comparable to it.

use nufor_core::{
    advance2d_sa_model_rk2, body_cache, eqair_energy, grid2d, prim_to_cons2d, wall_distance2d,
    Bc2d, Boundaries2d, ConservedState2d, ProductionFilter, SaParams, ThermoModel, TurbState,
};

/// mirror the cli's ic2d_from_case_model uniform path: closure-inverted
/// internal energy plus kinetic, conserved via prim_to_cons2d. kept local
/// (copied, not shared) so this gate carries no dependency on any other
/// test file.
fn uniform_eqair_state(g: &nufor_core::Grid2d, rho: f64, u: f64, p: f64) -> ConservedState2d {
    let e_int = eqair_energy(&[rho], &[p]).unwrap()[0];
    let et = e_int + 0.5 * u * u;
    let n = g.nx * g.ny;
    let (mx, my, e) =
        prim_to_cons2d(&vec![rho; n], &vec![u; n], &vec![0.0; n], &vec![et; n]).unwrap();
    ConservedState2d {
        rho: vec![rho; n],
        mx,
        my,
        e,
    }
}

/// per-field scale: the largest magnitude in the reference arm, floored so
/// an empty/zero field cannot divide by zero. same convention as the mpi
/// sa body gate.
fn scale(v: &[f64]) -> f64 {
    v.iter().map(|x| x.abs()).fold(0.0f64, f64::max).max(1e-30)
}

/// worst relative difference between two fields, normalized by `s`.
fn reldiff(a: &[f64], b: &[f64], s: f64) -> f64 {
    a.iter()
        .zip(b)
        .map(|(x, y)| (x - y).abs() / s)
        .fold(0.0f64, f64::max)
}

#[test]
fn sa_body_aware_oracle_seal_contract() {
    let g = grid2d(48, 32, 0.0, 1.0, 0.0, 1.0).unwrap();
    let bc = Boundaries2d {
        west: Bc2d::Transmissive,
        east: Bc2d::Transmissive,
        south: Bc2d::NoSlipWall,
        north: Bc2d::Transmissive,
    };
    let (mu0, pr, pr_t, tw) = (1.716e-5, 0.71, 0.9, 0.0);
    let nsteps = 3;
    let n = g.nx * g.ny;

    // circular body centered mid-channel; the same distance function the
    // mpi sa body gate masks with.
    let (cx, cy, rr) = (0.5f64, 0.5f64, 0.2f64);
    let dist = move |x: f64, y: f64| ((x - cx) * (x - cx) + (y - cy) * (y - cy)).sqrt() - rr;
    let cache = body_cache(&g, &dist, 1.5 * g.dx.min(g.dy));
    let mask = cache.mask.clone();
    // the sealed set the oracle restores through: solids plus the
    // sub-resolution pockets it holds at the inert reference too.
    let mut sealed = cache.solid_cells.clone();
    sealed.extend_from_slice(&cache.pocket_cells);
    sealed.sort_unstable();
    sealed.dedup();
    let nsolid = mask.iter().filter(|&&b| b).count();
    assert!(
        nsolid > 0 && nsolid < n,
        "the fixture body must punch into the channel (nsolid = {nsolid})"
    );
    assert!(
        !sealed.is_empty(),
        "the fixture must seal at least one cell"
    );

    let (rho0, u0, p0) = (0.004f64, 6960.0f64, 287.0f64);
    let nu = mu0 / rho0;
    let seed = {
        let mut s = uniform_eqair_state(&g, rho0, u0, p0);
        for k in 0..n {
            let (i, j) = (k % g.nx, k / g.nx);
            if j == 0 && i % 7 == 0 {
                s.rho[k] *= 1.05;
                s.mx[k] *= 1.10;
                s.e[k] *= 1.02;
            }
        }
        s
    };
    let turb_seed = TurbState {
        nu_tilde: vec![3.0 * nu; n],
        d: wall_distance2d(&g, &bc, 1.0),
        params: SaParams {
            mu: mu0,
            pr,
            nu_tilde_inf: 3.0 * nu,
            pr_t,
            production_filter: ProductionFilter::Off,
        },
    };

    // ---- arm a: body-aware (the post-fix oracle configuration) ----
    let mut st_a = seed.clone();
    let mut turb_a = turb_seed.clone();
    // the exact heun halving chain the sealed momentum must follow: the
    // restore zeroes mx/my at every substage end, so each step's heun
    // average halves the previous value exactly.
    let mut mx_chain = seed.mx.clone();
    for step in 0..nsteps {
        let dt = advance2d_sa_model_rk2(
            &mut st_a,
            &mut turb_a,
            &g,
            ThermoModel::EqAir { r_gas: 287.0 },
            0.4,
            true,
            &bc,
            mu0,
            273.15,
            110.4,
            tw,
            1,
            Some(&dist),
        )
        .unwrap();
        assert!(
            dt.is_finite() && dt > 0.0,
            "step {}: non-positive dt {dt:e}",
            step + 1
        );
        for &k in &sealed {
            assert_eq!(
                st_a.rho[k].to_bits(),
                seed.rho[k].to_bits(),
                "step {}: the body-aware oracle moved rho inside the body at cell {} (solid seal leak)",
                step + 1,
                k
            );
            assert_eq!(
                st_a.e[k].to_bits(),
                seed.e[k].to_bits(),
                "step {}: the body-aware oracle moved e inside the body at cell {}",
                step + 1,
                k
            );
            mx_chain[k] *= 0.5;
            assert_eq!(
                st_a.mx[k].to_bits(),
                mx_chain[k].to_bits(),
                "step {}: the body-aware oracle momentum inside the body at cell {} is not the exact heun halving chain (expected {:.6e}, got {:.6e})",
                step + 1,
                k,
                mx_chain[k],
                st_a.mx[k]
            );
            assert_eq!(
                st_a.my[k].to_bits(),
                0.0f64.to_bits(),
                "step {}: the body-aware oracle my inside the body at cell {} is not zero",
                step + 1,
                k
            );
        }
    }

    // liveness: the fluid and the turbulence plane must have moved, or the
    // seal contract would hold vacuously on a frozen march.
    let s_rho_seed = scale(&seed.rho);
    let sealed_bool = {
        let mut b = vec![false; n];
        for &k in &sealed {
            b[k] = true;
        }
        b
    };
    let fluid_rho_moved = (0..n)
        .filter(|&k| !sealed_bool[k])
        .map(|k| (st_a.rho[k] - seed.rho[k]).abs() / s_rho_seed)
        .fold(0.0f64, f64::max);
    let s_nt_seed = scale(&turb_seed.nu_tilde);
    let nt_moved = reldiff(&turb_a.nu_tilde, &turb_seed.nu_tilde, s_nt_seed);
    println!("arm a fluid rho moved: {fluid_rho_moved:.3e}");
    println!("arm a nt moved: {nt_moved:.3e}");
    // measured: fluid rho 1.064e+0, nt 4.798e-1 — the floors sit >=1e9 below.
    assert!(
        fluid_rho_moved > 1.0e-9,
        "the body-aware arm did not move the fluid ({fluid_rho_moved:e}): the contract would be vacuous"
    );
    assert!(
        nt_moved > 1.0e-12,
        "the sa transport did not change nu_tilde ({nt_moved:e}): the contract would be vacuous"
    );

    // ---- arm b: body-unaware (the pre-fix configuration) ----
    let mut st_b = seed.clone();
    let mut turb_b = turb_seed.clone();
    for _ in 0..nsteps {
        advance2d_sa_model_rk2(
            &mut st_b,
            &mut turb_b,
            &g,
            ThermoModel::EqAir { r_gas: 287.0 },
            0.4,
            true,
            &bc,
            mu0,
            273.15,
            110.4,
            tw,
            1,
            None,
        )
        .unwrap();
    }

    // the seal is load-bearing: with the body the flow is blocked and the
    // turbulence plane is driven by the body shear; without it the uniform
    // freestream survives untouched. the two arms must diverge by a wide
    // full-field band — if the wall parameter ever becomes a no-op the arms
    // run identical code and converge to roundoff, so the floor fails.
    let (s_rho_a, s_mx_a, s_my_a, s_e_a, s_nt_a) = (
        scale(&st_a.rho),
        scale(&st_a.mx),
        scale(&st_a.my),
        scale(&st_a.e),
        scale(&turb_a.nu_tilde),
    );
    let ab_rho = reldiff(&st_a.rho, &st_b.rho, s_rho_a);
    let ab_mx = reldiff(&st_a.mx, &st_b.mx, s_mx_a);
    let ab_my = reldiff(&st_a.my, &st_b.my, s_my_a);
    let ab_e = reldiff(&st_a.e, &st_b.e, s_e_a);
    let ab_nt = reldiff(&turb_a.nu_tilde, &turb_b.nu_tilde, s_nt_a);
    let ab_worst = ab_rho.max(ab_mx).max(ab_my).max(ab_e).max(ab_nt);
    println!(
        "a/b bands: rho {ab_rho:.3e} mx {ab_mx:.3e} my {ab_my:.3e} e {ab_e:.3e} nt {ab_nt:.3e}"
    );
    println!("a/b worst: {ab_worst:.3e}");
    // measured worst 1.000e+0 (y-momentum), smallest field band 3.242e-1;
    // the 1e-3 floor sits 1000x under the worst and 300x under the smallest,
    // and 1e12 above the roundoff the arms would converge to if the wall
    // parameter were a no-op.
    assert!(
        ab_worst > 1.0e-3,
        "the body-aware and body-unaware arms converged (worst band {ab_worst:.3e}): the wall parameter is a no-op"
    );
}
