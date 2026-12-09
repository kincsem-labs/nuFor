//! cost split for the planar cut-cell lane.

use std::time::Instant;

use nufor_core::cutcell_planar_geom::PlanarCutGeom;
use nufor_core::cutcell_planar_march::advance2d_planar_cut_heun;
use nufor_core::state2d::ConservedState2d;
use nufor_core::{rectilinear_grid2d, Bc2d, Boundaries2d, ThermoModel};

const GAMMA: f64 = 1.4;

fn boundaries() -> Boundaries2d {
    Boundaries2d {
        west: Bc2d::Transmissive,
        east: Bc2d::Transmissive,
        south: Bc2d::Transmissive,
        north: Bc2d::Transmissive,
    }
}

fn freestream(g: &nufor_core::Grid2d) -> ConservedState2d {
    let n = g.nx * g.ny;
    let rho = 1.225f64;
    let u = 85.07349763586777f64;
    let p = 101325.0f64;
    let et = p / ((GAMMA - 1.0) * rho) + 0.5 * u * u;
    ConservedState2d {
        rho: vec![rho; n],
        mx: vec![rho * u; n],
        my: vec![0.0; n],
        e: vec![rho * et; n],
    }
}

fn main() {
    let mut fx = Vec::new();
    let mut x = 0.0f64;
    for _ in 0..200 {
        fx.push(x);
        x += 1.0e-3;
    }
    let g = rectilinear_grid2d(&fx, &fx).expect("grid");
    // a body that cuts cells
    let poly = vec![(0.11, 0.13), (0.19, 0.11), (0.13, 0.19)];
    let cut = PlanarCutGeom::from_polygon(&poly, g.nx, g.ny, &g.faces_x, &g.faces_y);
    let model = ThermoModel::Perfect { gamma: GAMMA };
    let bc = boundaries();

    for mu in [0.0, 1.716e-5] {
        let mut st = freestream(&g);
        let n_sweeps = 20;
        let t0 = Instant::now();
        for _ in 0..n_sweeps {
            advance2d_planar_cut_heun(&mut st, &g, &cut, model, 0.4, false, &bc, 4, mu).unwrap();
        }
        let el = t0.elapsed();
        println!(
            "mu {mu:.3e} {} sweeps in {:.3} s = {:.4} s/sweep",
            n_sweeps,
            el.as_secs_f64(),
            el.as_secs_f64() / n_sweeps as f64
        );
    }
}
