//! which bound sets the timestep on the showcase's graded mesh.

use nufor_core::state2d::ConservedState2d;
use nufor_core::{rectilinear_grid2d, Bc2d, Boundaries2d, ThermoModel};

fn main() {
    let path = "/home/ebarleb/Bots/nuFor/plans/showcase-naca768/graded-h100.coords";
    let text = std::fs::read_to_string(path).unwrap();
    let mut groups: Vec<Vec<f64>> = Vec::new();
    let mut cur: Vec<f64> = Vec::new();
    for line in text.lines() {
        let t = line.trim();
        if t.is_empty() || t.starts_with('#') {
            if !cur.is_empty() {
                groups.push(std::mem::take(&mut cur));
            }
            continue;
        }
        for tok in t.split_whitespace() {
            if let Ok(v) = tok.parse::<f64>() {
                cur.push(v);
            }
        }
    }
    if !cur.is_empty() {
        groups.push(cur);
    }
    let fx = &groups[0];
    let fy = &groups[1];
    let g = rectilinear_grid2d(fx, fy).unwrap();
    let dxs: Vec<f64> = g.dxs.to_vec();
    let dys: Vec<f64> = g.dys.to_vec();
    let dmin = dxs
        .iter()
        .cloned()
        .chain(dys.iter().cloned())
        .fold(f64::INFINITY, f64::min);
    let dmax = dxs
        .iter()
        .cloned()
        .chain(dys.iter().cloned())
        .fold(0.0f64, f64::max);
    println!("grid {}x{}", g.nx, g.ny);
    println!(
        "min cell width {dmin:.6e} m, max {dmax:.6e} m, aspect {:.1}",
        dmax / dmin
    );

    // the freestream the case runs at
    let rho = 1.225f64;
    let u = 85.07349763586777f64;
    let p = 101325.0f64;
    let gamma = 1.4f64;
    let et = p / ((gamma - 1.0) * rho) + 0.5 * u * u;
    let n = g.nx * g.ny;
    let st = ConservedState2d {
        rho: vec![rho; n],
        mx: vec![rho * u; n],
        my: vec![0.0; n],
        e: vec![rho * et; n],
    };
    let model = ThermoModel::Perfect { gamma };
    let bc = Boundaries2d {
        west: Bc2d::Transmissive,
        east: Bc2d::Transmissive,
        south: Bc2d::Transmissive,
        north: Bc2d::Transmissive,
    };
    let mu = 1.716e-5f64;
    let nu = mu / rho;

    // acoustic bound from the full-cell wave speeds
    let (_u, _v, _et) =
        nufor_core::state2d::cons_to_prim2d(&st.rho, &st.mx, &st.my, &st.e).unwrap();
    let c = (gamma * p / rho).sqrt();
    let smax = u + c;
    let dt_ac = 0.4 * dmin / smax;
    let dt_visc = 0.25 * dmin * dmin / nu;
    println!("smax {smax:.4} m/s");
    println!("acoustic dt (global min width) {dt_ac:.6e} s");
    println!("viscous  dt (global min width) {dt_visc:.6e} s");
    println!(
        "binding: {}",
        if dt_visc < dt_ac {
            "viscous"
        } else {
            "acoustic"
        }
    );

    // what the run reports
    let (dt, _) = nufor_core::advance2d_model_visc_rk2(
        &mut st.clone(),
        &g,
        model,
        0.4,
        true,
        &bc,
        mu,
        273.15,
        110.4,
        0.71,
        0.0,
        4,
        None,
    )
    .unwrap();
    println!("the march's own dt {dt:.6e} s");
}
