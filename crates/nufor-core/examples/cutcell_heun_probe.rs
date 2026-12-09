//! trajectory probe for the planar cut-cell heun form.
//!
//! the question is whether the two-stage form settles on the graded mesh
//! where the one-stage form runs away, so the probe prints the density
//! ratio's trajectory for both forms on the same field.

use nufor_core::cutcell_planar_geom::PlanarCutGeom;
use nufor_core::cutcell_planar_march::{advance2d_planar_cut_heun, advance2d_planar_cut_step};
use nufor_core::state2d::ConservedState2d;
use nufor_core::{rectilinear_grid2d, Bc2d, Boundaries2d, ThermoModel};

const GAMMA: f64 = 1.4;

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

fn freestream(g: &nufor_core::Grid2d) -> ConservedState2d {
    let n = g.nx * g.ny;
    let rho = 1.225f64;
    let u = 85.07349763586777f64;
    let p = 101325.0f64;
    let et = p / (GAMMA - 1.0) + 0.5 * u * u;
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

fn body(g: &nufor_core::Grid2d) -> Vec<(f64, f64)> {
    if std::env::var("NUFOR_PROBE_ALIGNED_BODY").is_ok() {
        // a body whose edges land exactly on cell faces: the degenerate
        // cut, where the wall lies on a cell boundary instead of inside
        // a cell.
        let x0 = g.faces_x[2];
        let x1 = g.faces_x[4];
        let y0 = g.faces_y[2];
        let y1 = g.faces_y[4];
        return vec![(x0, y0), (x1, y0), (x1, y1), (x0, y1)];
    }
    // a body that genuinely cuts cells: its edges fall inside the cells
    // rather than on their faces.
    let x0 = g.faces_x[2] + 0.37 * g.dxs[2];
    let x1 = g.faces_x[3] + 0.61 * g.dxs[3];
    let y0 = g.faces_y[2] + 0.43 * g.dys[2];
    let y1 = g.faces_y[3] + 0.57 * g.dys[3];
    vec![(x0, y0), (x1, y0), (x1, y1), (x0, y1)]
}

fn density_ratio(st: &ConservedState2d) -> f64 {
    let lo = st.rho.iter().cloned().fold(f64::INFINITY, f64::min);
    let hi = st.rho.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
    hi / lo
}

fn main() {
    let fx = graded_axis(12, 18);
    let g = rectilinear_grid2d(&fx, &fx).expect("graded grid");
    // the body-less control: the same mesh with no body at all. if the
    // lane diverges here, the defect is the mesh and the increment
    // policy, not the immersed boundary.
    if std::env::var("NUFOR_PROBE_NO_BODY").is_ok() {
        let empty: Vec<(f64, f64)> = Vec::new();
        let cut = PlanarCutGeom::from_polygon(&empty, g.nx, g.ny, &g.faces_x, &g.faces_y);
        let bc = boundaries();
        let model = ThermoModel::Perfect { gamma: GAMMA };
        let mut heun = freestream(&g);
        let mut one = freestream(&g);
        println!("sweep heun_ratio heun_min heun_max one_ratio");
        for s in 0..400 {
            if s % 10 == 0 {
                println!(
                    "{s} {:.6} {:.6} {:.6} {:.6}",
                    density_ratio(&heun),
                    heun.rho.iter().cloned().fold(f64::INFINITY, f64::min),
                    heun.rho.iter().cloned().fold(f64::NEG_INFINITY, f64::max),
                    density_ratio(&one),
                );
            }
            advance2d_planar_cut_heun(&mut heun, &g, &cut, model, 0.4, false, &bc, 1, 0.0).unwrap();
            advance2d_planar_cut_step(&mut one, &g, &cut, model, 0.4, false, &bc, 1, 0.0).unwrap();
        }
        return;
    }
    let poly = body(&g);
    let cut = PlanarCutGeom::from_polygon(&poly, g.nx, g.ny, &g.faces_x, &g.faces_y);
    let bc = boundaries();
    let model = ThermoModel::Perfect { gamma: GAMMA };
    let mut heun = freestream(&g);
    let mut one = freestream(&g);
    // the cut cells' fluid fractions: a cut cell's fluid volume is far
    // smaller than its grid cell, so the cfl bound has to see that.
    let mut vols: Vec<f64> = (0..g.nx * g.ny)
        .filter(|k| cut.vol[*k] > 0.0)
        .map(|k| cut.vol[k])
        .collect();
    vols.sort_by(|a, b| a.partial_cmp(b).unwrap());
    println!(
        "cut cells {} min_vol {:.6e} p10 {:.6e} median {:.6e}",
        vols.len(),
        vols.first().copied().unwrap_or(0.0),
        vols[vols.len() / 10],
        vols[vols.len() / 2]
    );
    // the wall inventory: how many segments the dissection found and
    // how much wall length they carry.
    let mut seg_count = 0usize;
    let mut seg_len = 0.0f64;
    for k in 0..g.nx * g.ny {
        for s in cut.wall_segments(k) {
            seg_count += 1;
            seg_len += s.length;
        }
    }
    println!("wall segments {seg_count} total_len {seg_len:.6e}");
    println!("sweep heun_ratio heun_min heun_max one_ratio");
    for s in 0..400 {
        if s % 10 == 0 {
            println!(
                "{s} {:.6} {:.6} {:.6} {:.6}",
                density_ratio(&heun),
                heun.rho.iter().cloned().fold(f64::INFINITY, f64::min),
                heun.rho.iter().cloned().fold(f64::NEG_INFINITY, f64::max),
                density_ratio(&one),
            );
        }
        advance2d_planar_cut_heun(&mut heun, &g, &cut, model, 0.4, false, &bc, 1, 0.0).unwrap();
        advance2d_planar_cut_step(&mut one, &g, &cut, model, 0.4, false, &bc, 1, 0.0).unwrap();
    }
}
