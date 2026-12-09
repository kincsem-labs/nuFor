//! the planar cut-cell lane on the showcase's own body and mesh.
//!
//! this is the measurement that decides whether the cut lane can carry the
//! showcase: the real 479-vertex polygon on the real 1286x438 graded
//! mesh. it reports the wall inventory, the volume-fraction
//! distribution, and the density ratio's trajectory for the one-stage
//! and two-stage forms.

use nufor_core::cutcell_planar_geom::PlanarCutGeom;
use nufor_core::cutcell_planar_march::{advance2d_planar_cut_heun, advance2d_planar_cut_step};
use nufor_core::state2d::ConservedState2d;
use nufor_core::{Bc2d, Boundaries2d, ThermoModel};

/// the mesh reader the cli owns: the showcase's rectilinear coords file.
mod mesh_io {
    use nufor_core::Grid2d;

    pub struct RectMesh {
        pub xs: Vec<f64>,
        pub ys: Vec<f64>,
    }

    pub fn load_rectilinear(path: &str) -> Result<RectMesh, String> {
        let text = std::fs::read_to_string(path)
            .map_err(|e| format!("could not read mesh file {path}: {e}"))?;
        // a blank line separates the x axis from the y axis.
        let mut groups: Vec<Vec<f64>> = vec![Vec::new()];
        for line in text.lines() {
            let l = line.trim();
            if l.is_empty() || l.starts_with('#') {
                if !groups.last().map(Vec::is_empty).unwrap_or(true) {
                    groups.push(Vec::new());
                }
                continue;
            }
            let v: f64 = l
                .split_whitespace()
                .next()
                .ok_or_else(|| format!("bad coordinate in {path}: {l}"))?
                .parse()
                .map_err(|e| format!("bad coordinate in {path}: {l} ({e})"))?;
            groups.last_mut().unwrap().push(v);
        }
        while groups.last().map(Vec::is_empty).unwrap_or(false) {
            groups.pop();
        }
        if groups.len() < 2 {
            return Err("coordinates mesh needs at least x and y axes".into());
        }
        Ok(RectMesh {
            xs: groups[0].clone(),
            ys: groups[1].clone(),
        })
    }

    pub fn rect_to_grid2d(m: &RectMesh) -> Result<Grid2d, String> {
        nufor_core::rectilinear_grid2d(&m.xs, &m.ys).map_err(|e| format!("invalid 2d mesh: {e}"))
    }
}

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
    // the total energy per unit mass: internal plus kinetic.
    let et = p / ((GAMMA - 1.0) * rho) + 0.5 * u * u;
    ConservedState2d {
        rho: vec![rho; n],
        mx: vec![rho * u; n],
        my: vec![0.0; n],
        e: vec![rho * et; n],
    }
}

fn density_ratio(st: &ConservedState2d) -> f64 {
    let lo = st.rho.iter().cloned().fold(f64::INFINITY, f64::min);
    let hi = st.rho.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
    hi / lo
}

/// the showcase body's vertices, read from the case file's own polygon.
fn showcase_body() -> Vec<(f64, f64)> {
    let text = std::fs::read_to_string(
        "/home/ebarleb/Bots/nuFor/plans/showcase-naca768/case-graded-h100.toml",
    )
    .expect("the showcase case file");
    let mut verts = Vec::new();
    let mut in_verts = false;
    for line in text.lines() {
        let t = line.trim();
        if t.starts_with("verts = [") {
            in_verts = true;
            continue;
        }
        if in_verts {
            if t.starts_with(']') {
                break;
            }
            // each vertex line is "[x, y]," so the trailing comma has to
            // go before the split.
            // each vertex line is "[x, y]," so both brackets and the
            // trailing comma have to go before the split.
            // each vertex line is "[x, y]," so the comma and both
            // brackets have to go before the split.
            let inner = t
                .trim_end_matches(',')
                .trim()
                .trim_start_matches('[')
                .trim_end_matches(']')
                .trim();
            let parts: Vec<&str> = inner.split(',').map(|p| p.trim()).collect();
            if parts.len() == 2 {
                let x: f64 = parts[0]
                    .parse()
                    .unwrap_or_else(|_| panic!("a vertex x from {inner:?}"));
                let y: f64 = parts[1]
                    .parse()
                    .unwrap_or_else(|_| panic!("a vertex y from {inner:?}"));
                verts.push((x, y));
            }
        }
    }
    verts
}

/// one cut step from a uniform field, with the per-cell imbalance
/// bucketed by the cell's volume fraction.
///
/// a uniform field is a steady state of the euler equations away from a
/// wall, so the step's increment measures the cut scheme's own
/// conservation imbalance. the buckets separate the cells that hold
/// almost no fluid from the cells that hold almost all of it, so an
/// imbalance that scales with the inverse fluid volume shows up as a
/// monotone trend across the buckets.
fn balance_probe(
    g: &nufor_core::Grid2d,
    cut: &PlanarCutGeom,
    model: ThermoModel,
    bc: &Boundaries2d,
    u0: f64,
    label: &str,
) {
    let n = g.nx * g.ny;
    let rho = 1.225f64;
    let p = 101325.0f64;
    let et = p / ((GAMMA - 1.0) * rho) + 0.5 * u0 * u0;
    let mut st = ConservedState2d {
        rho: vec![rho; n],
        mx: vec![rho * u0; n],
        my: vec![0.0; n],
        e: vec![rho * et; n],
    };
    let before = st.clone();
    let r = advance2d_planar_cut_heun(&mut st, g, cut, model, 0.4, false, bc, 4, 0.0);
    println!("balance probe: {label} step result {r:?}");
    let mut buckets: Vec<(f64, f64)> = Vec::new();
    let mut worst = (0.0f64, 0usize);
    for k in 0..n {
        if cut.vol[k] <= 0.0 {
            continue;
        }
        let d = (st.rho[k] - before.rho[k])
            .abs()
            .max((st.mx[k] - before.mx[k]).abs())
            .max((st.my[k] - before.my[k]).abs())
            .max((st.e[k] - before.e[k]).abs());
        if d > worst.0 {
            worst = (d, k);
        }
        buckets.push((cut.vol[k], d));
    }
    buckets.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap());
    // five equal-count buckets by volume fraction.
    let per = buckets.len() / 5;
    for b in 0..5 {
        let lo = b * per;
        let hi = if b == 4 { buckets.len() } else { (b + 1) * per };
        let slice = &buckets[lo..hi];
        let max_d = slice.iter().map(|(_, d)| *d).fold(0.0f64, f64::max);
        let min_v = slice.first().map(|(v, _)| *v).unwrap_or(0.0);
        let max_v = slice.last().map(|(v, _)| *v).unwrap_or(0.0);
        println!("  bucket {b} vol {min_v:.4e}..{max_v:.4e} max increment {max_d:.6e}");
    }
    let (d, k) = worst;
    let (i, j) = (k % g.nx, k / g.nx);
    println!(
        "  worst cell k {k} i {i} j {j} vol {:.6e} wall_len {:.6e} increment {:.6e}",
        cut.vol[k], cut.wall_len[k], d,
    );
}

fn main() {
    let mesh = mesh_io::load_rectilinear(
        "/home/ebarleb/Bots/nuFor/plans/showcase-naca768/graded-h100.coords",
    )
    .expect("the showcase mesh");
    let g = mesh_io::rect_to_grid2d(&mesh).expect("the showcase grid");
    println!("grid {}x{}", g.nx, g.ny);
    let poly = showcase_body();
    println!("body vertices {}", poly.len());
    let cut = PlanarCutGeom::from_polygon(&poly, g.nx, g.ny, &g.faces_x, &g.faces_y);

    // the wall inventory.
    let mut seg_count = 0usize;
    let mut seg_len = 0.0f64;
    let mut cut_cells = 0usize;
    for k in 0..g.nx * g.ny {
        if cut.vol[k] > 0.0 && cut.vol[k] < 1.0 - 1.0e-9 {
            cut_cells += 1;
        }
        for s in cut.wall_segments(k) {
            seg_count += 1;
            seg_len += s.length;
        }
    }
    println!("cut cells {cut_cells} wall segments {seg_count} wall_len {seg_len:.6e}");
    // the wall length the dissection found against the polygon's own
    // perimeter. a difference means the dissection dropped part of the
    // wall, which happens when a polygon edge lies exactly on a cell
    // face.
    let mut perim = 0.0f64;
    for e in 0..poly.len() {
        let q0 = poly[e];
        let q1 = poly[(e + 1) % poly.len()];
        perim += ((q1.0 - q0.0).powi(2) + (q1.1 - q0.1).powi(2)).sqrt();
    }
    println!(
        "wall_len {:.9e} polygon perimeter {:.9e} shortfall {:.6e} ({:.6e}%)",
        seg_len,
        perim,
        perim - seg_len,
        100.0 * (perim - seg_len) / perim
    );

    // the volume-fraction distribution over the cut cells. a cell that is
    // entirely fluid comes out at one to within roundoff, so the cut set
    // needs a tolerance or it swallows the whole domain.
    const FULL: f64 = 1.0 - 1.0e-9;
    let mut vols: Vec<f64> = (0..g.nx * g.ny)
        .filter(|k| cut.vol[*k] > 0.0 && cut.vol[*k] < FULL)
        .map(|k| cut.vol[k])
        .collect();
    vols.sort_by(|a, b| a.partial_cmp(b).unwrap());
    if !vols.is_empty() {
        println!(
            "cut volume fractions: min {:.6e} p10 {:.6e} median {:.6e} max {:.6e}",
            vols[0],
            vols[vols.len() / 10],
            vols[vols.len() / 2],
            vols[vols.len() - 1]
        );
    }

    // the centroid inventory: how many cut cells have their fluid
    // centroid inside the body.
    let mut centroid_in = 0usize;
    for k in 0..g.nx * g.ny {
        if cut.vol[k] > 0.0 && cut.vol[k] < 1.0 - 1.0e-9 && cut.centroid_in_body[k] {
            centroid_in += 1;
        }
    }
    println!("cut cells with the centroid inside the body: {centroid_in} of {cut_cells}");

    // the balance probe: a uniform field must produce no increment, so
    // whatever the cut step writes is the scheme's own imbalance. a
    // quiescent uniform field isolates the pressure part of the wall
    // flux, and a uniform field with tangential speed isolates the part
    // that the wall flux drops.
    let bc = boundaries();
    let model = ThermoModel::Perfect { gamma: GAMMA };
    balance_probe(&g, &cut, model, &bc, 0.0, "quiescent uniform");
    balance_probe(
        &g,
        &cut,
        model,
        &bc,
        85.07349763586777,
        "uniform with tangential speed",
    );

    let mut heun = freestream(&g);
    let mut one = freestream(&g);
    println!("sweep heun_ratio heun_min heun_max one_ratio");
    let sweeps: usize = std::env::var("NUFOR_PROBE_SWEEPS")
        .ok()
        .and_then(|s| s.parse().ok())
        .unwrap_or(200);
    // the one-stage form is only run when the probe asks for it: it
    // diverges on the sliver cells, and the divergence is the finding.
    let run_one = std::env::var("NUFOR_PROBE_ONE").is_ok();
    for s in 0..sweeps {
        if s % 10 == 0 || s >= 20 {
            println!(
                "sweep {s} heun_ratio {:.6} heun_min {:.6} heun_max {:.6}",
                density_ratio(&heun),
                heun.rho.iter().cloned().fold(f64::INFINITY, f64::min),
                heun.rho.iter().cloned().fold(f64::NEG_INFINITY, f64::max),
            );
        }
        advance2d_planar_cut_heun(&mut heun, &g, &cut, model, 0.4, false, &bc, 4, 0.0)
            .unwrap_or_else(|e| panic!("heun failed at sweep {s}: {e:?}"));
        if !run_one {
            continue;
        }
        if let Err(e) =
            advance2d_planar_cut_step(&mut one, &g, &cut, model, 0.4, false, &bc, 4, 0.0)
        {
            println!(
                "one-stage failed at sweep {s}: {e:?} rho_min {:.6e} rho_max {:.6e}",
                one.rho.iter().cloned().fold(f64::INFINITY, f64::min),
                one.rho.iter().cloned().fold(f64::NEG_INFINITY, f64::max),
            );
            // which cells went bad, and what are their volume fractions?
            let mut bad: Vec<(usize, f64, f64)> = (0..g.nx * g.ny)
                .filter(|k| !(one.rho[*k].is_finite() && one.rho[*k] > 0.0))
                .map(|k| (k, one.rho[k], cut.vol[k]))
                .collect();
            bad.sort_by(|a, b| {
                a.1.abs()
                    .partial_cmp(&b.1.abs())
                    .unwrap_or(std::cmp::Ordering::Equal)
            });
            println!("bad cells {}", bad.len());
            for (k, rho, vol) in bad.iter().take(8) {
                let (i, j) = (k % g.nx, k / g.nx);
                println!(
                    "  k {k} i {i} j {j} rho {rho:.6e} vol {vol:.6e} dx {:.3e} dy {:.3e} wall_seg {}",
                    g.dxs[i],
                    g.dys[j],
                    cut.wall_segments(*k).len(),
                );
            }
            // the volume-fraction spread among the bad cells.
            let mut vols: Vec<f64> = bad.iter().map(|(_, _, v)| *v).collect();
            vols.sort_by(|a, b| a.partial_cmp(b).unwrap());
            if !vols.is_empty() {
                println!(
                    "bad-cell volume fractions: min {:.6e} median {:.6e} max {:.6e}",
                    vols[0],
                    vols[vols.len() / 2],
                    vols[vols.len() - 1]
                );
            }
            break;
        }
    }
}
