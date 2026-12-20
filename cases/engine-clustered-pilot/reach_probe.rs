//! the p4 clusters-contour pilot's measurement probe.
//!
//! what it does:
//!  1. loads a case.toml through the SAME typed reader the cli uses
//!     (nufor_config::load_case_config), builds the background grid the
//!     same way the cli's axi runner does (`source = "clustered"` goes
//!     through nufor_core::stretched_grid2d exactly as
//!     run_case_axi's mesh builder does; uniform cases go through
//!     nufor_core::grid2d), and dissects the case's polygon body with
//!     AxiCutGeom -- the geometry the engine-cut march consumes.
//!  2. runs the SRD pooling ring-walk that `srd_redistribute`
//!     (cutcell_combustion.rs) performs, replicated VERBATIM from
//!     crates/nufor-core/tests/engine_pool_reach.rs (same membership
//!     rule, same saturating box growth), over nine body placements
//!     against the fixed grid -- the campaign's placement sweep.
//!     one deviation from the campaign test, stated plainly: the walk
//!     here targets EACH sliver's own-row full cell volume
//!     (g.dxs[i] * g.dys[j]), which is what the kernel's
//!     `vfull_cell` does per cell; the campaign test folds that to a
//!     constant (scale-free) because on a UNIFORM grid the two are
//!     identical (dxs/dys constant, so the target only rescales every
//!     volume by the same factor and membership cannot change). on a
//!     clustered grid they are not the same question, and the kernel
//!     is the one that marches.
//!  3. reports the throat: the minimum column flow area, the axial
//!     area-step profile around it (the sawtooth check), and the
//!     geometry census (cut cells, slivers, beta_min, shut faces).
//!
//! usage: copy this file to crates/nufor-core/examples/, then
//!   cargo run --release -p nufor-core --example engine_cluster_reach_probe -- <case.toml>
//! it lives beside its receipts (REACH.md) rather than in examples/ so the
//! P4 delivery adds no compiled surface; the copies are byte-identical.
//!
//! nothing here touches the solver: this is a standalone measurement
//! binary beside the other probes in this directory.

use nufor_config::{load_case_config, BodySection};
use nufor_core::{cutcell_axi_geom::AxiCutGeom, grid2d, SolidPolygon};

/// the committed campaign's placement sweep: the committed placement
/// plus whole/half-cell shifts of the BODY against the fixed grid.
fn placements(g: &nufor_core::Grid2d) -> Vec<(&'static str, f64, f64)> {
    let dx = g.dx;
    // on a graded axis g.dy is the MINIMUM row width (the finest row),
    // which is the nominal cell the uniform campaign shifted by.
    let dy = g.dy;
    vec![
        ("committed", 0.0, 0.0),
        ("shift +1 col", dx, 0.0),
        ("shift -1 col", -dx, 0.0),
        ("shift +2 col", 2.0 * dx, 0.0),
        ("shift -2 col", -2.0 * dx, 0.0),
        ("shift +1 row", 0.0, dy),
        ("shift -1 row", 0.0, -dy),
        ("shift +half col", 0.5 * dx, 0.0),
        ("shift diagonal", 0.5 * dx, -0.5 * dy),
    ]
}

/// the VERBATIM ring-walk replica (see the module header for the one
/// deviation). returns (cut_cells, max_reach_cells, max_rings, overshoot).
fn pool_reach(cut: &AxiCutGeom, g: &nufor_core::Grid2d) -> (usize, usize, usize, f64) {
    let (nx, ny) = (g.nx, g.ny);
    let idx = |i: usize, j: usize| j * nx + i;
    // the kernel's per-cell full volume: the sliver's pool target is the
    // full cell of ITS OWN row, and every candidate contributes its own
    // row's full volume (cutcell_combustion.rs, srd_redistribute).
    let vfull = |m: usize| -> f64 { g.dxs[m % nx] * g.dys[m / nx] };
    let vcell = |m: usize| -> f64 { cut.vol[m] * vfull(m) };
    let mut cut_cells = 0usize;
    let mut max_reach = 0usize;
    let mut max_rings = 0usize;
    let mut max_over = 0.0f64;

    for j in 0..ny {
        for i in 0..nx {
            let k = idx(i, j);
            let alpha = cut.vol[k];
            if alpha >= 1.0 || alpha <= 0.0 {
                continue; // full cells pool nothing; solid cells are not gas
            }
            cut_cells += 1;
            let vtarg = vfull(k);
            let mut member = vec![k];
            let mut vol = vcell(k);
            let (mut r0, mut r1, mut c0, mut c1) = (i, i, j, j);
            let mut rings = 0usize;
            while vol < vtarg && (r0 > 0 || r1 + 1 < nx || c0 > 0 || c1 + 1 < ny) {
                let (pr0, pr1, pc0, pc1) = (r0, r1, c0, c1);
                r0 = r0.saturating_sub(1);
                r1 = (r1 + 1).min(nx - 1);
                c0 = c0.saturating_sub(1);
                c1 = (c1 + 1).min(ny - 1);
                rings += 1;
                for jj in c0..=c1 {
                    for ii in r0..=r1 {
                        let on_new_ring = ii == r0 || ii == r1 || jj == c0 || jj == c1;
                        if !on_new_ring
                            || (ii == pr0 && jj >= pc0 && jj <= pc1)
                            || (ii == pr1 && jj >= pc0 && jj <= pc1)
                        {
                            continue;
                        }
                        let k2 = idx(ii, jj);
                        if cut.vol[k2] > 0.0 && !member.contains(&k2) {
                            member.push(k2);
                            vol += vcell(k2);
                        }
                    }
                }
            }
            // the reach: the widest single direction the pool reached
            // from the sliver, Chebyshev-style in cells.
            let mut reach = 0usize;
            for &m in &member {
                let (mi, mj) = (m % nx, m / nx);
                reach = reach.max(mi.abs_diff(i).max(mj.abs_diff(j)));
            }
            max_reach = max_reach.max(reach);
            max_rings = max_rings.max(rings);
            max_over = max_over.max(vol / vtarg);
        }
    }
    (cut_cells, max_reach, max_rings, max_over)
}

fn main() {
    let path = std::env::args().nth(1).expect("usage: engine_cluster_reach_probe <case.toml>");
    let cfg = load_case_config(&path).unwrap_or_else(|e| panic!("could not read {path}: {e}"));
    let mesh = &cfg.mesh;
    let verts = match cfg.body.as_ref() {
        Some(BodySection::Polygon { verts }) => verts.clone(),
        _ => panic!("the probe measures polygon bodies only"),
    };

    // the grid, built the way the cli's axi runner builds it.
    let ny = mesh.ny.unwrap_or(mesh.nx) as usize;
    let (y0, y1) = (mesh.y0.unwrap_or(mesh.x0), mesh.y1.unwrap_or(mesh.x1));
    let g = if mesh.source == "clustered" {
        let cl = nufor_core::Clustering {
            first_cell: mesh.first_cell.expect("clustered mesh needs first_cell"),
            growth: mesh.growth.unwrap_or(1.15),
        };
        nufor_core::stretched_grid2d(mesh.nx as usize, mesh.x0, mesh.x1, ny, y0, y1, cl)
            .expect("the clustered axes are usable")
    } else {
        grid2d(mesh.nx as usize, ny, mesh.x0, mesh.x1, y0, y1).expect("the grid is usable")
    };

    println!("case: {path}");
    println!(
        "mesh source={} cluster={:?} first_cell={:?} growth={:?} -> {}x{}",
        mesh.source, mesh.cluster, mesh.first_cell, mesh.growth, g.nx, g.ny
    );
    println!(
        "dx uniform {} | dy: first {:.6} last {:.6} min {:.6} max {:.6}",
        g.dx,
        g.dys[0],
        g.dys[g.ny - 1],
        g.dy,
        g.dys.iter().cloned().fold(f64::NEG_INFINITY, f64::max)
    );

    let poly = SolidPolygon::new(verts);
    let cut = AxiCutGeom::from_sdf(&|x, y| poly.signed_distance(x, y), &g);

    // ---- the reach campaign over the placement sweep ----
    println!("placement          cut  maxReach  maxRings  overshoot");
    let mut worst_reach = 0usize;
    let mut worst_over = 0.0f64;
    let mut reaches: Vec<usize> = Vec::new();
    for (name, sx, sy) in placements(&g) {
        let shifted: Vec<(f64, f64)> = poly.verts.iter().map(|&(x, y)| (x + sx, y + sy)).collect();
        let moved = SolidPolygon::new(shifted);
        let placed = AxiCutGeom::from_sdf(&|x, y| moved.signed_distance(x, y), &g);
        let (cells, reach, rings, over) = pool_reach(&placed, &g);
        println!("{name:<18} {cells:>4}  {reach:>8}  {rings:>8}  {over:>9.2}");
        worst_reach = worst_reach.max(reach);
        worst_over = worst_over.max(over);
        reaches.push(reach);
        assert!(cells > 0, "{name}: the contour cut no cells");
    }
    println!(
        "worst reach {worst_reach} cells (domain bound {}), worst overshoot {worst_over:.2}x, \
         spread {:?}",
        g.nx.max(g.ny),
        reaches
    );

    // ---- the throat: minimum column area and the axial step profile ----
    let areas: Vec<f64> = (0..g.nx).map(|i| cut.column_area(&g, i)).collect();
    let (throat_col, throat_area) = areas
        .iter()
        .enumerate()
        .fold((0usize, f64::INFINITY), |(bi, ba), (i, a)| {
            if *a < ba {
                (i, *a)
            } else {
                (bi, ba)
            }
        });
    println!(
        "throat: column {throat_col} at x = {:.6}, area {:.6e} (analytic pi*Rt^2 = {:.6e})",
        g.faces_x[throat_col] + 0.5 * (g.faces_x[throat_col + 1] - g.faces_x[throat_col]),
        throat_area,
        std::f64::consts::PI * 0.020605f64.powi(2)
    );
    let zone_lo = throat_col.saturating_sub(8);
    let zone_hi = (throat_col + 9).min(g.nx);
    let mut zone_worst = 0.0f64;
    println!("col,x_m,area_m2,step_from_previous");
    for i in zone_lo..zone_hi {
        let step = if i == 0 {
            0.0
        } else {
            (areas[i] - areas[i - 1]).abs() / areas[i].max(areas[i - 1])
        };
        zone_worst = zone_worst.max(step);
        println!(
            "{},{:.6},{:.6e},{step:.6}",
            i,
            g.faces_x[i] + 0.5 * (g.faces_x[i + 1] - g.faces_x[i]),
            areas[i]
        );
    }
    println!("worst axial step inside the throat zone (+/-8 cols): {zone_worst:.6}");
    // the whole-domain maximum, excluding the exit plane's free-jet face
    // (the polygon closes over the top there, so the last columns' area
    // jumps are a boundary effect, not throat texture).
    let mut whole_worst = 0.0f64;
    for i in 1..g.nx.saturating_sub(2) {
        let step = (areas[i] - areas[i - 1]).abs() / areas[i].max(areas[i - 1]);
        whole_worst = whole_worst.max(step);
    }
    println!("worst axial step over the whole run (exit face excluded): {whole_worst:.6}");

    // ---- the geometry census ----
    let cut_cells = (0..g.nx * g.ny)
        .filter(|&k| cut.vol[k] > 0.0 && cut.vol[k] < 1.0)
        .count();
    let slivers = (0..g.nx * g.ny)
        .filter(|&k| cut.vol[k] > 0.0 && cut.vol[k] < 0.2)
        .count();
    let beta_min = (0..g.nx * g.ny)
        .filter(|&k| cut.vol[k] > 0.0)
        .map(|k| cut.vol[k])
        .fold(1.0f64, f64::min);
    println!(
        "geometry census: cut_cells {cut_cells} slivers {slivers} beta_min {beta_min:.5} \
         closed_faces {}",
        cut.closed_face.len()
    );
    // the march's dt scale reads g.dx.min(g.dy): on a graded axis those
    // scalars are the MINIMUM row/column widths, so clustering shrinks
    // the global dt floor even though most cells stay coarse. reported
    // next to beta_min because the pooled tail targets the smallest cell.
    println!(
        "dt inputs: g.dx = {:.6}, g.dy = {:.6}, g.dx.min(g.dy) = {:.6}",
        g.dx,
        g.dy,
        g.dx.min(g.dy)
    );
}
