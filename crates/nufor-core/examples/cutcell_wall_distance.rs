//! measure the wall resolution a planar cut-cell mesh actually delivers.
//!
//! for every fluid cell the embedded boundary cuts, the distance from the
//! cell centre to the wall segment is the distance the viscous stencil has
//! to span. the report gives that distance's distribution and the y+ it
//! implies at the showcase's freestream, and compares it against the
//! staircase's own wall distance on the same mesh.
//!
//! the cells whose centre lies inside the body are counted separately.
//! their stored state is the solid fill, not a fluid sample, so the
//! viscous stencil cannot use them as it stands.

use nufor_core::cutcell_planar_geom::PlanarCutGeom;
use nufor_core::rectilinear_grid2d;

fn read_faces(path: &str) -> (Vec<f64>, Vec<f64>) {
    let text = std::fs::read_to_string(path).expect("mesh file");
    let mut groups: Vec<Vec<f64>> = Vec::new();
    let mut cur: Vec<f64> = Vec::new();
    for line in text.lines() {
        let t = line.trim();
        if t.is_empty() {
            if !cur.is_empty() {
                groups.push(std::mem::take(&mut cur));
            }
            continue;
        }
        if t.starts_with('#') {
            continue;
        }
        cur.push(t.parse::<f64>().expect("coordinate"));
    }
    if !cur.is_empty() {
        groups.push(cur);
    }
    assert_eq!(groups.len(), 2, "expected two axes");
    (groups[0].clone(), groups[1].clone())
}

fn read_body(path: &str) -> Vec<(f64, f64)> {
    let text = std::fs::read_to_string(path).expect("body polygon");
    let mut verts = Vec::new();
    for line in text.lines() {
        let t = line.trim();
        if t.is_empty() || t.starts_with('#') {
            continue;
        }
        let (a, b) = t.split_once(',').expect("x,y");
        verts.push((a.trim().parse().expect("x"), b.trim().parse().expect("y")));
    }
    assert!(!verts.is_empty(), "{path}: no vertices");
    verts
}

/// the distance from a point to a segment.
fn point_segment_distance(p: (f64, f64), a: (f64, f64), b: (f64, f64)) -> f64 {
    let ab = (b.0 - a.0, b.1 - a.1);
    let len2 = ab.0 * ab.0 + ab.1 * ab.1;
    let t = if len2 > 0.0 {
        (((p.0 - a.0) * ab.0 + (p.1 - a.1) * ab.1) / len2).clamp(0.0, 1.0)
    } else {
        0.0
    };
    let q = (a.0 + t * ab.0, a.1 + t * ab.1);
    ((p.0 - q.0).powi(2) + (p.1 - q.1).powi(2)).sqrt()
}

/// the distance from a point to the nearest polygon edge, and whether the
/// point is inside the polygon.
fn polygon_distance(poly: &[(f64, f64)], p: (f64, f64)) -> (f64, bool) {
    let mut best = f64::INFINITY;
    let n = poly.len();
    for i in 0..n {
        let j = (i + 1) % n;
        let d = point_segment_distance(p, poly[i], poly[j]);
        if d < best {
            best = d;
        }
    }
    // even-odd count.
    let mut inside = false;
    let q = (p.0, p.1 + 1.0e-12);
    for k in 0..n {
        let a = poly[k];
        let b = poly[(k + 1) % n];
        if (a.1 > q.1) != (b.1 > q.1) {
            let x = a.0 + (q.1 - a.1) * (b.0 - a.0) / (b.1 - a.1);
            if q.0 < x {
                inside = !inside;
            }
        }
    }
    (best, inside)
}

fn percentile(sorted: &[f64], p: f64) -> f64 {
    if sorted.is_empty() {
        return f64::NAN;
    }
    let idx = ((sorted.len() - 1) as f64 * p).round() as usize;
    sorted[idx.min(sorted.len() - 1)]
}

fn report(label: &str, mut d: Vec<f64>) {
    d.sort_by(|a, b| a.partial_cmp(b).unwrap());
    if d.is_empty() {
        println!("{label}: no cells");
        return;
    }
    println!(
        "{label}: n = {}, median {:.6e} m, p90 {:.6e}, min {:.6e}, max {:.6e}",
        d.len(),
        percentile(&d, 0.5),
        percentile(&d, 0.9),
        d[0],
        d[d.len() - 1]
    );
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    if args.len() < 3 {
        eprintln!("usage: cutcell_wall_distance <mesh.coords> <body.coords>");
        std::process::exit(2);
    }
    let (fx, fy) = read_faces(&args[1]);
    let poly = read_body(&args[2]);
    let g = rectilinear_grid2d(&fx, &fy).expect("grid");
    println!(
        "grid {}x{} = {} cells, dx {:.6e}..{:.6e}, dy {:.6e}..{:.6e}",
        g.nx,
        g.ny,
        g.nx * g.ny,
        g.dxs.iter().cloned().fold(f64::INFINITY, f64::min),
        g.dxs.iter().cloned().fold(0.0, f64::max),
        g.dys.iter().cloned().fold(f64::INFINITY, f64::min),
        g.dys.iter().cloned().fold(0.0, f64::max)
    );
    let cut = PlanarCutGeom::from_polygon(&poly, g.nx, g.ny, &g.faces_x, &g.faces_y);

    let mut cut_d: Vec<f64> = Vec::new();
    let mut cut_centre_out: Vec<f64> = Vec::new();
    let mut cut_centre_in: Vec<f64> = Vec::new();
    let mut centroid_d: Vec<f64> = Vec::new();
    let mut centroid_in_body = 0usize;
    let mut stair_d: Vec<f64> = Vec::new();
    let mut solid = 0usize;
    let mut cut_cells = 0usize;
    let mut wall_len_total = 0.0;
    // the band that holds the staircase's wall cells: the cells whose
    // centre lies outside the body but within two fine cells of it.
    let band = 2.0
        * g.dxs
            .iter()
            .cloned()
            .fold(f64::INFINITY, f64::min)
            .max(g.dys.iter().cloned().fold(f64::INFINITY, f64::min));
    for j in 0..g.ny {
        for i in 0..g.nx {
            let k = j * g.nx + i;
            let c = (g.centers_x[k], g.centers_y[k]);
            let (sdf, inside) = polygon_distance(&poly, c);
            if cut.vol[k] <= 0.0 {
                solid += 1;
            }
            if cut.wall_segments(k).is_empty() {
                // the staircase's wall cell: outside the body, within the
                // band, and not cut by the wall.
                if !inside && sdf < band {
                    stair_d.push(sdf);
                }
                continue;
            }
            cut_cells += 1;
            wall_len_total += cut.wall_len[k];
            let mut best = f64::INFINITY;
            for s in cut.wall_segments(k) {
                let d = point_segment_distance(c, (s.x0, s.y0), (s.x1, s.y1));
                if d < best {
                    best = d;
                }
            }
            cut_d.push(best);
            if inside {
                cut_centre_in.push(best);
            } else {
                cut_centre_out.push(best);
            }
            // the same distance read from the cell's fluid centroid, which
            // is the sampling point the viscous wall treatment uses.
            let centroid = (cut.cx[k], cut.cy[k]);
            let mut best_centroid = f64::INFINITY;
            for s in cut.wall_segments(k) {
                let d = point_segment_distance(centroid, (s.x0, s.y0), (s.x1, s.y1));
                if d < best_centroid {
                    best_centroid = d;
                }
            }
            if cut.centroid_in_body[k] {
                centroid_in_body += 1;
            } else {
                centroid_d.push(best_centroid);
            }
        }
    }
    println!(
        "solid cells {solid}, cut cells {cut_cells}, embedded wall length {:.6e} m",
        wall_len_total
    );
    report("cut cells, all", cut_d);
    report("cut cells, centre outside the body", cut_centre_out.clone());
    report("cut cells, centre inside the body", cut_centre_in.clone());
    report("staircase wall cells (centre outside, not cut)", stair_d);
    println!(
        "cut cells whose centre is inside the body: {} of {} ({:.1}%)",
        cut_centre_in.len(),
        cut_cells,
        100.0 * cut_centre_in.len() as f64 / cut_cells.max(1) as f64
    );
    report("cut cells, fluid centroid outside the body", centroid_d);
    println!(
        "cut cells whose fluid centroid is inside the body: {} of {} ({:.1}%)",
        centroid_in_body,
        cut_cells,
        100.0 * centroid_in_body as f64 / cut_cells.max(1) as f64
    );
}
