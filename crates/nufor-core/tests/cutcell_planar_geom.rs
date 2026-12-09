//! characterization tests for the planar cut-cell geometry.
//!
//! the implementation is measured against an independent polygon-clipping oracle written in this file.

use nufor_core::cutcell_planar_geom::PlanarCutGeom;
use nufor_core::grid2d;

/// clip a polygon against an axis-aligned rectangle with sutherland-hodgman.
fn oracle_clip_rect(poly: &[(f64, f64)], rect: (f64, f64, f64, f64)) -> Vec<(f64, f64)> {
    let (xmin, xmax, ymin, ymax) = rect;
    let mut out = poly.to_vec();
    fn clip(
        pts: &mut Vec<(f64, f64)>,
        inside: &dyn Fn((f64, f64)) -> bool,
        cut: &dyn Fn((f64, f64), (f64, f64)) -> (f64, f64),
    ) {
        if pts.is_empty() {
            return;
        }
        let mut next = Vec::with_capacity(pts.len() + 4);
        for k in 0..pts.len() {
            let a = pts[k];
            let b = pts[(k + 1) % pts.len()];
            let ain = inside(a);
            let bin = inside(b);
            if ain {
                next.push(a);
            }
            if ain != bin {
                next.push(cut(a, b));
            }
        }
        *pts = next;
    }
    clip(&mut out, &|p| p.0 >= xmin, &|a, b| {
        let t = (xmin - a.0) / (b.0 - a.0);
        (xmin, a.1 + t * (b.1 - a.1))
    });
    clip(&mut out, &|p| p.0 <= xmax, &|a, b| {
        let t = (xmax - a.0) / (b.0 - a.0);
        (xmax, a.1 + t * (b.1 - a.1))
    });
    clip(&mut out, &|p| p.1 >= ymin, &|a, b| {
        let t = (ymin - a.1) / (b.1 - a.1);
        (a.0 + t * (b.0 - a.0), ymin)
    });
    clip(&mut out, &|p| p.1 <= ymax, &|a, b| {
        let t = (ymax - a.1) / (b.1 - a.1);
        (a.0 + t * (b.0 - a.0), ymax)
    });
    out
}

fn oracle_area(poly: &[(f64, f64)]) -> f64 {
    if poly.len() < 3 {
        return 0.0;
    }
    let mut a = 0.0;
    for k in 0..poly.len() {
        let p = poly[k];
        let q = poly[(k + 1) % poly.len()];
        a += p.0 * q.1 - q.0 * p.1;
    }
    a.abs() * 0.5
}

fn oracle_inside(poly: &[(f64, f64)], p: (f64, f64)) -> bool {
    let mut inside = false;
    let n = poly.len();
    for k in 0..n {
        let a = poly[k];
        let b = poly[(k + 1) % n];
        if (a.1 > p.1) != (b.1 > p.1) {
            let x = a.0 + (p.1 - a.1) * (b.0 - a.0) / (b.1 - a.1);
            if p.0 < x {
                inside = !inside;
            }
        }
    }
    inside
}

/// one wall piece the oracle found inside a cell: its endpoints and the
/// polygon edge it came from.
type OracleWall = ((f64, f64), (f64, f64), usize);

/// clip a segment against a rectangle with the liang-barsky rule.
fn oracle_clip_segment(
    a: (f64, f64),
    b: (f64, f64),
    rect: (f64, f64, f64, f64),
) -> Option<((f64, f64), (f64, f64))> {
    let (xmin, xmax, ymin, ymax) = rect;
    let mut t0 = 0.0f64;
    let mut t1 = 1.0f64;
    let dx = b.0 - a.0;
    let dy = b.1 - a.1;
    let tests = [
        (-dx, a.0 - xmin),
        (dx, xmax - a.0),
        (-dy, a.1 - ymin),
        (dy, ymax - a.1),
    ];
    for &(p, q) in &tests {
        if p.abs() < 1.0e-30 {
            if q < 0.0 {
                return None;
            }
        } else {
            let r = q / p;
            if p < 0.0 {
                if r > t1 {
                    return None;
                }
                t0 = t0.max(r);
            } else {
                if r < t0 {
                    return None;
                }
                t1 = t1.min(r);
            }
        }
    }
    if t1 - t0 <= 1.0e-14 {
        return None;
    }
    Some((
        (a.0 + t0 * dx, a.1 + t0 * dy),
        (a.0 + t1 * dx, a.1 + t1 * dy),
    ))
}

/// the open length on one grid face from the oracle.
fn oracle_face_open(poly: &[(f64, f64)], face: (f64, f64, f64), vertical: bool) -> f64 {
    let (fixed, lo, hi) = face;
    // the crossings of the polygon boundary with the face's own line use the half-open rule so a vertex on the line is counted once.
    let mut xs: Vec<f64> = Vec::new();
    for k in 0..poly.len() {
        let a = poly[k];
        let b = poly[(k + 1) % poly.len()];
        let (pa, pb, va, vb) = if vertical {
            (a.0, b.0, a.1, b.1)
        } else {
            (a.1, b.1, a.0, b.0)
        };
        if (pa > fixed) == (pb > fixed) {
            continue;
        }
        let f = (fixed - pa) / (pb - pa);
        xs.push(va + f * (vb - va));
    }
    xs.sort_by(|a, b| a.partial_cmp(b).unwrap());
    // consecutive crossing pairs bound the solid intervals.
    let mut solid = 0.0;
    for pair in xs.chunks_exact(2) {
        let (a, b) = (pair[0].max(lo), pair[1].min(hi));
        if b > a {
            solid += b - a;
        }
    }
    (hi - lo - solid).max(0.0)
}

fn naca2412(chord: f64, aoa_deg: f64, n: usize) -> Vec<(f64, f64)> {
    let thickness = |t: f64| {
        5.0 * chord
            * (0.2969 * t.sqrt() - 0.1260 * t - 0.3516 * t * t + 0.2843 * t * t * t
                - 0.1036 * t * t * t * t)
    };
    let camber = |t: f64| {
        if t < 0.4 {
            0.02 * chord / 0.16 * (2.0 * 0.4 * t - t * t)
        } else {
            0.02 * chord / 0.36 * ((1.0 - 2.0 * 0.4) + 2.0 * 0.4 * t - t * t)
        }
    };
    let mut upper = Vec::new();
    let mut lower = Vec::new();
    for k in 0..n {
        let beta = std::f64::consts::PI * k as f64 / (n - 1) as f64;
        let x = 0.5 * chord * (1.0 - beta.cos());
        let yc = camber(x / chord);
        let yt = thickness(x / chord);
        let dyc = if x < 0.4 * chord {
            0.02 / 0.16 * (0.8 - 2.0 * x / chord)
        } else {
            0.02 / 0.36 * (-2.0 + 2.0 * x / chord)
        };
        let th = (x / chord).atan();
        let sinx = dyc * th.cos();
        let cosy = th.sin();
        upper.push((x - sinx * yt, yc + cosy * yt));
        lower.push((x + sinx * yt, yc - cosy * yt));
    }
    lower.reverse();
    let mut raw: Vec<(f64, f64)> = Vec::with_capacity(2 * n);
    raw.extend(upper);
    raw.extend(lower);
    let ca = aoa_deg.to_radians().cos();
    let sa = aoa_deg.to_radians().sin();
    let rotated: Vec<(f64, f64)> = raw
        .into_iter()
        .map(|(x, y)| (x * ca - y * sa, x * sa + y * ca))
        .collect();
    // the leading and trailing edges are degenerate points, so drop the repeated vertices before the polygon is used.
    let mut out: Vec<(f64, f64)> = Vec::with_capacity(rotated.len());
    for v in rotated {
        if let Some(&last) = out.last() {
            if ((v.0 - last.0).powi(2) + (v.1 - last.1).powi(2)).sqrt() < 1.0e-12 {
                continue;
            }
        }
        out.push(v);
    }
    out
}

fn metric_lines(tag: &str, e_wall: f64, area_err: f64, aperture_err: f64, cell: f64) {
    eprintln!(
        "METRIC {tag}: e_wall={e_wall:.17e} m area_err={area_err:.17e} m^2 area_frac={:.17e} aperture_err={aperture_err:.17e} m aperture_frac={:.17e}",
        area_err / (cell * cell),
        aperture_err / cell
    );
}

fn build(poly: &[(f64, f64)], g: &nufor_core::grid2d::Grid2d) -> PlanarCutGeom {
    PlanarCutGeom::from_polygon(poly, g.nx, g.ny, &g.faces_x, &g.faces_y)
}

#[test]
fn straight_wall_has_exact_area_apertures_and_wall_length() {
    let wall_x = 0.0357;
    let g = grid2d(4, 3, 0.0, 0.04, 0.0, 0.03).unwrap();
    let poly = vec![(wall_x, -1.0), (0.1, -1.0), (0.1, 0.1), (wall_x, 0.1)];
    let cut = build(&poly, &g);
    let i = 3;
    let j = 1;
    let k = j * g.nx + i;
    let expect_frac = (wall_x - g.faces_x[i]) / g.dx;
    assert!(
        (cut.vol[k] - expect_frac).abs() < 1e-13,
        "fraction {}",
        cut.vol[k]
    );
    assert!((cut.ax_at(i + 1, j) - 0.0).abs() < 1e-13);
    assert!((cut.ax_at(i, j) - g.dy).abs() < 1e-13);
    let expect_h = wall_x - g.faces_x[i];
    assert!((cut.ay_at(j, i) - expect_h).abs() < 1e-13);
    assert!((cut.ay_at(j + 1, i) - expect_h).abs() < 1e-13);
    let walls = cut.wall_segments(k);
    assert_eq!(walls.len(), 1);
    assert!((walls[0].length - g.dy).abs() < 1e-13);
    assert!((walls[0].x0 - wall_x).abs() < 1e-13);
}

#[test]
fn polygon_cells_match_the_clipping_oracle() {
    let poly = vec![
        (0.013, 0.011),
        (0.031, 0.017),
        (0.037, 0.029),
        (0.021, 0.037),
        (0.009, 0.027),
    ];
    let g = grid2d(8, 8, 0.0, 0.04, 0.0, 0.04).unwrap();
    let cut = build(&poly, &g);
    let mut max_area = 0.0f64;
    let mut max_ap = 0.0f64;
    for j in 0..g.ny {
        for i in 0..g.nx {
            let rect = (
                g.faces_x[i],
                g.faces_x[i + 1],
                g.faces_y[j],
                g.faces_y[j + 1],
            );
            let solid = oracle_clip_rect(&poly, rect);
            let fluid = g.dx * g.dy - oracle_area(&solid);
            let k = j * g.nx + i;
            max_area = max_area.max((cut.vol[k] * g.dx * g.dy - fluid).abs());
            for f in 0..=g.nx {
                let want =
                    oracle_face_open(&poly, (g.faces_x[f], g.faces_y[j], g.faces_y[j + 1]), true);
                max_ap = max_ap.max((cut.ax_at(f, j) - want).abs());
            }
            for f in 0..=g.ny {
                let want =
                    oracle_face_open(&poly, (g.faces_y[f], g.faces_x[i], g.faces_x[i + 1]), false);
                max_ap = max_ap.max((cut.ay_at(f, i) - want).abs());
            }
        }
    }
    metric_lines("polygon", 0.0, max_area, max_ap, g.dx);
    assert!(max_area < 1e-14, "area error {max_area:e}");
    assert!(max_ap < 1e-13, "aperture error {max_ap:e}");
}

#[test]
fn naca2412_cells_and_walls_match_the_clipping_oracle() {
    let poly = naca2412(0.1, 12.0, 120);
    let g = grid2d(100, 40, -0.02, 0.12, -0.06, 0.06).unwrap();
    let cut = build(&poly, &g);
    let mut max_area = 0.0f64;
    let mut max_ap = 0.0f64;
    let mut e_wall = 0.0f64;
    let mut sampled = 0usize;
    for j in 0..g.ny {
        for i in 0..g.nx {
            let rect = (
                g.faces_x[i],
                g.faces_x[i + 1],
                g.faces_y[j],
                g.faces_y[j + 1],
            );
            let solid = oracle_clip_rect(&poly, rect);
            let fluid = g.dx * g.dy - oracle_area(&solid);
            let k = j * g.nx + i;
            max_area = max_area.max((cut.vol[k] * g.dx * g.dy - fluid).abs());
            for f in 0..=g.nx {
                let want =
                    oracle_face_open(&poly, (g.faces_x[f], g.faces_y[j], g.faces_y[j + 1]), true);
                max_ap = max_ap.max((cut.ax_at(f, j) - want).abs());
            }
            for f in 0..=g.ny {
                let want =
                    oracle_face_open(&poly, (g.faces_y[f], g.faces_x[i], g.faces_x[i + 1]), false);
                max_ap = max_ap.max((cut.ay_at(f, i) - want).abs());
            }
            // the oracle wall pieces of this cell, clipped independently.
            let mut oracle_walls: Vec<OracleWall> = Vec::new();
            for e in 0..poly.len() {
                let q0 = poly[e];
                let q1 = poly[(e + 1) % poly.len()];
                if let Some((s0, s1)) = oracle_clip_segment(q0, q1, rect) {
                    let flush = (s0.1 - s1.1).abs() < 1.0e-12
                        && ((s0.1 - rect.2).abs() < 1.0e-12 || (s0.1 - rect.3).abs() < 1.0e-12)
                        || (s0.0 - s1.0).abs() < 1.0e-12
                            && ((s0.0 - rect.0).abs() < 1.0e-12 || (s0.0 - rect.1).abs() < 1.0e-12);
                    if !flush {
                        oracle_walls.push((s0, s1, e));
                    }
                }
            }
            let walls = cut.wall_segments(k);
            assert_eq!(walls.len(), oracle_walls.len(), "cell {i},{j}");
            for ow in oracle_walls.iter() {
                let ox = 0.5 * (ow.0 .0 + ow.1 .0);
                let oy = 0.5 * (ow.0 .1 + ow.1 .1);
                // the nearest implementation segment is the match.
                let mut best = None;
                let mut bestd = f64::INFINITY;
                for w in walls.iter() {
                    let cx = 0.5 * (w.x0 + w.x1);
                    let cy = 0.5 * (w.y0 + w.y1);
                    let d = (cx - ox).powi(2) + (cy - oy).powi(2);
                    if d < bestd {
                        bestd = d;
                        best = Some((cx, cy));
                    }
                }
                let (cx, cy) = best.expect("a wall segment");
                // the exact polygon position of the segment's midpoint.
                let q0 = poly[ow.2];
                let q1 = poly[(ow.2 + 1) % poly.len()];
                let x_ref = if (q1.1 - q0.1).abs() > 1.0e-30 {
                    q0.0 + (oy - q0.1) * (q1.0 - q0.0) / (q1.1 - q0.1)
                } else {
                    ox
                };
                e_wall = e_wall.max((cx - x_ref).abs());
                assert!(
                    (cy - oy).abs() < 1e-11,
                    "wall midpoint differs cell {i},{j} impl ({cx},{cy}) oracle ({ox},{oy})"
                );
                sampled += 1;
            }
        }
    }
    metric_lines("naca2412", e_wall, max_area, max_ap, g.dx);
    assert!(sampled > 50, "too few wall segments {sampled}");
    assert!(e_wall < 1e-13, "wall error {e_wall:e}");
    assert!(max_area < 5e-15, "area error {max_area:e}");
    assert!(max_ap < 5e-14, "aperture error {max_ap:e}");
}

#[test]
fn apertures_and_fractions_are_consistent_with_one_dissection() {
    let poly = naca2412(0.1, 12.0, 80);
    let g = grid2d(60, 30, -0.02, 0.12, -0.06, 0.06).unwrap();
    let cut = build(&poly, &g);
    let mut max_closure = 0.0f64;
    for j in 0..g.ny {
        for i in 0..g.nx {
            let k = j * g.nx + i;
            let rect = (
                g.faces_x[i],
                g.faces_x[i + 1],
                g.faces_y[j],
                g.faces_y[j + 1],
            );
            let solid = oracle_clip_rect(&poly, rect);
            let solid_area = oracle_area(&solid);
            let fluid = g.dx * g.dy - solid_area;
            let wall_len: f64 = cut.wall_segments(k).iter().map(|w| w.length).sum();
            assert!((wall_len - cut.wall_len[k]).abs() < 1e-15);
            let open_sum =
                cut.ax_at(i, j) + cut.ax_at(i + 1, j) + cut.ay_at(j, i) + cut.ay_at(j + 1, i);
            // the solid region's boundary inside the cell is the closed parts of the four faces plus the polygon segments inside the cell, so its perimeter is the closed face length plus the wall length.
            let cell_perimeter = 2.0 * (g.dx + g.dy);
            let solid_face = cell_perimeter - open_sum;
            let invariant = (solid_face + wall_len - solid_perimeter(&solid)).abs()
                + (cut.vol[k] * g.dx * g.dy - fluid).abs();
            max_closure = max_closure.max(invariant);
        }
    }
    metric_lines("closure", 0.0, max_closure, 0.0, g.dx);
    assert!(max_closure < 1e-13, "closure error {max_closure:e}");
}

fn solid_perimeter(poly: &[(f64, f64)]) -> f64 {
    let mut p = 0.0;
    for k in 0..poly.len() {
        let a = poly[k];
        let b = poly[(k + 1) % poly.len()];
        p += ((b.0 - a.0).powi(2) + (b.1 - a.1).powi(2)).sqrt();
    }
    p
}

/// a body whose edges lie exactly on the cell faces is a degenerate case
/// for the dissection.
///
/// the wall segments then fall on the face boundaries rather than inside
/// the cells, so the cut cells carry no embedded wall and the body acts
/// as if it were open fluid. the showcase's own polygon has one
/// axis-aligned edge out of four hundred, so the real case is not
/// affected, but a grid-aligned body is a real limit of the lane and the
/// limit has to be measured rather than assumed away.
#[test]
fn a_body_aligned_with_the_cell_faces_carries_no_embedded_wall() {
    let g = grid2d(20, 20, 0.0, 1.0, 0.0, 1.0).unwrap();
    // a square whose edges sit exactly on the cell faces.
    let x0 = g.faces_x[5];
    let x1 = g.faces_x[10];
    let y0 = g.faces_y[5];
    let y1 = g.faces_y[10];
    let poly = vec![(x0, y0), (x1, y0), (x1, y1), (x0, y1)];
    let cut = build(&poly, &g);
    let mut wall_segments = 0usize;
    let mut cut_cells = 0usize;
    for k in 0..g.nx * g.ny {
        wall_segments += cut.wall_segments(k).len();
        if cut.vol[k] > 0.0 && cut.vol[k] < 1.0 - 1.0e-9 {
            cut_cells += 1;
        }
    }
    // the aligned body has no cut cells at all: every cell it touches is
    // either fully fluid or fully solid.
    assert_eq!(
        cut_cells, 0,
        "the aligned body produced {cut_cells} cut cells, so the dissection \
         treated the face-aligned wall as a cut boundary"
    );
    // and no embedded wall segment survives, which is why the lane cannot
    // march an aligned body.
    assert_eq!(
        wall_segments, 0,
        "the aligned body produced {wall_segments} wall segments, so the \
         dissection did find an embedded wall after all"
    );
}

/// a body whose edges cut through the cells it crosses does produce the
/// embedded wall, so the aligned case above is a property of the
/// geometry and not of the dissection itself.
#[test]
fn a_body_cutting_through_the_cells_carries_an_embedded_wall() {
    let g = grid2d(20, 20, 0.0, 1.0, 0.0, 1.0).unwrap();
    // the same square, rotated off the grid axes.
    let x0 = g.faces_x[5];
    let x1 = g.faces_x[10];
    let y0 = g.faces_y[5];
    let y1 = g.faces_y[10];
    let cx = 0.5 * (x0 + x1);
    let cy = 0.5 * (y0 + y1);
    let a = 0.2f64;
    let (c, s) = (a.cos(), a.sin());
    let poly: Vec<(f64, f64)> = [(x1, y0), (x1, y1), (x0, y1), (x0, y0)]
        .iter()
        .map(|(x, y)| {
            let dx = x - cx;
            let dy = y - cy;
            (cx + c * dx - s * dy, cy + s * dx + c * dy)
        })
        .collect();
    let cut = build(&poly, &g);
    let mut wall_segments = 0usize;
    let mut cut_cells = 0usize;
    for k in 0..g.nx * g.ny {
        wall_segments += cut.wall_segments(k).len();
        if cut.vol[k] > 0.0 && cut.vol[k] < 1.0 - 1.0e-9 {
            cut_cells += 1;
        }
    }
    assert!(
        wall_segments > 0,
        "the rotated body carried no embedded wall"
    );
    assert!(cut_cells > 0, "the rotated body produced no cut cells");
}

#[test]
fn staircase_wall_error_is_measured_for_comparison() {
    let poly = naca2412(0.1, 12.0, 120);
    let g = grid2d(100, 40, -0.02, 0.12, -0.06, 0.06).unwrap();
    let cut = build(&poly, &g);
    // the staircase marks a cell solid when its centre is inside the body.
    let solid: Vec<bool> = (0..g.ny)
        .flat_map(|j| (0..g.nx).map(move |i| (i, j)))
        .map(|(i, j)| {
            let k = j * g.nx + i;
            oracle_inside(&poly, (g.centers_x[k], g.centers_y[k]))
        })
        .collect();
    let mut e_stair = 0.0f64;
    let mut n = 0usize;
    for j in 0..g.ny {
        for i in 0..g.nx {
            for w in cut.wall_segments(j * g.nx + i) {
                let p = (0.5 * (w.x0 + w.x1), 0.5 * (w.y0 + w.y1));
                // the nearest staircase wall in the same row is the face of the nearest solid cell in that row.
                let mut best: Option<(f64, f64)> = None;
                let mut bestd = f64::INFINITY;
                for jj in 0..g.ny {
                    if g.centers_y[jj * g.nx + i] - p.1 > g.dy * 0.75
                        || p.1 - g.centers_y[jj * g.nx + i] > g.dy * 0.75
                    {
                        continue;
                    }
                    for ii in 0..g.nx {
                        let k = jj * g.nx + ii;
                        if !solid[k] {
                            continue;
                        }
                        let d = (g.centers_x[k] - p.0).abs();
                        if d < bestd {
                            bestd = d;
                            best = Some((g.faces_x[ii], g.faces_x[ii + 1]));
                        }
                    }
                }
                if let Some((xa, xb)) = best {
                    let x_stair = if p.0 < 0.5 * (xa + xb) { xa } else { xb };
                    e_stair = e_stair.max((x_stair - p.0).abs());
                    n += 1;
                }
            }
        }
    }
    eprintln!("METRIC staircase: e_wall={e_stair:.17e} m samples={n}");
    assert!(n > 50);
}
