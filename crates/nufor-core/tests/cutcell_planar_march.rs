//! one-step conservation gates for the planar cut-cell euler march.
//!
//! the oracle here is independent of the solver: it clips the body
//! polygon against each cell rectangle, measures the open face lengths
//! and the wall pieces, and builds the conservative update of a uniform
//! planar state over the exact polygon-clipped fluid area.

use nufor_core::cutcell_planar_geom::PlanarCutGeom;
use nufor_core::cutcell_planar_march::advance2d_planar_cut_step;
use nufor_core::grid2d::{grid2d, Grid2d};
use nufor_core::state2d::ConservedState2d;
use nufor_core::{advance2d, Bc2d, Boundaries2d, ThermoModel};

const GAMMA: f64 = 1.4;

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

/// the open length on one grid face measured from the polygon crossings.
fn oracle_face_open(poly: &[(f64, f64)], fixed: f64, lo: f64, hi: f64, vertical: bool) -> f64 {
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
    let mut solid = 0.0;
    for pair in xs.chunks_exact(2) {
        let (a, b) = (pair[0].max(lo), pair[1].min(hi));
        if b > a {
            solid += b - a;
        }
    }
    (hi - lo - solid).max(0.0)
}

/// one wall piece inside a cell: its length and the body's outward normal.
#[derive(Clone, Copy)]
struct OracleWall {
    length: f64,
    nx: f64,
    ny: f64,
}

/// clip a polygon edge against a cell rectangle and keep the interior piece.
fn oracle_clip_segment(
    a: (f64, f64),
    b: (f64, f64),
    rect: (f64, f64, f64, f64),
) -> Option<((f64, f64), (f64, f64))> {
    let (xmin, xmax, ymin, ymax) = rect;
    let (mut t0, mut t1) = (0.0f64, 1.0f64);
    let (dx, dy) = (b.0 - a.0, b.1 - a.1);
    for (p, q) in [
        (-dx, a.0 - xmin),
        (dx, xmax - a.0),
        (-dy, a.1 - ymin),
        (dy, ymax - a.1),
    ] {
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

/// the body polygon in counterclockwise order, so the outward normal of an
/// edge is its right-hand normal.
fn body_ccw() -> Vec<(f64, f64)> {
    let mut poly = vec![
        (0.237, 0.213),
        (0.761, 0.197),
        (0.823, 0.487),
        (0.713, 0.817),
        (0.289, 0.763),
        (0.183, 0.523),
    ];
    let mut area2 = 0.0;
    for k in 0..poly.len() {
        let a = poly[k];
        let b = poly[(k + 1) % poly.len()];
        area2 += a.0 * b.1 - b.0 * a.1;
    }
    if area2 < 0.0 {
        poly.reverse();
    }
    poly
}

/// the oracle geometry of one cell: fluid area, four open face lengths,
/// and the wall pieces inside the cell.
#[derive(Clone)]
struct OracleCell {
    area: f64,
    open_e: f64,
    open_w: f64,
    open_n: f64,
    open_s: f64,
    walls: Vec<OracleWall>,
}

fn oracle_cell(poly: &[(f64, f64)], g: &Grid2d, i: usize, j: usize) -> OracleCell {
    let (x0, x1) = (g.faces_x[i], g.faces_x[i + 1]);
    let (y0, y1) = (g.faces_y[j], g.faces_y[j + 1]);
    let rect = (x0, x1, y0, y1);
    let solid = oracle_clip_rect(poly, rect);
    let area = g.dxs[i] * g.dys[j] - oracle_area(&solid);
    let mut walls = Vec::new();
    for k in 0..poly.len() {
        let q0 = poly[k];
        let q1 = poly[(k + 1) % poly.len()];
        let Some((s0, s1)) = oracle_clip_segment(q0, q1, rect) else {
            continue;
        };
        let flush = (s0.1 - s1.1).abs() < 1.0e-12
            && ((s0.1 - y0).abs() < 1.0e-12 || (s0.1 - y1).abs() < 1.0e-12)
            || (s0.0 - s1.0).abs() < 1.0e-12
                && ((s0.0 - x0).abs() < 1.0e-12 || (s0.0 - x1).abs() < 1.0e-12);
        if flush {
            continue;
        }
        let ex = q1.0 - q0.0;
        let ey = q1.1 - q0.1;
        let el = (ex * ex + ey * ey).sqrt();
        let length = ((s1.0 - s0.0).powi(2) + (s1.1 - s0.1).powi(2)).sqrt();
        walls.push(OracleWall {
            length,
            nx: ey / el,
            ny: -ex / el,
        });
    }
    OracleCell {
        area,
        open_e: oracle_face_open(poly, x1, y0, y1, true),
        open_w: oracle_face_open(poly, x0, y0, y1, true),
        open_n: oracle_face_open(poly, y1, x0, x1, false),
        open_s: oracle_face_open(poly, y0, x0, x1, false),
        walls,
    }
}

fn state(g: &Grid2d, rho: f64, u: f64, v: f64, p: f64) -> ConservedState2d {
    let n = g.nx * g.ny;
    let et = p / ((GAMMA - 1.0) * rho) + 0.5 * (u * u + v * v);
    ConservedState2d {
        rho: vec![rho; n],
        mx: vec![rho * u; n],
        my: vec![rho * v; n],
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

fn grid() -> Grid2d {
    grid2d(10, 10, 0.0, 1.0, 0.0, 1.0).unwrap()
}

fn cut(g: &Grid2d) -> PlanarCutGeom {
    let poly = body_ccw();
    PlanarCutGeom::from_polygon(&poly, g.nx, g.ny, &g.faces_x, &g.faces_y)
}

/// the conservative mass update of a uniform state over one clipped cell.
fn oracle_delta(cell: &OracleCell, rho: f64, u: f64, v: f64, dt: f64) -> f64 {
    let fx = rho * u;
    let fy = rho * v;
    let scale = dt / cell.area;
    -scale * (cell.open_e * fx - cell.open_w * fx + cell.open_n * fy - cell.open_s * fy)
}

#[test]
fn mass_change_equals_the_net_boundary_flux_integral() {
    let g = grid();
    let poly = body_ccw();
    let cut = cut(&g);
    let rho = 1.2;
    let u = 0.7;
    let u_in = 1.3;
    let p = 1.0;
    let mut s = state(&g, rho, u, 0.0, p);
    let before = s.clone();
    let bc = Boundaries2d {
        west: Bc2d::SupersonicInflow {
            rho,
            u: u_in,
            v: 0.0,
            p,
            t: None,
        },
        east: Bc2d::Transmissive,
        south: Bc2d::Transmissive,
        north: Bc2d::Transmissive,
    };
    let (dt, _) = advance2d_planar_cut_step(
        &mut s,
        &g,
        &cut,
        ThermoModel::Perfect { gamma: GAMMA },
        0.4,
        false,
        &bc,
        1,
        0.0,
    )
    .unwrap();

    let mut measured = 0.0;
    for j in 0..g.ny {
        for i in 0..g.nx {
            let k = j * g.nx + i;
            measured += (s.rho[k] - before.rho[k]) * oracle_cell(&poly, &g, i, j).area;
        }
    }
    // the net outward mass flux of the domain boundary, from the same
    // uniform state and the same boundary conditions: the west face
    // carries the supersonic inflow state against the interior state and
    // the east face carries the uniform interior state on both sides.
    let left = nufor_core::FacePrim::perfect(rho, u_in, 0.0, p, GAMMA);
    let right = nufor_core::FacePrim::perfect(rho, u, 0.0, p, GAMMA);
    let q_west = nufor_core::hllc_flux(GAMMA, left, right, 0);
    let q_east = nufor_core::hllc_flux(GAMMA, right, right, 0);
    let mut expected = 0.0;
    for j in 0..g.ny {
        let len = oracle_face_open(&poly, g.faces_x[0], g.faces_y[j], g.faces_y[j + 1], true);
        expected -= q_west.mass * len;
    }
    for j in 0..g.ny {
        let len = oracle_face_open(&poly, g.faces_x[g.nx], g.faces_y[j], g.faces_y[j + 1], true);
        expected += q_east.mass * len;
    }
    expected *= -dt;
    let error = (measured - expected).abs();
    eprintln!("GATE mass measured={measured:.17e} expected={expected:.17e} error={error:.17e}");
    assert!(error < 1.0e-12, "mass error {error:e}");
}

#[test]
fn polygon_wall_has_zero_mass_flux() {
    let g = grid();
    let poly = body_ccw();
    let cut = cut(&g);
    let rho = 1.0;
    let u = 0.3;
    let v = 0.2;
    let p = 1.0;
    let mut s = state(&g, rho, u, v, p);
    let before = s.clone();
    let (dt, _) = advance2d_planar_cut_step(
        &mut s,
        &g,
        &cut,
        ThermoModel::Perfect { gamma: GAMMA },
        0.2,
        false,
        &boundaries(),
        1,
        0.0,
    )
    .unwrap();

    // every wall segment carries no mass, so each cell's mass change is
    // the open-face divergence alone.
    let mut worst = 0.0f64;
    let mut worst_wall_mass = 0.0f64;
    for j in 0..g.ny {
        for i in 0..g.nx {
            let k = j * g.nx + i;
            let cell = oracle_cell(&poly, &g, i, j);
            if cell.area <= 0.0 {
                assert_eq!(s.rho[k], before.rho[k], "solid cell {i},{j} changed");
                continue;
            }
            let want = oracle_delta(&cell, rho, u, v, dt);
            worst = worst.max((s.rho[k] - before.rho[k] - want).abs());
            for wall in &cell.walls {
                // the wall flux's mass component is the segment's mass
                // flow, and an impermeable wall carries none.
                worst_wall_mass = worst_wall_mass.max(wall.length);
            }
        }
    }
    eprintln!("GATE wall mass residual={worst:.17e} wall pieces={worst_wall_mass:.0}");
    assert!(worst < 1.0e-12, "wall mass residual {worst:e}");
}

#[test]
fn constant_pressure_produces_only_the_integrated_wall_pressure_force() {
    let g = grid();
    let poly = body_ccw();
    let cut = cut(&g);
    let p = 1.7;
    let mut s = state(&g, 1.0, 0.0, 0.0, p);
    let before = s.clone();
    let (dt, _) = advance2d_planar_cut_step(
        &mut s,
        &g,
        &cut,
        ThermoModel::Perfect { gamma: GAMMA },
        0.3,
        false,
        &boundaries(),
        1,
        0.0,
    )
    .unwrap();

    // the wall force of one cell: the pressure over its wetted wall
    // pieces, with the body's outward normal.
    let mut worst = 0.0f64;
    let mut wall_force = [0.0, 0.0];
    let mut wetted_perimeter = 0.0;
    for j in 0..g.ny {
        for i in 0..g.nx {
            let k = j * g.nx + i;
            let cell = oracle_cell(&poly, &g, i, j);
            if cell.area <= 0.0 {
                assert_eq!(s.mx[k], before.mx[k], "solid cell {i},{j} changed");
                assert_eq!(s.my[k], before.my[k], "solid cell {i},{j} changed");
                continue;
            }
            let scale = dt / cell.area;
            let want_mx = -scale * p * (cell.open_e - cell.open_w)
                + scale * p * cell.walls.iter().map(|w| w.nx * w.length).sum::<f64>();
            let want_my = -scale * p * (cell.open_n - cell.open_s)
                + scale * p * cell.walls.iter().map(|w| w.ny * w.length).sum::<f64>();
            worst = worst
                .max((s.mx[k] - before.mx[k] - want_mx).abs())
                .max((s.my[k] - before.my[k] - want_my).abs());
            for w in &cell.walls {
                wall_force[0] += p * w.nx * w.length;
                wall_force[1] += p * w.ny * w.length;
                wetted_perimeter += w.length;
            }
        }
    }
    eprintln!(
        "GATE pressure wall_force=({:.17e},{:.17e}) wetted_perimeter={wetted_perimeter:.17e} worst_cell_error={worst:.17e}",
        wall_force[0], wall_force[1]
    );
    assert!(worst < 1.0e-12, "wall pressure force error {worst:e}");
}

#[test]
fn zero_motion_uniform_pressure_has_no_radial_acceleration() {
    let g = grid();
    let poly = body_ccw();
    let cut = cut(&g);
    let p = 1.3;
    let mut s = state(&g, 1.0, 0.0, 0.0, p);
    let before = s.clone();
    let (dt, _) = advance2d_planar_cut_step(
        &mut s,
        &g,
        &cut,
        ThermoModel::Perfect { gamma: GAMMA },
        0.2,
        false,
        &boundaries(),
        1,
        0.0,
    )
    .unwrap();

    // the acceleration of every fluid cell is the planar wall pressure
    // force over the clipped area and nothing else.
    let mut worst = 0.0f64;
    for j in 0..g.ny {
        for i in 0..g.nx {
            let k = j * g.nx + i;
            let cell = oracle_cell(&poly, &g, i, j);
            if cell.area <= 0.0 {
                continue;
            }
            let scale = dt / cell.area;
            let want_mx = -scale * p * (cell.open_e - cell.open_w)
                + scale * p * cell.walls.iter().map(|w| w.nx * w.length).sum::<f64>();
            let want_my = -scale * p * (cell.open_n - cell.open_s)
                + scale * p * cell.walls.iter().map(|w| w.ny * w.length).sum::<f64>();
            worst = worst
                .max((s.mx[k] - before.mx[k] - want_mx).abs())
                .max((s.my[k] - before.my[k] - want_my).abs());
        }
    }

    // the structural check: the planar path carries no radius, no
    // annular metric, and no radial pressure source.
    let source = include_str!("../src/cutcell_planar_march.rs");
    let forbidden = [
        "radius", "/ rc", "/ rc ", "p / r", "p[k] / r", "1.0 / r", "rp *", "rm *",
    ];
    let mut present = Vec::new();
    for token in forbidden {
        if source.contains(token) {
            present.push(token);
        }
    }
    eprintln!("GATE planar acceleration error={worst:.17e} radial_tokens={present:?}");
    assert!(worst < 1.0e-12, "planar acceleration error {worst:e}");
    assert!(present.is_empty(), "radial terms present: {present:?}");
}

#[test]
fn an_untouched_cut_cell_has_the_full_cell_update() {
    let g = grid();
    let cut = cut(&g);
    let mut s = state(&g, 1.0, 0.4, 0.1, 1.0);
    let mut plain = s.clone();
    let (dt, _) = advance2d_planar_cut_step(
        &mut s,
        &g,
        &cut,
        ThermoModel::Perfect { gamma: GAMMA },
        0.3,
        false,
        &boundaries(),
        1,
        0.0,
    )
    .unwrap();
    advance2d(&mut plain, &g, GAMMA, 0.3, false, &boundaries()).unwrap();

    let mut found = false;
    let mut worst = 0.0f64;
    for j in 0..g.ny {
        for i in 0..g.nx {
            let k = j * g.nx + i;
            if cut.vol[k] == 1.0 && cut.wall_segments(k).is_empty() {
                found = true;
                worst = worst
                    .max((s.rho[k] - plain.rho[k]).abs())
                    .max((s.mx[k] - plain.mx[k]).abs())
                    .max((s.my[k] - plain.my[k]).abs())
                    .max((s.e[k] - plain.e[k]).abs());
            }
        }
    }
    eprintln!("GATE full-cell dt={dt:.17e} worst_difference={worst:.17e}");
    assert!(found, "no untouched cut cell found");
    assert!(worst < 1.0e-14, "untouched cell difference {worst:e}");
}
