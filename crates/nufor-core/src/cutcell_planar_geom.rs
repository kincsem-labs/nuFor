//! planar cut-cell geometry from one polygon dissection.
//!
//! one clipping of the polygon against every cell rectangle produces the cell's fluid area, the open length of each of its four faces, and the exact polygon segments that form the embedded boundary inside the cell.

/// one exact polygon segment of the embedded boundary inside a cell.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct WallSegment {
    pub x0: f64,
    pub y0: f64,
    pub x1: f64,
    pub y1: f64,
    pub length: f64,
    /// the outward unit normal of the body.
    pub nx: f64,
    pub ny: f64,
}

/// the planar cut geometry of a polygon body on a cartesian grid.
#[derive(Debug, Clone)]
pub struct PlanarCutGeom {
    pub nx: usize,
    pub ny: usize,
    /// the cell's fluid area fraction.
    pub vol: Vec<f64>,
    /// the open length of each vertical face, in metres.
    pub ax: Vec<f64>,
    /// the open length of each horizontal face, in metres.
    pub ay: Vec<f64>,
    /// the embedded-boundary segments inside each cell.
    pub walls: Vec<Vec<WallSegment>>,
    /// the total embedded-boundary length inside each cell.
    pub wall_len: Vec<f64>,
    /// the x coordinate of the cell's fluid-area centroid.
    pub cx: Vec<f64>,
    /// the y coordinate of the cell's fluid-area centroid.
    pub cy: Vec<f64>,
    /// whether the fluid-area centroid falls inside the solid body.
    pub centroid_in_body: Vec<bool>,
}

fn cross(ax: f64, ay: f64, bx: f64, by: f64) -> f64 {
    ax * by - ay * bx
}

/// whether a point lies inside a closed simple polygon.
pub fn point_in_polygon(poly: &[(f64, f64)], p: (f64, f64)) -> bool {
    point_inside(poly, p)
}

fn point_inside(poly: &[(f64, f64)], p: (f64, f64)) -> bool {
    // the query point is nudged off the ray's vertex level so the even-odd count is not ambiguous at a polygon vertex.
    let p = (p.0, p.1 + 1.0e-12);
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

/// clip a segment against a rectangle and return the clipped endpoints.
fn clip_segment(
    a: (f64, f64),
    b: (f64, f64),
    rect: (f64, f64, f64, f64),
) -> Option<((f64, f64), (f64, f64))> {
    let (xmin, xmax, ymin, ymax) = rect;
    let mut t0 = 0.0f64;
    let mut t1 = 1.0f64;
    let d = (b.0 - a.0, b.1 - a.1);
    let tests = [
        (-d.0, a.0 - xmin),
        (d.0, xmax - a.0),
        (-d.1, a.1 - ymin),
        (d.1, ymax - a.1),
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
        (a.0 + t0 * d.0, a.1 + t0 * d.1),
        (a.0 + t1 * d.0, a.1 + t1 * d.1),
    ))
}

/// the parameters where a polygon edge meets a grid edge.
fn edge_crossings(poly: &[(f64, f64)], p0: (f64, f64), p1: (f64, f64)) -> Vec<f64> {
    let mut ts = Vec::new();
    let r = (p1.0 - p0.0, p1.1 - p0.1);
    let n = poly.len();
    for k in 0..n {
        let q0 = poly[k];
        let q1 = poly[(k + 1) % n];
        let s = (q1.0 - q0.0, q1.1 - q0.1);
        let den = cross(r.0, r.1, s.0, s.1);
        let qp = (q0.0 - p0.0, q0.1 - p0.1);
        if den.abs() < 1.0e-30 {
            continue;
        }
        let t = cross(qp.0, qp.1, s.0, s.1) / den;
        let u = cross(qp.0, qp.1, r.0, r.1) / den;
        if (-1.0e-12..=1.0 + 1.0e-12).contains(&t) && (-1.0e-12..=1.0 + 1.0e-12).contains(&u) {
            ts.push(t.clamp(0.0, 1.0));
        }
    }
    ts
}

/// the open intervals of a grid edge that lie in the fluid.
fn fluid_intervals(poly: &[(f64, f64)], p0: (f64, f64), p1: (f64, f64)) -> Vec<(f64, f64)> {
    let mut ts = edge_crossings(poly, p0, p1);
    ts.push(0.0);
    ts.push(1.0);
    ts.sort_by(|a, b| a.partial_cmp(b).unwrap());
    ts.dedup_by(|a, b| (*a - *b).abs() < 1.0e-14);
    let mut out = Vec::new();
    for w in ts.windows(2) {
        let (t0, t1) = (w[0], w[1]);
        if t1 - t0 <= 1.0e-14 {
            continue;
        }
        let tm = 0.5 * (t0 + t1);
        let mid = (p0.0 + tm * (p1.0 - p0.0), p0.1 + tm * (p1.1 - p0.1));
        if !point_inside(poly, mid) {
            out.push((t0, t1));
        }
    }
    out
}

/// the boundary moments of one directed line piece.
///
/// the cell's fluid area and its centroid follow from green's theorem over
/// the same boundary pieces the area integral already walks, so the two
/// agree by construction. `ix2dy` and `iy2dx` are the integrals of `x^2 dy`
/// and `y^2 dx`, which give the centroid moments directly.
#[derive(Clone, Copy, Default)]
struct BoundaryMoments {
    area2: f64,
    ix2dy: f64,
    iy2dx: f64,
}

impl BoundaryMoments {
    fn add(&mut self, a: (f64, f64), b: (f64, f64)) {
        self.area2 += a.0 * b.1 - b.0 * a.1;
        self.ix2dy += (a.0 * a.0 + a.0 * b.0 + b.0 * b.0) * (b.1 - a.1) / 3.0;
        self.iy2dx += (a.1 * a.1 + a.1 * b.1 + b.1 * b.1) * (b.0 - a.0) / 3.0;
    }

    /// the signed area and the centroid of the enclosed fluid region.
    fn fluid_area_and_centroid(&self) -> (f64, f64, f64) {
        let area = 0.5 * self.area2;
        if area.abs() <= 1.0e-300 {
            return (0.0, 0.0, 0.0);
        }
        let cx = self.ix2dy / (2.0 * area);
        let cy = -self.iy2dx / (2.0 * area);
        (area, cx, cy)
    }
}

impl PlanarCutGeom {
    /// dissect a closed simple polygon body of either winding against a cartesian grid.
    pub fn from_polygon(
        poly: &[(f64, f64)],
        nx: usize,
        ny: usize,
        faces_x: &[f64],
        faces_y: &[f64],
    ) -> Self {
        let mut body: Vec<(f64, f64)> = Vec::with_capacity(poly.len());
        for v in poly {
            if let Some(&last) = body.last() {
                if ((v.0 - last.0).powi(2) + (v.1 - last.1).powi(2)).sqrt() < 1.0e-12 {
                    continue;
                }
            }
            body.push(*v);
        }
        let mut area2 = 0.0;
        for k in 0..body.len() {
            let a = body[k];
            let b = body[(k + 1) % body.len()];
            area2 += a.0 * b.1 - b.0 * a.1;
        }
        if area2 < 0.0 {
            body.reverse();
        }
        let n = nx * ny;
        let mut vol = vec![0.0f64; n];
        let mut ax = vec![0.0f64; ny * (nx + 1)];
        let mut ay = vec![0.0f64; nx * (ny + 1)];
        let mut walls: Vec<Vec<WallSegment>> = vec![Vec::new(); n];
        let mut wall_len = vec![0.0f64; n];
        let mut cx = vec![0.0f64; n];
        let mut cy = vec![0.0f64; n];
        let mut centroid_in_body = vec![false; n];

        // the face apertures, measured once on each shared face.
        for j in 0..ny {
            for f in 0..=nx {
                let p0 = (faces_x[f], faces_y[j]);
                let p1 = (faces_x[f], faces_y[j + 1]);
                let len = faces_y[j + 1] - faces_y[j];
                let open = fluid_intervals(&body, p0, p1);
                ax[j * (nx + 1) + f] = open.iter().map(|(t0, t1)| len * (t1 - t0)).sum();
            }
        }
        for i in 0..nx {
            for f in 0..=ny {
                let p0 = (faces_x[i], faces_y[f]);
                let p1 = (faces_x[i + 1], faces_y[f]);
                let len = faces_x[i + 1] - faces_x[i];
                let open = fluid_intervals(&body, p0, p1);
                ay[i * (ny + 1) + f] = open.iter().map(|(t0, t1)| len * (t1 - t0)).sum();
            }
        }

        for j in 0..ny {
            for i in 0..nx {
                let (x0, x1) = (faces_x[i], faces_x[i + 1]);
                let (y0, y1) = (faces_y[j], faces_y[j + 1]);
                let rect = (x0, x1, y0, y1);
                let cell_area = (x1 - x0) * (y1 - y0);
                let k = j * nx + i;
                // the fluid boundary is traversed counterclockwise around the cell and clockwise around the body's hole.
                let edges = [
                    ((x0, y0), (x1, y0)),
                    ((x1, y0), (x1, y1)),
                    ((x1, y1), (x0, y1)),
                    ((x0, y1), (x0, y0)),
                ];
                let mut moments = BoundaryMoments::default();
                for (p0, p1) in edges {
                    let open = fluid_intervals(&body, p0, p1);
                    for (t0, t1) in open {
                        let a = (p0.0 + t0 * (p1.0 - p0.0), p0.1 + t0 * (p1.1 - p0.1));
                        let b = (p0.0 + t1 * (p1.0 - p0.0), p0.1 + t1 * (p1.1 - p0.1));
                        moments.add(a, b);
                    }
                }
                for e in 0..body.len() {
                    let q0 = body[e];
                    let q1 = body[(e + 1) % body.len()];
                    if let Some((s0, s1)) = clip_segment(q0, q1, rect) {
                        let on_x = (s0.0 - s1.0).abs() < 1.0e-12
                            && ((s0.0 - x0).abs() < 1.0e-12 || (s0.0 - x1).abs() < 1.0e-12);
                        let on_y = (s0.1 - s1.1).abs() < 1.0e-12
                            && ((s0.1 - y0).abs() < 1.0e-12 || (s0.1 - y1).abs() < 1.0e-12);
                        if on_x || on_y {
                            continue;
                        }
                        let ex = q1.0 - q0.0;
                        let ey = q1.1 - q0.1;
                        let el = (ex * ex + ey * ey).sqrt();
                        if el <= 0.0 {
                            continue;
                        }
                        let length = ((s1.0 - s0.0).powi(2) + (s1.1 - s0.1).powi(2)).sqrt();
                        moments.add(s1, s0);
                        walls[k].push(WallSegment {
                            x0: s0.0,
                            y0: s0.1,
                            x1: s1.0,
                            y1: s1.1,
                            length,
                            nx: ey / el,
                            ny: -ex / el,
                        });
                        wall_len[k] += length;
                    }
                }
                let (area, mut fx_c, mut fy_c) = moments.fluid_area_and_centroid();
                let area = area.abs();
                vol[k] = if cell_area > 0.0 {
                    (area / cell_area).clamp(0.0, 1.0)
                } else {
                    0.0
                };
                // a cell that is entirely solid has no fluid centroid, so
                // it falls back to the cartesian centre.
                if area <= 0.0 {
                    fx_c = 0.5 * (x0 + x1);
                    fy_c = 0.5 * (y0 + y1);
                }
                cx[k] = fx_c;
                cy[k] = fy_c;
                centroid_in_body[k] = point_inside(&body, (fx_c, fy_c));
            }
        }
        PlanarCutGeom {
            nx,
            ny,
            vol,
            ax,
            ay,
            walls,
            wall_len,
            cx,
            cy,
            centroid_in_body,
        }
    }

    /// the open length of the vertical face between columns f-1 and f.
    #[inline]
    pub fn ax_at(&self, f: usize, j: usize) -> f64 {
        self.ax[j * (self.nx + 1) + f]
    }

    /// the open length of the horizontal face between rows f-1 and f.
    #[inline]
    pub fn ay_at(&self, f: usize, i: usize) -> f64 {
        self.ay[i * (self.ny + 1) + f]
    }

    /// the embedded-boundary segments inside one cell.
    #[inline]
    pub fn wall_segments(&self, k: usize) -> &[WallSegment] {
        &self.walls[k]
    }
}
