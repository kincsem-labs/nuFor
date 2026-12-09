//! the immersed body's grid classification on a non-uniform grid.
//!
//! the body cache classifies each cell as solid, near-wall, or fluid and
//! marks the faces the surface crosses. on a uniform grid the cell width
//! is a scalar. on a graded grid every cell has its own width, so the
//! near-wall band and the crossed-face probes must follow the cell's real
//! dimensions.

use nufor_core::{body_cache, rectilinear_grid2d, Grid2d};

/// a graded grid: 20 x columns whose widths grow, 20 y rows whose widths
/// shrink toward the top, so a single scalar width is wrong in both axes.
fn graded() -> Grid2d {
    let mut fx = vec![0.0f64];
    let mut x = 0.0;
    let mut w = 0.01;
    for _ in 0..20 {
        x += w;
        fx.push(x);
        w *= 1.05;
    }
    let mut fy = vec![0.0f64];
    let mut y = 0.0;
    let mut w = 0.002;
    for _ in 0..20 {
        y += w;
        fy.push(y);
        w *= 1.08;
    }
    rectilinear_grid2d(&fx, &fy).unwrap()
}

/// the band's scale factor: the caller passes a band built from the
/// grid's own smallest cell, so the factor between that and the local
/// cell size is what carries the intent to every cell.
fn band_factor() -> f64 {
    1.5
}

/// the band a cell may reach into, in metres.
fn local_band(g: &Grid2d, i: usize, j: usize) -> f64 {
    band_factor() * g.dxs[i].min(g.dys[j])
}

/// the band's half-width must follow the cell's own size.
///
/// the band collects the fluid cells next to the surface so their normal
/// velocity can be projected out. on a graded grid the cell's extent in
/// each direction differs, so a band built from the grid's minimum width
/// reaches much less far into a coarse row than into a fine one. the
/// contract is that the band scales with the local cell, so a fluid cell
/// sitting one local cell from the wall is captured whatever its size.
#[test]
fn body_band_follows_the_cell_size_on_a_graded_grid() {
    let g = graded();
    // a flat wall at y = 0.05, with the body below it.
    let sdf = |_x: f64, y: f64| y - 0.05;
    let band = 1.5 * g.dx.min(g.dy);
    let cache = body_cache(&g, &sdf, band);

    // the rows below the wall are inside the body.
    let wall_row = (0..g.ny)
        .find(|&j| g.faces_y[j] < 0.05 && g.faces_y[j + 1] > 0.05)
        .expect("the wall must fall inside a row");
    assert!(
        (0..wall_row).all(|j| (0..g.nx).all(|i| cache.mask[j * g.nx + i])),
        "every row below the wall must be solid"
    );

    // every fluid cell whose centre is within its local band of the wall
    // must be in the band. the local band is what a cell can reach into,
    // so this is the same contract on a uniform grid.
    let mut checked = 0;
    for j in 0..g.ny {
        for i in 0..g.nx {
            let k = j * g.nx + i;
            if cache.mask[k] {
                continue;
            }
            let d = sdf(g.centers_x[k], g.centers_y[k]);
            if d > 0.0 && d < local_band(&g, i, j) {
                assert!(
                    cache.band_cells.contains(&k),
                    "the fluid cell at ({:.5},{:.5}) is {d:.6} from the wall, inside its local band {:.6}, but is not in the band",
                    g.centers_x[k],
                    g.centers_y[k],
                    local_band(&g, i, j)
                );
                checked += 1;
            }
        }
    }
    assert!(checked > 0, "the grid must hold cells next to the wall");
}

/// the band must not swallow cells it cannot reach.
///
/// the band is a distance from the surface, so it is measured in metres.
/// a scalar cell width on a graded grid either under-reaches (leaving
/// unprojected cells next to the wall) or over-reaches (projecting cells
/// that are nowhere near the wall). the contract is that no band cell
/// sits further from the wall than its own local band allows.
#[test]
fn body_band_does_not_overreach_on_a_graded_grid() {
    let g = graded();
    let sdf = |_x: f64, y: f64| y - 0.05;
    let band = 1.5 * g.dx.min(g.dy);
    let cache = body_cache(&g, &sdf, band);
    for &k in &cache.band_cells {
        let x = g.centers_x[k];
        let y = g.centers_y[k];
        let d = sdf(x, y);
        let i = k % g.nx;
        let j = k / g.nx;
        assert!(
            d < local_band(&g, i, j),
            "a band cell at ({x:.5},{y:.5}) sits {d:.6} from the wall, past its local band {:.6}",
            local_band(&g, i, j)
        );
    }
}

/// the crossed-face probe must sit on the real face location.
///
/// the cache marks a face as a wall when the surface crosses it while
/// both adjacent cell centres sit outside the body. the probe samples the
/// signed distance at the face and at quarter points either side. on a
/// graded grid the face is not at `xmin + f * dx`, so a probe built from
/// the scalar spacing looks in the wrong place and misses the crossing
/// entirely: the face stays open and the flow leaks through the body.
#[test]
fn crossed_face_probe_follows_the_real_face_location() {
    let g = graded();
    // put the wall exactly on an interior x face, so the surface
    // genuinely crosses that face.
    let face = 7;
    let wall_x = g.faces_x[face];
    let sdf = |x: f64, _y: f64| wall_x - x;
    let band = 1.5 * g.dx.min(g.dy);
    let cache = body_cache(&g, &sdf, band);

    let marked = (0..g.ny).any(|j| cache.wall_faces_x[j * (g.nx + 1) + face]);
    assert!(
        marked,
        "the face at x={} must be marked as crossed",
        g.faces_x[face]
    );
    // and a face the wall does not touch must stay open.
    let clear = (0..g.ny).any(|j| cache.wall_faces_x[j * (g.nx + 1) + (face + 2)]);
    assert!(!clear, "a face away from the wall must stay open");
}

/// a face the surface only grazes at its far end stays open.
///
/// the crossed-face pass probes the signed distance on the face's own line,
/// at the face's coordinate and a quarter cell either side of it. an
/// earlier version also walked the face's extent and sealed a face
/// whenever the surface crossed it anywhere along that extent. that was
/// wrong: a face the surface only grazes at one end was closed too, the
/// viscous lane saw a wall where the flow still had to pass, and the march
/// blew up.
///
/// the showcase's 450x1050 grid is the instance: the walk broke the run at
/// step 16 with a density of 5.75, while the face-line probes carried it
/// through 60 steps with the density ratio settling back to 1.108.
///
/// the contract is that a face is a wall only when the surface crosses the
/// face's own line near the probe. the test builds the grazing case
/// directly: a steep surface that meets the face's line exactly at the
/// face's far corner and stays well clear of it everywhere else.
#[test]
fn a_face_the_surface_only_grazes_stays_open() {
    // a 4 x 4 grid of unit cells.
    let fx = vec![0.0f64, 1.0, 2.0, 3.0, 4.0];
    let fy = vec![0.0f64, 1.0, 2.0, 3.0, 4.0];
    let g = rectilinear_grid2d(&fx, &fy).unwrap();
    // a steep surface that meets the line y = 3 at x = 3 and is half a cell
    // above that line at x = 2.5, where the probe sits.
    let sdf = |x: f64, y: f64| (3.0 + 2.0 * (3.0 - x)) - y;
    let band = 1.5 * g.dx.min(g.dy);
    let cache = body_cache(&g, &sdf, band);

    // the top face of the cell (2,2) is the y face indexed (i=2, f=3). the
    // probe sits at the cell's centre x = 2.5, where the surface is 0.5
    // above the face, so the three probes all land on the same side.
    assert!(
        !cache.wall_faces_y[2 * (g.ny + 1) + 3],
        "a face the surface only grazes at its far end must stay open"
    );
}

/// a face the surface crosses on its own line is a wall.
///
/// the counterpart of the grazing case: the surface meets the face's line
/// where the probe stands, so the face closes.
#[test]
fn a_face_the_surface_crosses_on_its_own_line_is_a_wall() {
    let fx = vec![0.0f64, 1.0, 2.0, 3.0, 4.0];
    let fy = vec![0.0f64, 1.0, 2.0, 3.0, 4.0];
    let g = rectilinear_grid2d(&fx, &fy).unwrap();
    // a half plane whose surface cuts the cell (2,2) diagonally. the surface
    // is y = 5.0 - 0.75 * x, and the body is the region above it.
    let sdf = |x: f64, y: f64| (5.0 - 0.75 * x) - y;
    let band = 1.5 * g.dx.min(g.dy);
    let cache = body_cache(&g, &sdf, band);

    // the cell (2,2) spans x 2..3, y 2..3. its centre (2.5, 2.5) is on the
    // surface's lower side, so the cell is fluid.
    let k = 2 * g.nx + 2;
    assert!(!cache.mask[k], "the cell centre is below the surface");
    // the top face's own line is y = 3, and the surface crosses that line
    // at x = 2.667, so the probe on that line sees the crossing.
    assert!(
        cache.wall_faces_y[2 * (g.ny + 1) + 3],
        "the top face is crossed on its own line and must be a wall"
    );
}

/// the cache must notice that the MESH changed under it.
///
/// the cache signature holds the grid dimensions and four corner probes.
/// two grids with the same shape and the same corner cell centres but a
/// different interior produce the same signature, so the second grid
/// silently reuses the first grid's solid mask. the body sits on
/// different cells in the two grids, so the reused mask mislocates the
/// wall by whole cells.
///
/// the contract is that a cached mask is only reused when the grid it
/// was built for is the grid being asked about.
#[test]
fn body_cache_rebuilds_when_the_mesh_changes_under_the_same_shape() {
    let nx = 40;
    let ny = 40;
    let mut fx = Vec::new();
    for i in 0..=nx {
        fx.push(-1.0 + 2.0 * i as f64 / nx as f64);
    }
    let fy_uniform: Vec<f64> = (0..=ny)
        .map(|j| -1.0 + 2.0 * j as f64 / ny as f64)
        .collect();

    // the second grid holds the four outer faces exactly where the uniform
    // grid has them, so the four corner cell centres match bit for bit,
    // but warps the interior rows into a different distribution.
    let mut fy_other = vec![0.0f64; ny + 1];
    fy_other[0] = fy_uniform[0];
    fy_other[1] = fy_uniform[1];
    fy_other[ny - 1] = fy_uniform[ny - 1];
    fy_other[ny] = fy_uniform[ny];
    let lo = fy_uniform[1];
    let hi = fy_uniform[ny - 1];
    for (j, face) in fy_other.iter_mut().enumerate().take(ny - 1).skip(2) {
        let t = (j - 1) as f64 / (ny - 2) as f64;
        let warped = t * t * (3.0 - 2.0 * t);
        *face = lo + (hi - lo) * warped;
    }

    let ga = rectilinear_grid2d(&fx, &fy_uniform).unwrap();
    let gb = rectilinear_grid2d(&fx, &fy_other).unwrap();
    assert_eq!(
        (ga.nx, ga.ny),
        (gb.nx, gb.ny),
        "the two grids must share a shape"
    );

    // the four corner probes are identical, so the old signature could
    // not tell these two grids apart.
    let corner = |g: &Grid2d, i: usize, j: usize| {
        let k = j * g.nx + i;
        g.centers_x[k].to_bits() ^ g.centers_y[k].to_bits()
    };
    for (i, j) in [(0usize, 0usize), (nx - 1, 0), (0, ny - 1), (nx - 1, ny - 1)] {
        assert_eq!(
            corner(&ga, i, j),
            corner(&gb, i, j),
            "the corner cells must match so the old signature collides"
        );
    }

    let dist = |x: f64, y: f64| (x.powi(2) + y.powi(2)).sqrt() - 0.30;
    let band = 1.5 * ga.dx.min(ga.dy);

    let _ca = body_cache(&ga, &dist, band);
    let cb = body_cache(&gb, &dist, band);

    let expected: usize = gb
        .centers_x
        .iter()
        .zip(gb.centers_y.iter())
        .filter(|(x, y)| dist(**x, **y) <= 0.0)
        .count();
    let got = cb.mask.iter().filter(|&&b| b).count();
    assert_eq!(
        got, expected,
        "the cache reused the other grid's mask: {} solid cells, the second grid's geometry says {}",
        got, expected
    );
}
