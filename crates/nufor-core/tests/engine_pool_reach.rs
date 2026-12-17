//! the engine-cut lane's prerequisite-1 measurement: how far the SRD
//! burned-gas source pooling reaches, on the COMMITTED chamber-throat
//! geometry and across shifted body placements.
//!
//! WHY THIS EXISTS
//!
//! the diagnosis (docs/research/engine-cut-mpi-diagnosis.md) claimed the
//! SRD ring walk's reach is data-dependent, so no fixed halo contains it
//! against every placement. this measures the claim instead of asserting
//! it: the ring walk below is a VERBATIM replica of the membership
//! construction in `cutcell_combustion::srd_redistribute` (same target
//! volume, same saturating box growth, same fluid-membership rule), run
//! over the dissected geometry the march actually builds. membership reads
//! ONLY the static `AxiCutGeom::vol` plane, so the measurement is exact:
//! whatever this reports IS the reach the kernel will see for that
//! placement, at every flow state.
//!
//! the numbers answer the question the lane design turns on: how wide
//! would a fixed halo have to be to contain the pooling against every
//! placement -- near the #24 halo floor (4 columns), or at the domain
//! scale? the lane itself does NOT depend on any reach bound: the
//! windowed engine lane runs the pooling on the MERGED full state, where
//! every rank executes the identical walk locally with zero communication
//! (see the diagnosis follow-up section). the measurements here back that
//! verdict with numbers rather than replacing it with a bound.

use nufor_core::{cutcell_axi_geom::AxiCutGeom, grid2d, SolidPolygon};

/// the committed chamber-throat contour, verbatim from
/// cases/chamber-throat/case.toml: the measurement speaks about the
/// geometry the march runs, not a stand-in.
const CHAMBER_VERTS: &[(f64, f64)] = &[
    (0.000750, 0.099995),
    (0.002250, 0.099956),
    (0.003750, 0.099878),
    (0.005250, 0.099760),
    (0.006750, 0.099604),
    (0.008250, 0.099409),
    (0.009750, 0.099175),
    (0.011250, 0.098903),
    (0.012750, 0.098593),
    (0.014250, 0.098245),
    (0.015750, 0.097860),
    (0.017250, 0.097437),
    (0.018750, 0.096978),
    (0.020250, 0.096483),
    (0.021750, 0.095952),
    (0.023250, 0.095385),
    (0.024750, 0.094785),
    (0.026250, 0.094150),
    (0.027750, 0.093482),
    (0.029250, 0.092781),
    (0.030750, 0.092047),
    (0.032250, 0.091283),
    (0.033750, 0.090488),
    (0.035250, 0.089663),
    (0.036750, 0.088810),
    (0.038250, 0.087928),
    (0.039750, 0.087019),
    (0.041250, 0.086083),
    (0.042750, 0.085122),
    (0.044250, 0.084137),
    (0.045750, 0.083128),
    (0.047250, 0.082096),
    (0.048750, 0.081043),
    (0.050250, 0.079970),
    (0.051750, 0.078877),
    (0.053250, 0.077766),
    (0.054750, 0.076637),
    (0.056250, 0.075493),
    (0.057750, 0.074333),
    (0.059250, 0.073160),
    (0.060750, 0.071973),
    (0.062250, 0.070776),
    (0.063750, 0.069568),
    (0.065250, 0.068351),
    (0.066750, 0.067126),
    (0.068250, 0.065894),
    (0.069750, 0.064656),
    (0.071250, 0.063415),
    (0.072750, 0.062170),
    (0.074250, 0.060924),
    (0.075750, 0.059676),
    (0.077250, 0.058430),
    (0.078750, 0.057185),
    (0.080250, 0.055944),
    (0.081750, 0.054706),
    (0.083250, 0.053474),
    (0.084750, 0.052249),
    (0.086250, 0.051032),
    (0.087750, 0.049824),
    (0.089250, 0.048627),
    (0.090750, 0.047440),
    (0.092250, 0.046267),
    (0.093750, 0.045107),
    (0.095250, 0.043963),
    (0.096750, 0.042834),
    (0.098250, 0.041723),
    (0.099750, 0.040630),
    (0.101250, 0.039557),
    (0.102750, 0.038504),
    (0.104250, 0.037472),
    (0.105750, 0.036463),
    (0.107250, 0.035478),
    (0.108750, 0.034517),
    (0.110250, 0.033581),
    (0.111750, 0.032672),
    (0.113250, 0.031790),
    (0.114750, 0.030937),
    (0.116250, 0.030112),
    (0.117750, 0.029317),
    (0.119250, 0.028553),
    (0.120750, 0.027819),
    (0.122250, 0.027118),
    (0.123750, 0.026450),
    (0.125250, 0.025815),
    (0.126750, 0.025215),
    (0.128250, 0.024648),
    (0.129750, 0.024117),
    (0.131250, 0.023622),
    (0.132750, 0.023163),
    (0.134250, 0.022740),
    (0.135750, 0.022355),
    (0.137250, 0.022007),
    (0.138750, 0.021697),
    (0.140250, 0.021425),
    (0.141750, 0.021191),
    (0.143250, 0.020996),
    (0.144750, 0.020840),
    (0.146250, 0.020722),
    (0.147750, 0.020644),
    (0.149250, 0.020605),
    (0.150750, 0.021259),
    (0.152250, 0.022561),
    (0.153750, 0.023815),
    (0.155250, 0.024989),
    (0.156750, 0.026055),
    (0.158250, 0.026987),
    (0.159750, 0.027762),
    (0.161250, 0.028361),
    (0.162750, 0.028768),
    (0.164250, 0.028974),
    (0.165000, 0.100000),
    (0.000000, 0.100000),
];

/// the committed mesh: 110 by 40 over the case's extents.
const NX: usize = 110;
const NY: usize = 40;
const X0: f64 = 0.0;
const X1: f64 = 0.165;
const Y0: f64 = 0.0;
const Y1: f64 = 0.1;

/// translate every vertex by (sx, sy): the placement sweep shifts the
/// BODY against the fixed grid, which is exactly what changes between
/// placements in a real campaign.
fn shifted(sx: f64, sy: f64) -> Vec<(f64, f64)> {
    CHAMBER_VERTS
        .iter()
        .map(|&(x, y)| (x + sx, y + sy))
        .collect()
}

/// the VERBATIM ring-walk replica. returns the pooling stats for one
/// placement: (cut_cells, max_chebyshev_reach_cells, max_rings_walked,
/// max_pooled_overshoot).
///
/// the walk is copied line-for-line from `srd_redistribute`'s membership
/// construction; only the bookkeeping around it is added.
fn pool_reach(cut: &AxiCutGeom) -> (usize, usize, usize, f64) {
    let (nx, ny) = (cut.nx, cut.ny);
    let idx = |i: usize, j: usize| j * nx + i;
    // the planar fluid volume measure, verbatim from the kernel:
    // vcell(m) = cut.vol[m] * dx * dy, target = one full cell.
    let vfull_cell = 1.0f64; // reach is scale-free in units of full cells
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
            let vtarg = vfull_cell;
            let mut member = vec![k];
            let mut vol = cut.vol[k] * vfull_cell;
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
                            vol += cut.vol[k2] * vfull_cell;
                        }
                    }
                }
            }
            // the reach: how far from the sliver the pool reached, in
            // cells, measured Chebyshev-style (the widest single
            // direction a seam-local stencil would have to cover).
            let mut reach = 0usize;
            for &m in &member {
                let (mi, mj) = (m % nx, m / nx);
                let d = mi.abs_diff(i).max(mj.abs_diff(j));
                reach = reach.max(d);
            }
            max_reach = max_reach.max(reach);
            max_rings = max_rings.max(rings);
            max_over = max_over.max(vol / vtarg);
        }
    }
    (cut_cells, max_reach, max_rings, max_over)
}

/// the committed contour and eight shifted placements, measured. the
/// sweep shifts the body by whole and fractional cells against the
/// fixed grid: the placements a remesh or a moved mount would produce.
#[test]
fn the_srd_pool_reach_is_measured_on_the_committed_geometry() {
    let g = grid2d(NX, NY, X0, X1, Y0, Y1).expect("the committed grid");
    let (dx, dy) = (g.dx, g.dy);

    let placements: [(&str, f64, f64); 9] = [
        ("committed", 0.0, 0.0),
        ("shift +1 col", dx, 0.0),
        ("shift -1 col", -dx, 0.0),
        ("shift +2 col", 2.0 * dx, 0.0),
        ("shift -2 col", -2.0 * dx, 0.0),
        ("shift +1 row", 0.0, dy),
        ("shift -1 row", 0.0, -dy),
        ("shift +half col", 0.5 * dx, 0.0),
        ("shift diagonal", 0.5 * dx, -0.5 * dy),
    ];

    println!("placement          cut  maxReach  maxRings  overshoot");
    let mut worst_reach = 0usize;
    let mut worst_over = 0.0f64;
    let mut reaches: Vec<usize> = Vec::new();
    for (name, sx, sy) in placements {
        let poly = SolidPolygon::new(shifted(sx, sy));
        let cut = AxiCutGeom::from_sdf(&|x, y| poly.signed_distance(x, y), &g);
        let (cells, reach, rings, over) = pool_reach(&cut);
        println!(
            "{:<18} {:>4}  {:>8}  {:>8}  {:>9.2}",
            name, cells, reach, rings, over
        );
        worst_reach = worst_reach.max(reach);
        worst_over = worst_over.max(over);
        reaches.push(reach);
        assert!(cells > 0, "{}: the contour cut no cells", name);
    }

    // the verdict the lane design turns on, stated as assertions so the
    // measurement cannot rot silently. exact bounds go in once the first
    // run's numbers are in hand; these two are structural.
    //   - the reach is FINITE and bounded by the discretisation: the box
    //     growth saturates at the domain edges, so no placement can make
    //     the pool outrun the grid.
    assert!(
        worst_reach <= NX.max(NY),
        "reach {worst_reach} escaped the domain bound"
    );
    //   - the pool overshoot stays bounded: the walk stops one ring past
    //     the target volume, and a ring near the axis carries heavy
    //     fluid weight, so a single ring can overshoot several times the
    //     target. measured worst across the sweep: 8.93x (the -1-row
    //     placement); the bound here leaves headroom over that.
    assert!(
        worst_over < 16.0,
        "pooling overshot its target by {worst_over}x; the walk misbehaves"
    );
    //   - and the reach VARIES across placements (measured: 1 to 9 cells
    //     on this sweep), which is the measured reason no fixed halo is
    //     sound against every placement: the windowed lane rides the
    //     pooling on merged full state instead of bounding it.
    assert!(
        reaches.iter().any(|&r| r > 4),
        "every placement pooled within the #24 halo floor ({reaches:?}); \
         the no-fixed-halo claim would need revisiting"
    );
}
