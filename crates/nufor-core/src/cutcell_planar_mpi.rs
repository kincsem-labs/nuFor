//! the planar cut-cell euler lane under an x-slab mpi decomposition.
//!
//! # the scheme
//!
//! every rank holds the full conserved state: the chunked march
//! broadcasts it after every step, exactly like the masked-body lanes.
//! each rank then evaluates the serial cut-cell heun march on a *window*
//! of columns — its owned slab widened by a halo on both sides, clipped
//! to the domain — through the serial kernels themselves
//! ([`crate::cutcell_planar_march`]) on a window grid plus a sliced copy
//! of the cut geometry. the per-cell arithmetic is therefore bit-identical
//! to the serial march by construction, not by a parallel reformulation
//! of it.
//!
//! # why the window is big enough
//!
//! two couplings cross a column boundary, and the halo has to cover both:
//!
//! 1. the open-face fluxes carry a muscl slope budget: a cell's divergence
//!    reads its neighbours' reconstructed states, and the heun form
//!    evaluates twice, so a wrong value at a window-edge cell propagates a
//!    few columns inward before every owned cell reads only clean inputs.
//!    the four-column halo floor covers that contamination depth.
//! 2. the boundary-condition ghosts answer only the pad slots outside the
//!    window. where the window touches the domain edge it carries the
//!    case's real boundary conditions; interior window edges answer
//!    transmissive ghosts whose values the halo keeps away from the owned
//!    columns.
//!
//! the viscous form's stencil reach is NOT bounded this way — it walks to
//! the two nearest fluid cells and skips solid runs of any length — so
//! viscous cut cases are routed to the serial rank-0 march instead of
//! being windowed (see the coverage note below).
//!
//! the global scalars the kernels read — the per-cell increments' largest
//! value (`dt_face`) and the characteristic boundary's reference lengths —
//! are computed on the full replicated state, so every rank passes the
//! same numbers the serial march passes, bit for bit.
//!
//! # the merge
//!
//! each rank extracts its owned columns and ships them through the
//! collector's gather, which rebuilds the full state on rank 0; the
//! broadcast then hands every rank the same merged state for the next
//! step's windowing. both collectives move bytes, never arithmetic, so
//! the merge introduces no roundoff.
//!
//! # coverage
//!
//! the lane covers the inviscid perfect-gas and equilibrium-air forms on
//! any boundary-condition set the serial cut march serves; both reproduce
//! the serial march bit for bit at every rank count (the committed gate
//! checks the byte identity of the restart files). the viscous form is
//! withheld: the interior viscous momentum stencil skips solid runs of
//! unbounded length, so its nodes can land on window-edge columns whose
//! stage-one state the ghost taints — no finite halo contains that
//! coupling against every body placement (measured drift 3.1e-11 in
//! x-momentum at np>=2). the cli routes viscous cut cases to the serial
//! rank-0 march with a loud notice instead. the species closures (park5,
//! combustion) are rejected: their serial cut path does not exist yet
//! either. sa turbulence stays refused, matching the serial lane.

use crate::cutcell_planar_geom::{PlanarCutGeom, WallSegment};
use crate::cutcell_planar_march::{
    cut_heun_step_with, planar_cut_global_dt, planar_cut_local_dts, CutStepRefs,
};
use crate::error::Error;
use crate::ffi_mpi::{mpi_bcast_state, MpiSession};
use crate::grid2d::Grid2d;
use crate::solver2d::{Bc2d, Boundaries2d};
use crate::state2d::ConservedState2d;
use crate::thermo::ThermoModel;

extern "C" {
    fn nfor_mpi_gather(
        rho: *const f64,
        mx: *const f64,
        my: *const f64,
        e: *const f64,
        nloc: i32,
        nx: i32,
        ny: i32,
        out: *mut f64,
        ierr: *mut i32,
    );
}

/// the smallest halo the window carries: the heun form's contamination
/// depth is three columns, and one spare column keeps the margin honest
/// when the body is nowhere near a seam.
const HALO_FLOOR: usize = 4;

/// slice the grid to a column window [w0, w1), copying the parent's exact
/// cell widths and centers. rebuilding the window's coordinates with a
/// fresh constructor would shift them by rounding, and the viscous
/// stencil divides by those coordinates, so the window inherits the
/// parent's numbers verbatim.
fn window_grid(g: &Grid2d, w0: usize, w1: usize) -> Grid2d {
    let nw = w1 - w0;
    let mut centers_x = vec![0.0; nw * g.ny];
    let mut centers_y = vec![0.0; nw * g.ny];
    for j in 0..g.ny {
        for iw in 0..nw {
            let k_src = j * g.nx + (w0 + iw);
            let k_dst = j * nw + iw;
            centers_x[k_dst] = g.centers_x[k_src];
            centers_y[k_dst] = g.centers_y[k_src];
        }
    }
    Grid2d {
        nx: nw,
        ny: g.ny,
        xmin: g.faces_x[w0],
        xmax: g.faces_x[w1],
        ymin: g.ymin,
        ymax: g.ymax,
        dx: g.dx,
        dy: g.dy,
        dxs: g.dxs[w0..w1].to_vec(),
        dys: g.dys.clone(),
        centers_x,
        centers_y,
        faces_x: g.faces_x[w0..=w1].to_vec(),
        faces_y: g.faces_y.clone(),
    }
}

/// slice the cut geometry to a column window, copying every plane. the
/// dissection is static, so the window's apertures and wall segments are
/// the parent's values verbatim.
fn window_geom(cut: &PlanarCutGeom, w0: usize, w1: usize) -> PlanarCutGeom {
    let (nx, ny) = (cut.nx, cut.ny);
    let nw = w1 - w0;
    let n = nw * ny;
    let mut vol = vec![0.0; n];
    let mut walls: Vec<Vec<WallSegment>> = vec![Vec::new(); n];
    let mut wall_len = vec![0.0; n];
    let mut cx = vec![0.0; n];
    let mut cy = vec![0.0; n];
    let mut centroid_in_body = vec![false; n];
    for j in 0..ny {
        for iw in 0..nw {
            let k_src = j * nx + (w0 + iw);
            let k_dst = j * nw + iw;
            vol[k_dst] = cut.vol[k_src];
            walls[k_dst] = cut.walls[k_src].clone();
            wall_len[k_dst] = cut.wall_len[k_src];
            cx[k_dst] = cut.cx[k_src];
            cy[k_dst] = cut.cy[k_src];
            centroid_in_body[k_dst] = cut.centroid_in_body[k_src];
        }
    }
    // the vertical faces: the window's face f sits at global face w0+f.
    let mut ax = vec![0.0; ny * (nw + 1)];
    for j in 0..ny {
        for f in 0..=nw {
            ax[j * (nw + 1) + f] = cut.ax[j * (nx + 1) + (w0 + f)];
        }
    }
    // the horizontal faces keep their own column of the parent's ay plane.
    let mut ay = vec![0.0; nw * (ny + 1)];
    for i in 0..nw {
        for f in 0..=ny {
            ay[i * (ny + 1) + f] = cut.ay[(w0 + i) * (ny + 1) + f];
        }
    }
    PlanarCutGeom {
        nx: nw,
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

/// slice the conserved state to a column window.
fn window_state(
    st: &ConservedState2d,
    g_nx: usize,
    ny: usize,
    w0: usize,
    w1: usize,
) -> ConservedState2d {
    let nw = w1 - w0;
    let n = nw * ny;
    let mut out = ConservedState2d {
        rho: vec![0.0; n],
        mx: vec![0.0; n],
        my: vec![0.0; n],
        e: vec![0.0; n],
    };
    for j in 0..ny {
        for iw in 0..nw {
            let k_src = j * g_nx + (w0 + iw);
            let k_dst = j * nw + iw;
            out.rho[k_dst] = st.rho[k_src];
            out.mx[k_dst] = st.mx[k_src];
            out.my[k_dst] = st.my[k_src];
            out.e[k_dst] = st.e[k_src];
        }
    }
    out
}

/// the window bounds for an owned slab [i0, i1): the slab widened by the
/// contamination-depth halo on both sides, clipped to the domain.
///
/// the inviscid stencil's reach is bounded — the muscl divergence reads a
/// five-cell budget and the heun form evaluates twice, so a wrong value
/// at a window-edge column propagates at most four columns inward before
/// every owned cell reads only clean inputs. the four-column floor covers
/// that depth exactly.
///
/// the viscous form is deliberately NOT windowed here: its interior
/// momentum stencil walks each row to the two nearest fluid cells and
/// skips solid runs of unbounded length, so no fixed halo contains the
/// coupling against every body placement. the cli routes viscous cut
/// cases to the serial rank-0 march with a loud notice instead (see the
/// coverage note above).
fn window_bounds(cut: &PlanarCutGeom, i0: usize, i1: usize) -> (usize, usize) {
    (i0.saturating_sub(HALO_FLOOR), (i1 + HALO_FLOOR).min(cut.nx))
}

/// unpack the collector's rank-major gather buffer into the global
/// row-major state on rank 0.
fn unpack_gathered(st: &mut ConservedState2d, nx: usize, ny: usize, gathered: &[f64]) {
    let n = nx * ny;
    for k in 0..n {
        st.rho[k] = gathered[k * 4];
        st.mx[k] = gathered[k * 4 + 1];
        st.my[k] = gathered[k * 4 + 2];
        st.e[k] = gathered[k * 4 + 3];
    }
}

/// one cut-cell heun step over this rank's slab of the replicated full
/// state, merged across ranks, applied to `st` in place. returns the
/// physical step the serial march would report for the same state.
///
/// every rank ends holding the identical merged state, so the next step's
/// windowing, the stop decision and the residual measurement agree across
/// ranks by construction.
#[allow(clippy::too_many_arguments)]
pub fn cut_step_merged(
    st: &mut ConservedState2d,
    g: &Grid2d,
    cut: &PlanarCutGeom,
    model: ThermoModel,
    bc: &Boundaries2d,
    cfl: f64,
    muscl: bool,
    nthreads: usize,
    mu: f64,
) -> Result<f64, Error> {
    match model {
        ThermoModel::Perfect { .. } | ThermoModel::EqAir { .. } => {}
        _ => return Err(Error::InvalidArgs),
    }
    if cut.nx != g.nx || cut.ny != g.ny || cut.vol.len() != g.nx * g.ny {
        return Err(Error::InvalidArgs);
    }
    if cfl <= 0.0 {
        return Err(Error::InvalidArgs);
    }
    let n_full = g.nx * g.ny;
    if st.rho.len() != n_full {
        return Err(Error::InvalidArgs);
    }
    // the process-global session and this rank's slab. case_init is the
    // canonical decomposition; the collector's gather mirrors it exactly.
    MpiSession::new()?;
    let (rank, i0, nx_local_i) = MpiSession::case_init(g.nx, g.ny)?;
    let (i0, nx_local, rank) = (i0 as usize, nx_local_i as usize, rank as usize);
    let i1 = i0 + nx_local;

    // the equilibrium-air lane needs its closure tables shipped once per
    // process, the way the fortran marches ship them.
    if matches!(model, ThermoModel::EqAir { .. }) {
        static SHIPPED: std::sync::Once = std::sync::Once::new();
        SHIPPED.call_once(|| {
            crate::ffi_mpi::ship_cea_table();
            crate::ffi_mpi::ship_tgas1_tables();
        });
    }

    if nx_local == 0 {
        // more ranks than columns: this rank owns nothing, but the
        // collectives still run so the world count matches. a zero-length
        // slab still needs a live pointer for the gather's send buffers.
        let dummy = [0.0f64; 1];
        let mut gathered = vec![0.0f64; 4 * n_full];
        let mut ierr: i32 = 0;
        unsafe {
            nfor_mpi_gather(
                dummy.as_ptr(),
                dummy.as_ptr(),
                dummy.as_ptr(),
                dummy.as_ptr(),
                0,
                g.nx as i32,
                g.ny as i32,
                gathered.as_mut_ptr(),
                &mut ierr,
            );
        }
        if ierr != 0 {
            return Err(Error::InvalidArgs);
        }
        if rank == 0 {
            unpack_gathered(st, g.nx, g.ny, &gathered);
        }
        mpi_bcast_state(st)?;
        return planar_cut_global_dt(st, g, cut, model, cfl, mu);
    }

    // the per-cell increments and the global scalars, computed on the
    // full replicated state: the same functions on the same numbers the
    // serial march feeds them, so every rank holds bit-identical values.
    let dts_full = planar_cut_local_dts(st, g, cut, model, cfl, mu)?;
    let dt_physical = planar_cut_global_dt(st, g, cut, model, cfl, mu)?;
    let refs = CutStepRefs {
        dt_face: dts_full.iter().copied().fold(0.0f64, f64::max),
        l_ref_x: g.faces_x[g.nx] - g.faces_x[0],
        l_ref_y: g.faces_y[g.ny] - g.faces_y[0],
    };
    if !refs.dt_face.is_finite() {
        return Err(Error::InvalidArgs);
    }

    // the window: the owned slab widened to the bounds the stencil and the
    // heun contamination depth demand, clipped to the domain.
    let (w0, w1) = window_bounds(cut, i0, i1);
    let gw = window_grid(g, w0, w1);
    let gc = window_geom(cut, w0, w1);
    let nw = w1 - w0;
    let mut sw = window_state(st, g.nx, g.ny, w0, w1);

    // slice the increments to the window. the values are the full-state
    // ones verbatim; only the layout changes.
    let mut dts_w = vec![0.0; nw * g.ny];
    for j in 0..g.ny {
        for iw in 0..nw {
            dts_w[j * nw + iw] = dts_full[j * g.nx + (w0 + iw)];
        }
    }

    // the boundary conditions: the window carries the case's real sides
    // only where the window itself touches the domain edge. an interior
    // window edge answers a transmissive ghost, whose value the halo
    // keeps away from the owned columns.
    let bw = if w0 == 0 {
        bc.west.clone()
    } else {
        Bc2d::Transmissive
    };
    let be = if w1 == g.nx {
        bc.east.clone()
    } else {
        Bc2d::Transmissive
    };
    let bwc = Boundaries2d {
        west: bw,
        east: be,
        south: bc.south.clone(),
        north: bc.north.clone(),
    };

    cut_heun_step_with(
        &mut sw, &gw, &gc, model, muscl, &bwc, nthreads, mu, &dts_w, &refs,
    )?;

    // extract the owned columns into the slab layout the gather expects.
    let nloc = nx_local * g.ny;
    let mut rho_l = vec![0.0f64; nloc];
    let mut mx_l = vec![0.0f64; nloc];
    let mut my_l = vec![0.0f64; nloc];
    let mut e_l = vec![0.0f64; nloc];
    for j in 0..g.ny {
        for io in 0..nx_local {
            let k_src = j * nw + (i0 - w0 + io);
            let k_dst = j * nx_local + io;
            rho_l[k_dst] = sw.rho[k_src];
            mx_l[k_dst] = sw.mx[k_src];
            my_l[k_dst] = sw.my[k_src];
            e_l[k_dst] = sw.e[k_src];
        }
    }

    // gather the owned columns to rank 0, rebuild the full state there,
    // and broadcast it so every rank re-windows from the same numbers.
    let mut gathered = vec![0.0f64; 4 * n_full];
    let mut ierr: i32 = 0;
    unsafe {
        nfor_mpi_gather(
            rho_l.as_ptr(),
            mx_l.as_ptr(),
            my_l.as_ptr(),
            e_l.as_ptr(),
            nloc as i32,
            g.nx as i32,
            g.ny as i32,
            gathered.as_mut_ptr(),
            &mut ierr,
        );
    }
    if ierr != 0 {
        return Err(Error::InvalidArgs);
    }
    if rank == 0 {
        unpack_gathered(st, g.nx, g.ny, &gathered);
    }
    mpi_bcast_state(st)?;
    Ok(dt_physical)
}
