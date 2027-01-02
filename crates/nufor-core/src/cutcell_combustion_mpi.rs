//! the engine-cycle (axisymmetric combustion cut-cell) lane under an
//! x-slab mpi decomposition.
//!
//! # the scheme
//!
//! every rank holds the full conserved state and the full species
//! planes. one kernel call splits into a windowed head, a byte-only
//! merge, a replicated tail, a second windowed half, and a second merge:
//!
//! 1. HALF A (windowed): the flux sweep and the per-cell increments run
//!    on the rank's owned slab widened by a halo, through the SAME
//!    functions the serial kernel calls -- [`crate::axi::compute_axi_fluxes_with_refs`]
//!    and [`cut_cell_flow_increments`] -- on a window grid whose cells
//!    are COPIES of the parent's (same widths, same centers), sliced
//!    geometry and state. the per-cell arithmetic is therefore
//!    bit-identical to the serial kernel at the owned columns by
//!    construction, not by a parallel reformulation of it.
//! 2. MERGE 1: the owned increment strips ride [`gather_fields_mpi`],
//!    which rebuilds the full increment field on rank 0 in the
//!    row-major layout; [`mpi_bcast_field`] hands every rank the same
//!    merged bytes. no arithmetic rides the wire.
//! 3. FULL TAIL (replicated, zero communication): the state
//!    redistribution -- the ring-pooling whose reach measurement ruled
//!    out a fixed halo -- the positivity guard, the viscous wall and the
//!    scaffold restore all run on the merged FULL state through the
//!    serial stage functions verbatim ([`srd_redistribute`],
//!    [`positivity_guard`], [`restore_solid_scaffold`]). every rank
//!    executes identical arithmetic on identical numbers, so the states
//!    stay bit-identical across ranks by induction and the pooled
//!    neighborhoods need no containment: nothing communicates inside
//!    the walk.
//! 4. HALF B (windowed): the aperture-weighted species transport runs
//!    on the post-tail slices (the serial kernel orders the viscous
//!    stage BEFORE the composition transport, so the compositions HALF B
//!    slices are the ones the tail left) with the mass-flux sweeps HALF A
//!    retained, then the owned species strips merge the same way.
//! 5. MERGE 2: [`gather_fields_mpi`] + [`mpi_bcast_field`] again, the
//!    generic plane collectives. no new fortran.
//!
//! the rk2 wrapper mirrors the serial one exactly: two kernel calls on
//! clones, the element-wise average, the composition renormalization,
//! the post-step dt probe -- all full-state on every rank (identical by
//! induction). the chemistry substep is the single exception: at np>=2
//! it runs rank-local bands and merges bytes (candidate A), so the
//! merged composition stays bitwise identical across ranks. at np==1
//! the band partition is the whole field and the wire has nothing to
//! carry, so the substep routes through the serial threaded full pass
//! instead -- the same per-cell `advance_cell` dispatch, no collectives.
//!
//! # why the pooling needs no halo
//!
//! the diagnosis this lane replaces (engine-cut-mpi-diagnosis.md) held
//! that the burned-gas source pooling walks ring-by-ring with
//! data-dependent reach, so no fixed halo contains it against every
//! placement. the measurement
//! (crates/nufor-core/tests/engine_pool_reach.rs) shows the reach IS
//! placement-dependent -- between 1 and 9 cells across the committed
//! contour's column shifts, worst overshoot 8.9x the fluid volume the
//! walk consumes -- which is exactly why bounding it by a halo was never
//! the sound route. but the walk's MEMBERSHIP reads only the static
//! volume-fraction plane, and its consumed values are the merged
//! increments plus the replicated state: running it on the merged full
//! state (this lane) makes the reach irrelevant, because there is no
//! communication inside the walk to bound. prerequisite 1 falls by
//! replication, not by a wider halo.
//!
//! # why the window is big enough for the HEAD
//!
//! the head's couplings are bounded and constructive:
//!
//! 1. the muscl/hllc stencil reaches a few columns around a face; the
//!    #24 planar lane measured this exact machinery's contamination
//!    depth and set the halo floor at four columns.
//! 2. the closed-face installation is cell-owned: each descriptor writes
//!    ONE face slot of its own cell (`cf.col`, `cf.col+1`), so an owned
//!    cell's divergence reads faces i and i+1 whose descriptors come
//!    from cells i-1 .. i+1. a halo of two keeps every descriptor the
//!    owned divergences can read INSIDE the window, in the parent's
//!    scan order, so the installed fluxes are the serial ones.
//!
//! the engine halo is the #24 floor plus one column for that slot
//! margin: five. the parity gate is the ground truth; widening this
//! constant is the knob if a future geometry ever strains the margin.
//!
//! # what the window's edge answers
//!
//! a window edge that is not the domain edge installs a transmissive
//! ghost (the interior copies itself), the #24 arrangement: the seam's
//! reconstruction differs from the serial one WITHIN the halo, and the
//! halo width is what keeps that difference off the owned columns. the
//! case's real west/east sides ride only where the window itself touches
//! them. the characteristic boundary's reference lengths travel with the
//! step from the DOMAIN extent ([`crate::axi::compute_axi_fluxes_with_refs`]),
//! never off the windowed grid.
//!
//! # coverage
//!
//! the lane covers the axisymmetric combustion cut-cell class on the
//! li2004 nine-species mechanism the serial kernel serves (the serial
//! kernel hardcodes the flux closure's lane; this lane mirrors that
//! verbatim, parity being the contract). the species width is carried
//! generically, so a fifty-three-species field rides the same
//! collectives without a change here. the chemistry substep integrates
//! only each rank's own column band (candidate A of the engine-cut
//! design study); at np==1 the substep routes through the serial
//! threaded full pass instead, since the band would be the whole field
//! and the wire would carry nothing. its species planes ride the same
//! plane collectives, and its stiffness report reduces by max (exact,
//! order-free); every
//! other stage -- the dt probe and the stop decision included -- reads
//! the replicated full state, so they agree across ranks bit for bit
//! and every rank marches the same number of steps.

use crate::axi::SpeciesField;
use crate::combustion_closure as closure9;
use crate::combustion_march::CombustionState;
use crate::combustion_thermo as ct;
use crate::cutcell_axi_geom::AxiCutGeom;
use crate::cutcell_combustion::{
    closures, cut_cell_flow_increments, positivity_guard, restore_solid_scaffold, srd_redistribute,
    transport_species_apertures, Closure,
};
use crate::error::Error;
use crate::ffi_mpi::{gather_fields_mpi, mpi_bcast_field, MpiSession};
use crate::grid2d::Grid2d;
use crate::solver2d::{Bc2d, Boundaries2d};
use crate::state2d::{cons_to_prim2d, ConservedState2d};
use crate::thermo::ThermoModel;

/// the engine window's halo: the #24 planar floor (four columns, the
/// measured muscl/heun contamination depth plus one spare) plus one
/// column so every closed-face descriptor an owned divergence can read
/// sits inside the window (see the module comment).
const HALO_ENGINE: usize = 5;

/// slice the grid to a column window [w0, w1), copying the parent's exact
/// cell widths and centers (the #24 windower's shape: rebuilding the
/// window's coordinates with a fresh constructor would shift them by
/// rounding, and several stencils divide by those coordinates).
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
/// the parent's values verbatim. the closed-face descriptors are filtered
/// to the window's cells and remapped: the face-slot argument in the
/// module comment shows a halo of two keeps every descriptor the owned
/// divergences read inside the window, in the parent's order.
fn window_geom(cut: &AxiCutGeom, w0: usize, w1: usize) -> AxiCutGeom {
    let (nx, ny) = (cut.nx, cut.ny);
    let nw = w1 - w0;
    let n = nw * ny;
    let idx = |i: usize, j: usize| j * nx + i;
    let mut vol = vec![0.0; n];
    let mut eb_len = vec![0.0; n];
    let mut eb_area = vec![0.0; n];
    let mut eb_nx = vec![0.0; n];
    let mut eb_ny = vec![0.0; n];
    let mut eb_dist = vec![0.0; n];
    for j in 0..ny {
        for iw in 0..nw {
            let s = idx(w0 + iw, j);
            let d = j * nw + iw;
            vol[d] = cut.vol[s];
            eb_len[d] = cut.eb_len[s];
            eb_area[d] = cut.eb_area[s];
            eb_nx[d] = cut.eb_nx[s];
            eb_ny[d] = cut.eb_ny[s];
            eb_dist[d] = cut.eb_dist[s];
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
    // the closed faces: keep the window's own cells' descriptors, remapped
    // to the window's layout. the filter preserves the parent's scan
    // order, so each face slot receives its installations in the serial
    // order.
    let closed_face = cut
        .closed_face
        .iter()
        .filter(|cf| cf.col >= w0 && cf.col < w1)
        .map(|cf| crate::cutcell_axi_geom::ClosedFace {
            cell: cf.row * nw + (cf.col - w0),
            col: cf.col - w0,
            row: cf.row,
            side: cf.side,
            nx: cf.nx,
            ny: cf.ny,
            area: cf.area,
        })
        .collect();
    AxiCutGeom {
        nx: nw,
        ny,
        vol,
        ax,
        ay,
        eb_len,
        eb_area,
        eb_nx,
        eb_ny,
        eb_dist,
        closed_face,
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

/// slice one full-field plane to a column window.
fn window_plane(plane: &[f64], g_nx: usize, ny: usize, w0: usize, w1: usize) -> Vec<f64> {
    let nw = w1 - w0;
    let mut out = vec![0.0; nw * ny];
    for j in 0..ny {
        for iw in 0..nw {
            out[j * nw + iw] = plane[j * g_nx + (w0 + iw)];
        }
    }
    out
}

/// slice the closure's planes to a column window. the closures are
/// cell-local, so the window's values are the full field's verbatim.
fn window_closure(clo: &Closure, g_nx: usize, ny: usize, w0: usize, w1: usize) -> Closure {
    Closure {
        p: window_plane(&clo.p, g_nx, ny, w0, w1),
        a: window_plane(&clo.a, g_nx, ny, w0, w1),
        e_int: window_plane(&clo.e_int, g_nx, ny, w0, w1),
        e_floor: window_plane(&clo.e_floor, g_nx, ny, w0, w1),
    }
}

/// slice the composition to a column window, carrying the mechanism and
/// the injection fill verbatim (both are case-uniform, not per-cell).
fn window_species(
    sp: &CombustionState,
    g_nx: usize,
    ny: usize,
    w0: usize,
    w1: usize,
) -> CombustionState {
    CombustionState {
        y: sp
            .y
            .iter()
            .map(|row| window_plane(row, g_nx, ny, w0, w1))
            .collect(),
        lane: sp.lane,
        fill: sp.fill.clone(),
    }
}

/// one windowed engine kernel call: the split-merge step described in the
/// module comment, applied to `state`/`species` in place. every rank ends
/// holding the identical merged state and composition, so the next step's
/// windowing, the stop decision and the residual measurement agree across
/// ranks by construction.
///
/// the returned residual is the state-redistribution landing residual the
/// serial kernel reports; the windowed species-transport residual is
/// rank-local (its window edge sees the transmissive seam) and EXCLUDED,
/// mirroring what the consumers do with the serial tuple: the rk2 wrapper
/// discards it and the march measures its own residual on the state.
#[allow(clippy::too_many_arguments)]
fn engine_kernel_merged(
    state: &mut ConservedState2d,
    species: &mut CombustionState,
    g: &Grid2d,
    cut: &AxiCutGeom,
    cfl: f64,
    muscl: bool,
    bc: &Boundaries2d,
    nthreads: usize,
    wall: Option<&dyn Fn(f64, f64) -> f64>,
    wall_temperature: f64,
    wall_emissivity: f64,
    wall_film_coefficient: f64,
    viscosity_scale: f64,
) -> Result<(f64, f64), Error> {
    let (nx, ny) = (g.nx, g.ny);
    let n_full = nx * ny;
    if cut.nx != nx || cut.ny != ny || cut.vol.len() != n_full {
        return Err(Error::InvalidArgs);
    }
    if state.rho.len() != n_full {
        return Err(Error::InvalidArgs);
    }
    if cfl <= 0.0 {
        return Err(Error::InvalidArgs);
    }
    // the process-global session and this rank's slab. case_init is the
    // canonical decomposition; the collector mirrors it exactly.
    MpiSession::new()?;
    let (rank, i0_i, nx_local_i) = MpiSession::case_init(nx, ny)?;
    let (i0, nx_local) = (i0_i as usize, nx_local_i as usize);
    let _ = rank;

    // ---- the entry scalars, on the FULL replicated state -------------
    // these read only cell-local quantities over the full field, so every
    // rank computes the serial kernel's numbers bit for bit.
    let clo = closures(state, species, n_full)?;
    let (u, v, _et) = cons_to_prim2d(&state.rho, &state.mx, &state.my, &state.e)?;
    let mut smax = 0.0f64;
    for k in 0..n_full {
        if cut.vol[k] <= 0.0 {
            continue;
        }
        smax = smax.max(u[k].abs().max(v[k].abs()) + clo.a[k]);
    }
    // the timestep respects the SMALLEST cut cell, the serial kernel's
    // own bound (a sliver's update is amplified by 1/beta).
    let mut beta_min = 1.0f64;
    for &vol in &cut.vol {
        if vol > 0.0 && vol < beta_min {
            beta_min = vol;
        }
    }
    let dt = cfl * g.dx.min(g.dy) * beta_min / smax.max(1.0e-12);

    // ---- HALF A: the windowed flux sweep and increments --------------
    let (iw0, iw1) = window_bounds(i0, nx_local, nx, HALO_ENGINE);
    let gw = window_grid(g, iw0, iw1);
    let gc = window_geom(cut, iw0, iw1);
    let nw = iw1 - iw0;
    let sw = window_state(state, nx, ny, iw0, iw1);
    let clo_w = window_closure(&clo, nx, ny, iw0, iw1);
    let u_w = window_plane(&u, nx, ny, iw0, iw1);
    let v_w = window_plane(&v, nx, ny, iw0, iw1);
    let sp_w = window_species(species, nx, ny, iw0, iw1);

    // the boundary conditions: the window carries the case's real sides
    // only where the window itself touches the domain edge. an interior
    // window edge answers a transmissive ghost, whose value the halo
    // keeps away from the owned columns (the #24 arrangement).
    let bw = if iw0 == 0 {
        bc.west.clone()
    } else {
        Bc2d::Transmissive
    };
    let be = if iw1 == nx {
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

    // the flux closure's lane: the serial kernel hardcodes it, and this
    // lane mirrors that verbatim -- parity is the contract.
    let model = ThermoModel::Combustion {
        gamma_shaping: 1.2,
        lane: crate::chem_lane::ChemLane::Li2004,
    };
    // the characteristic ghosts relax over the DOMAIN's extent exactly as
    // the serial march passes, not the window's (the reason the _with_refs
    // entry point exists).
    let l_ref_x = g.faces_x[nx] - g.faces_x[0];
    let l_ref_y = g.faces_y[ny] - g.faces_y[0];
    let (fx_w, fy_w) = crate::axi::compute_axi_fluxes_with_refs(
        model,
        &sw,
        &gw,
        muscl,
        &bwc,
        &clo_w.p,
        &clo_w.e_int,
        Some(SpeciesField::Combustion9(&sp_w)),
        nthreads,
        None,
        dt,
        l_ref_x,
        l_ref_y,
    )?;

    // the entry snapshot, taken where the serial kernel takes it: after
    // the flux solve, before any stage mutates the state. full field, so
    // the scaffold restore below restores the same cells everywhere.
    let entry_rho = state.rho.clone();
    let entry_e = state.e.clone();

    // the increments: the SAME shared function the serial kernel calls,
    // on the window's own numbers.
    let (drho_w, dmx_w, dmy_w, de_w) =
        cut_cell_flow_increments(&sw, &u_w, &v_w, &clo_w, &sp_w, &fx_w, &fy_w, &gc, &gw, dt);

    // ---- MERGE 1: the owned increments to rank 0, then to every rank --
    let nloc = nx_local * ny;
    let mut inc_l = vec![0.0f64; 4 * nloc];
    if nx_local > 0 {
        for j in 0..ny {
            for io in 0..nx_local {
                let k_src = j * nw + (i0 - iw0 + io);
                let k_dst = j * nx_local + io;
                inc_l[k_dst] = drho_w[k_src];
                inc_l[nloc + k_dst] = dmx_w[k_src];
                inc_l[2 * nloc + k_dst] = dmy_w[k_src];
                inc_l[3 * nloc + k_dst] = de_w[k_src];
            }
        }
    }
    // the collector's four planes ARE the four increment components: the
    // gather rebuilds each as a full row-major field on rank 0 (plane
    // f at [f*n_full + k]), and the broadcast hands every rank the same
    // bytes. a zero-width slab still participates with a live dummy
    // pointer so the world's collective count matches.
    let dummy = [0.0f64; 1];
    let src: &[f64] = if nx_local > 0 { &inc_l } else { &dummy };
    let mut merged = gather_fields_mpi(src, 4, nloc, nx, ny)?;
    mpi_bcast_field(&mut merged)?;
    let (drho_f, dmx_f, dmy_f, de_f) = (
        &merged[..n_full],
        &merged[n_full..2 * n_full],
        &merged[2 * n_full..3 * n_full],
        &merged[3 * n_full..],
    );

    // ---- FULL TAIL: replicated, zero communication -------------------
    // the state redistribution (the ring-pooling whose reach measurement
    // ruled out a fixed halo) runs on the merged full state: every rank
    // executes the identical walk on the identical numbers.
    let srd_resid = srd_redistribute(state, drho_f, dmx_f, dmy_f, de_f, cut, g);
    positivity_guard(state, species, &clo, cut);
    // the viscous wall, when the case asked for a body: face-adjacent and
    // cell-local given the merged state, so the replicated tail stays
    // identical across ranks. the serial kernel runs it BEFORE the
    // composition transport, and this lane keeps that order.
    if let Some(dist) = wall {
        let tr = crate::cutcell_viscous::transport_props(state, species, g, viscosity_scale)?;
        crate::cutcell_viscous::add_cut_combustion_viscous(
            state,
            species,
            g,
            cut,
            &tr,
            dt,
            wall_temperature,
            wall_emissivity,
            wall_film_coefficient,
            dist,
        )?;
    }

    // ---- HALF B: the windowed species transport ----------------------
    // the serial kernel transports the composition AFTER the viscous
    // stage, on the post-tail densities and compositions, riding the
    // immutable face mass fluxes HALF A built. the window slices the
    // POST-tail state, so the owned columns see the serial numbers.
    let fx_mass: Vec<Vec<f64>> = fx_w.iter().map(|s| s.mass.clone()).collect();
    let fy_mass: Vec<Vec<f64>> = fy_w.iter().map(|s| s.mass.clone()).collect();
    let rho_w = window_plane(&state.rho, nx, ny, iw0, iw1);
    let mut sp_y_w = window_species(species, nx, ny, iw0, iw1);
    transport_species_apertures(&mut sp_y_w.y, &rho_w, dt, &gw, &fx_mass, &fy_mass, &gc);
    for k in 0..nw * ny {
        sp_y_w.renorm(k);
    }

    // ---- MERGE 2: the owned species planes, the generic collectives --
    let ns = sp_y_w.y.len();
    let mut sp_l = vec![0.0f64; ns * nloc];
    if nx_local > 0 {
        for s in 0..ns {
            for j in 0..ny {
                for io in 0..nx_local {
                    let k_src = j * nw + (i0 - iw0 + io);
                    sp_l[s * nloc + j * nx_local + io] = sp_y_w.y[s][k_src];
                }
            }
        }
    }
    let src_sp: &[f64] = if nx_local > 0 { &sp_l } else { &dummy };
    let mut sp_g = gather_fields_mpi(src_sp, ns, nloc, nx, ny)?;
    mpi_bcast_field(&mut sp_g)?;
    for s in 0..ns {
        for k in 0..n_full {
            species.y[s][k] = sp_g[s * n_full + k];
        }
    }

    // ---- the scaffold restore, last as the serial kernel runs it ------
    restore_solid_scaffold(state, &entry_rho, &entry_e, g, wall);
    Ok((dt, srd_resid))
}

/// the column extent [w0, w1) of this rank's compute window: its owned
/// slab widened by `halo` on both sides, clamped to the domain. exposed
/// so the margin test below exercises real arithmetic rather than a
/// bare constant comparison.
fn window_bounds(i0: usize, nx_local: usize, nx: usize, halo: usize) -> (usize, usize) {
    let w0 = i0.saturating_sub(halo);
    let w1 = (i0 + nx_local + halo).min(nx);
    (w0, w1)
}

/// the cut-cell axisymmetric combustion march under mpi: the serial rk2
/// wrapper's shape (two kernel calls on clones, the average, the
/// renormalization, the post-step dt probe, the chemistry), with each
/// kernel call riding the split-merge lane above.
#[allow(clippy::too_many_arguments)]
pub fn engine_cut_step_merged_rk2(
    state: &mut ConservedState2d,
    species: &mut CombustionState,
    g: &Grid2d,
    cut: &AxiCutGeom,
    cfl: f64,
    muscl: bool,
    bc: &Boundaries2d,
    nthreads: usize,
    wall: Option<&dyn Fn(f64, f64) -> f64>,
    wall_temperature: f64,
    wall_emissivity: f64,
    wall_film_coefficient: f64,
    viscosity_scale: f64,
    react: bool,
) -> Result<(f64, f64), Error> {
    let mut s1 = state.clone();
    let mut y1 = species.clone();
    engine_kernel_merged(
        &mut s1,
        &mut y1,
        g,
        cut,
        cfl,
        muscl,
        bc,
        nthreads,
        wall,
        wall_temperature,
        wall_emissivity,
        wall_film_coefficient,
        viscosity_scale,
    )?;
    engine_kernel_merged(
        &mut s1,
        &mut y1,
        g,
        cut,
        cfl,
        muscl,
        bc,
        nthreads,
        wall,
        wall_temperature,
        wall_emissivity,
        wall_film_coefficient,
        viscosity_scale,
    )?;
    let n = g.nx * g.ny;
    for k in 0..n {
        state.rho[k] = 0.5 * state.rho[k] + 0.5 * s1.rho[k];
        state.mx[k] = 0.5 * state.mx[k] + 0.5 * s1.mx[k];
        state.my[k] = 0.5 * state.my[k] + 0.5 * s1.my[k];
        state.e[k] = 0.5 * state.e[k] + 0.5 * s1.e[k];
    }
    for s in 0..ct::NS {
        for k in 0..n {
            species.y[s][k] = 0.5 * species.y[s][k] + 0.5 * y1.y[s][k];
        }
    }
    for k in 0..n {
        species.renorm(k);
    }
    // the chemistry's dt comes from the post-step state, the same probe
    // the serial wrapper runs -- full-state, so identical across ranks.
    let (dt, _) = {
        let (u, v, et) = cons_to_prim2d(&state.rho, &state.mx, &state.my, &state.e)?;
        let mut smax = 0.0f64;
        for k in 0..n {
            let e_int = et[k] - 0.5 * (u[k] * u[k] + v[k] * v[k]);
            let mut y_cell = [0.0f64; ct::NS];
            #[allow(clippy::needless_range_loop)]
            for s in 0..ct::NS {
                y_cell[s] = species.y[s][k];
            }
            let a = closure9::sound_speed_at(state.rho[k], e_int, &y_cell);
            smax = smax.max(u[k].abs().max(v[k].abs()) + a);
        }
        (cfl * g.dx.min(g.dy) / smax.max(1.0e-12), 0.0)
    };
    let mut oversub = 0.0f64;
    if react {
        // candidate A at np>=2: each rank integrates only its own
        // column band, the merged species planes ride the byte-only
        // collectives, and the oversub reduces by MAX (exact,
        // order-free) -- see the helper's comment. at np==1 the band
        // would be the whole field and the wire nothing, so the np==1
        // path routes through the serial threaded full pass instead,
        // the same per-cell `advance_cell` dispatch the serial twin
        // calls. the serial twin's full-pass substep is untouched;
        // this call site is the ONLY consumer change.
        if mpi_world_size() == 1 {
            oversub = crate::combustion_march::chemistry_substep9(state, species, g, dt, nthreads)?;
        } else {
            oversub = chemistry_band_merge(state, species, g, dt)?;
        }
    }
    Ok((dt, oversub))
}

/// the world size as the launcher stamps it: a plain launch is one rank,
/// `mpirun -np 1` is one rank, and anything else keeps the band path. the
/// launcher env is the same source `mpi_launched` trusts, read without
/// initializing mpi. the full-pass path stays byte-identical even if this
/// misreads the rank count (every rank owns the replicated full state), so
/// a miss costs redundant work, never correctness.
fn mpi_world_size() -> usize {
    std::env::var("OMPI_COMM_WORLD_SIZE")
        .ok()
        .and_then(|v| v.parse().ok())
        .or_else(|| std::env::var("PMI_SIZE").ok().and_then(|v| v.parse().ok()))
        .unwrap_or(1)
}

/// the rank-local chemistry band step under mpi (candidate A): integrate
/// the mechanism for THIS rank's owned columns through
/// [`crate::combustion_march::chemistry_substep9_band`] -- the same
/// advance_cell dispatch the full pass uses, zero reorder of
/// floating-point ops -- then hand the ranked local species planes to
/// the EXISTING byte-only collectives: [`gather_fields_mpi`] rebuilds
/// each plane full-field on rank 0 in the same row-major layout MERGE 1
/// and MERGE 2 use, and [`mpi_bcast_field`] gives every rank the same
/// bytes. each rank's slot receives its own band's values, so the merged
/// composition is exactly the full-pass composition by per-cell purity
/// (the band partition changes only WHICH rank evaluates a cell).
///
/// the stiffness report rides one extra gathered plane holding this
/// rank's per-band maximum; the global reduce is the plain f64 max over
/// the merged plane. max is exact and order-free in f64, so the
/// reduction carries no wire arithmetic and never becomes a sum (a sum
/// would be order-dependent -- the design study names this trap; a
/// future consumer must keep the packed-max shape).
fn chemistry_band_merge(
    state: &ConservedState2d,
    species: &mut CombustionState,
    g: &Grid2d,
    dt: f64,
) -> Result<f64, Error> {
    let (nx, ny) = (g.nx, g.ny);
    let n_full = nx * ny;
    // the canonical x-slab decomposition: case_init is the same source
    // of (i0, nx_local) the kernel call above used, so the chemistry
    // bands tile the field EXACTLY as the gather/bcast planes do.
    MpiSession::new()?;
    let (_, i0_i, nx_local_i) = MpiSession::case_init(nx, ny)?;
    let (i0, nx_local) = (i0_i as usize, nx_local_i as usize);
    let cells = crate::combustion_march::chem_band_indices(nx, ny, i0, nx_local);
    let local_worst =
        crate::combustion_march::chemistry_substep9_band(state, species, g, dt, &cells)?;
    // pack: the species planes in the MERGE 2 local layout plus one
    // oversub plane carrying the rank's local maximum, repeated over the
    // band's slots. a zero-width slab still participates with a live
    // dummy pointer so the world's collective count matches (the MERGE 1
    // pattern verbatim).
    let ns = species.y.len();
    let nloc = nx_local * ny;
    let nf = ns + 1;
    let mut buf = vec![0.0f64; nf * nloc];
    for s in 0..ns {
        for j in 0..ny {
            for io in 0..nx_local {
                buf[s * nloc + j * nx_local + io] = species.y[s][j * nx + i0 + io];
            }
        }
    }
    for v in buf[ns * nloc..].iter_mut() {
        *v = local_worst;
    }
    let dummy = [0.0f64; 1];
    let src: &[f64] = if nx_local > 0 { &buf } else { &dummy };
    let mut merged = gather_fields_mpi(src, nf, nloc, nx, ny)?;
    mpi_bcast_field(&mut merged)?;
    // unpack the WHOLE field back, the MERGE 2 shape verbatim: every
    // column's post-chemistry bytes came from its owning rank through
    // the broadcast, and the state is replicated, so every rank must
    // land on the same full composition -- not just its own columns.
    for s in 0..ns {
        for k in 0..n_full {
            species.y[s][k] = merged[s * n_full + k];
        }
    }
    // the global stiffness report: the max over the merged plane, exact
    // and order-free. empty slots (zero-width slabs, none in this
    // geometry) hold 0.0, which no positive violation can outrank.
    let mut global = 0.0f64;
    for &v in &merged[ns * n_full..] {
        global = global.max(v);
    }
    Ok(global)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// the window slicers must copy the parent's values verbatim: the
    /// parity argument rests on the window's numbers BEING the parent's
    /// numbers, not a recomputation of them.
    #[test]
    fn the_window_slices_copy_the_parent_verbatim() {
        let g = crate::grid2d::grid2d(12, 6, 0.0, 0.6, 0.0, 0.3).expect("the grid");
        let cut = AxiCutGeom::from_sdf(&|x: f64, y: f64| x - 0.25 + 0.1 * y, &g);
        let st = ConservedState2d {
            rho: (0..72).map(|k| 1.0 + k as f64).collect(),
            mx: (0..72).map(|k| 0.1 * k as f64).collect(),
            my: (0..72).map(|k| -0.2 * k as f64).collect(),
            e: (0..72).map(|k| 100.0 + k as f64).collect(),
        };
        let sp = CombustionState::stoich_h2o2(72);

        let (w0, w1) = (3usize, 9usize);
        let gw = window_grid(&g, w0, w1);
        assert_eq!(gw.nx, 6);
        for iw in 0..gw.nx {
            for j in 0..g.ny {
                assert_eq!(
                    gw.centers_x[j * gw.nx + iw],
                    g.centers_x[j * g.nx + (w0 + iw)]
                );
                assert_eq!(
                    gw.centers_y[j * gw.nx + iw],
                    g.centers_y[j * g.nx + (w0 + iw)]
                );
            }
        }
        assert_eq!(gw.faces_x[0], g.faces_x[w0]);
        assert_eq!(gw.faces_x[gw.nx], g.faces_x[w1]);

        let gc = window_geom(&cut, w0, w1);
        assert_eq!(gc.nx, 6);
        for iw in 0..gc.nx {
            for j in 0..g.ny {
                assert_eq!(gc.vol[j * gc.nx + iw], cut.vol[j * g.nx + (w0 + iw)]);
                assert_eq!(gc.ax_at(iw + 1, j), cut.ax_at(w0 + iw + 1, j));
                assert_eq!(gc.ay_at(j, iw), cut.ay_at(j, w0 + iw));
            }
        }
        // the closed-face remap: every kept descriptor's cell is the
        // parent's cell shifted by w0, in the parent's order.
        let expected: Vec<usize> = cut
            .closed_face
            .iter()
            .filter(|cf| cf.col >= w0 && cf.col < w1)
            .map(|cf| cf.row * gc.nx + (cf.col - w0))
            .collect();
        let got: Vec<usize> = gc.closed_face.iter().map(|cf| cf.cell).collect();
        assert_eq!(got, expected);

        let sw = window_state(&st, g.nx, g.ny, w0, w1);
        for j in 0..g.ny {
            for iw in 0..gc.nx {
                assert_eq!(sw.rho[j * gc.nx + iw], st.rho[j * g.nx + (w0 + iw)]);
                assert_eq!(sw.e[j * gc.nx + iw], st.e[j * g.nx + (w0 + iw)]);
            }
        }
        let sp_w = window_species(&sp, g.nx, g.ny, w0, w1);
        assert_eq!(sp_w.y.len(), sp.y.len());
        assert_eq!(sp_w.fill, sp.fill);
        for s in 0..sp.y.len() {
            for j in 0..g.ny {
                for iw in 0..gc.nx {
                    assert_eq!(sp_w.y[s][j * gc.nx + iw], sp.y[s][j * g.nx + (w0 + iw)]);
                }
            }
        }
        let clo = closures(&st, &sp, 72).expect("the closures");
        let clo_w = window_closure(&clo, g.nx, g.ny, w0, w1);
        for iw in 0..gc.nx {
            for j in 0..g.ny {
                assert_eq!(clo_w.p[j * gc.nx + iw], clo.p[j * g.nx + (w0 + iw)]);
                assert_eq!(
                    clo_w.e_floor[j * gc.nx + iw],
                    clo.e_floor[j * g.nx + (w0 + iw)]
                );
            }
        }
    }

    /// the window bounds clamp at the domain and widen symmetrically:
    /// the margin test with real placements, not a constant -- every owned
    /// column stays inside its rank's window, and no window escapes the grid.
    #[test]
    fn the_window_bounds_clamp_at_the_domain_and_keep_the_owned_columns_in() {
        let nx = 110usize;
        // a plausible four-rank split of the committed geometry (base 27,
        // remainder spread over the first three ranks), then edge splits.
        let splits: &[(usize, usize)] = &[
            (0, 28),
            (28, 28),
            (56, 27),
            (83, 27),
            (0, 110),
            (109, 1),
            (0, 1),
            (55, 0),
        ];
        for &(i0, nxl) in splits {
            assert!(i0 + nxl <= nx, "bad test split");
            let (w0, w1) = window_bounds(i0, nxl, nx, HALO_ENGINE);
            assert!(w0 < w1 || nxl == 0, "degenerate window");
            assert!(
                w0 <= i0 && w1 >= (i0 + nxl).min(nx),
                "window escaped the slab"
            );
            // w0 cannot go negative: usize saturates by construction, so
            // the upper bound is the only grid escape worth checking.
            assert!(w1 <= nx, "window out of grid");
            if nxl > 0 && i0 > 0 && i0 + nxl < nx {
                // an interior slab gets the full halo on both sides
                assert_eq!((w0, w1), (i0 - HALO_ENGINE, i0 + nxl + HALO_ENGINE));
            }
        }
        // the halo itself: the #24 planar floor of four PLUS the closed-face
        // slot column an owned east divergence reads from its neighbour.
        // checked as arithmetic so a regression fails loudly here.
        assert_eq!(HALO_ENGINE.checked_sub(4), Some(1));
    }
}
