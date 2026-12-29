//! the curvilinear body-fitted O-grid lane under an x-slab mpi
//! decomposition.
//!
//! # the scheme
//!
//! every rank holds the full replicated conserved state, exactly like
//! the [`crate::cutcell_planar_mpi`] planar lane: the march broadcasts
//! the merged state after every step, so each rank re-windows the next
//! step from identical numbers. the serial curvilinear kernel
//! ([`crate::curvilinear`]) is split into a full-state prepare phase
//! ([`crate::curvilinear::prepare_step`] — pre-step floor, primitive
//! conversion, closure, and the dt reductions) and a column-windowed
//! flux/update phase ([`crate::curvilinear::flux_update_range`]). the
//! serial march runs the window over `[0, nx)`; the mpi lane runs the
//! prepare on the full replicated state and the window over this rank's
//! owned slab. the per-cell arithmetic is therefore bit-identical to
//! the serial march by construction, not by a parallel reformulation of
//! it.
//!
//! # why no halo exchange is needed
//!
//! the curvilinear kernel is first-order in space (no MUSCL) and its
//! stencil reaches exactly one column: an x-face reads the cells either
//! side of it, a y-face reads the two cells of its own column, and the
//! update of a cell reads its own four faces. because every rank holds
//! the FULL state, the one-column reach of a seam face's neighbours is
//! already present locally — the replicated state IS the halo. the
//! boundary logic is index-based and global: the i=0 seam symmetry, the
//! i=nx outflow mirror, the j=0 wall and the j=ny freestream fire on
//! whichever rank owns the edge column, so a face at a slab boundary is
//! computed from the same cell values the serial march reads. the merge
//! therefore needs only the gather/bcast of the owned columns, never a
//! mid-step halo refresh.
//!
//! # the global scalars
//!
//! dt folds the full state (smax over every cell's wave speed, hmin over
//! every cell's face spacing) and the annular reference radius sc_r_ref
//! is the static max cell radius. all three are computed in prepare_step
//! on the full replicated state, so every rank passes the same numbers
//! the serial march passes, bit for bit — no allreduce is required
//! (the cutcell precedent: prepare on the full replicated state).
//!
//! # the closure
//!
//! the equilibrium-air and perfect-gas closures the kernel uses are pure
//! Rust ([`crate::eqair_cea`], [`crate::eqair`]): pressure, sound speed
//! and the face states are per-cell deterministic functions of the
//! replicated state, so a window evaluation and a full-state evaluation
//! agree exactly. no fortran closure table ships for this lane (unlike
//! the fortran-backed lanes), and the merge collectives move bytes only.
//!
//! # the merge
//!
//! each rank extracts its owned columns into the slab layout the
//! collector expects and ships them through [`nfor_mpi_gather`], which
//! rebuilds the full state on rank 0; [`crate::ffi_mpi::mpi_bcast_state`]
//! then hands every rank the same merged state for the next step's
//! windowing. both collectives move bytes, never arithmetic, so the
//! merge introduces no roundoff.
//!
//! # coverage
//!
//! the lane covers the inviscid perfect-gas and equilibrium-air forms on
//! any boundary-condition set the serial curvilinear march serves; both
//! reproduce the serial march bit for bit at every rank count (the cli
//! gate checks the byte identity of the field against the serial march
//! and against the committed `cases/curv-axi-twin` record). the species
//! closures (park5, combustion) are not served: the serial curvilinear
//! kernel rejects them before the march, and this lane inherits that
//! scope.

use crate::curvilinear::{flux_update_range, prepare_step, CurvGrid, Freestream};
use crate::error::Error;
use crate::ffi_mpi::{mpi_bcast_state, MpiSession};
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

/// one explicit euler step on the curvilinear grid over this rank's slab
/// of the replicated full state, merged across ranks, applied to `st` in
/// place. returns the physical dt the serial march would report for the
/// same state.
///
/// every rank ends holding the identical merged state, so the next
/// step's windowing, the stop decision and the residual measurement
/// agree across ranks by construction.
pub fn curv_step_merged(
    st: &mut ConservedState2d,
    g: &CurvGrid,
    model: ThermoModel,
    cfl: f64,
    freestream: Freestream,
) -> Result<f64, Error> {
    let n_full = g.nx * g.ny;
    if st.rho.len() != n_full
        || st.mx.len() != n_full
        || st.my.len() != n_full
        || st.e.len() != n_full
    {
        return Err(Error::InvalidArgs);
    }
    if cfl <= 0.0 {
        return Err(Error::InvalidArgs);
    }
    // the process-global session and this rank's slab. case_init is the
    // canonical x-slab decomposition; the collector's gather mirrors it
    // exactly.
    MpiSession::new()?;
    let (rank, i0, nx_local_i) = MpiSession::case_init(g.nx, g.ny)?;
    let (rank, i0, nx_local) = (rank as usize, i0 as usize, nx_local_i as usize);
    let i1 = i0 + nx_local;

    // the full-state prepare on the replicated state: the floor, the
    // primitives, the closure and the dt reductions all fold the full
    // state, so every rank holds bit-identical values and the same dt.
    let prep = prepare_step(st, g, model, cfl)?;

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
        return Ok(prep.dt);
    }

    // this rank's owned columns through the shared serial core. the
    // stencil's one-column reach reads the replicated neighbours that
    // are already in `st`, so the face fluxes match the serial march
    // exactly; only the updated columns are this rank's own.
    flux_update_range(st, g, &prep, model, freestream, i0, i1)?;

    // extract the owned columns into the slab layout the gather expects.
    let nloc = nx_local * g.ny;
    let mut rho_l = vec![0.0f64; nloc];
    let mut mx_l = vec![0.0f64; nloc];
    let mut my_l = vec![0.0f64; nloc];
    let mut e_l = vec![0.0f64; nloc];
    for j in 0..g.ny {
        for io in 0..nx_local {
            let k_src = j * g.nx + (i0 + io);
            let k_dst = j * nx_local + io;
            rho_l[k_dst] = st.rho[k_src];
            mx_l[k_dst] = st.mx[k_src];
            my_l[k_dst] = st.my[k_src];
            e_l[k_dst] = st.e[k_src];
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
    Ok(prep.dt)
}
