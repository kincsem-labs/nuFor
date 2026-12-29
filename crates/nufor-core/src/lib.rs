//! rust boundary over the fortran numerical library: marshals arguments, checks the boundary, and maps error codes.
//!
//! the crate is split into focused modules: error, ffi, shared slice checks, and one
//! module per numerical area (grid, state conversion, eos, hll flux, cfl, and the solver).

use std::ffi::c_char;
use std::os::raw::c_int;

pub mod amr2d;
pub mod amr2d_march;
mod axi;
mod axi_park5;
mod blasius;
mod body;
pub mod body_force;
pub mod catalytic;
mod cfl;
mod characteristic;
pub mod chem_closure;
pub mod chem_convert;
pub mod chem_kernel;
pub mod chem_lane;
pub mod chem_react;
pub mod chem_scheme;
pub mod chem_select;
pub mod chem_spatial;
#[cfg(test)]
mod closure_tests;
pub mod combustion;
pub mod combustion_cea_gates;
pub mod combustion_closure;
pub mod combustion_march;
pub mod combustion_thermo;
pub mod combustion_transport;
pub mod combustion_viscous;
pub mod combustion_viscous_axi;
pub mod conjugate_wall;
pub mod continuum_probe;
pub mod convergence;
pub mod curvilinear;
pub mod curvilinear_mpi;
mod cutcell;
pub mod cutcell_axi_geom;
pub mod cutcell_combustion;
pub mod cutcell_combustion_mpi;
mod cutcell_march;
pub mod cutcell_planar_force;
pub mod cutcell_planar_geom;
pub mod cutcell_planar_interior_viscous;
pub mod cutcell_planar_march;
pub mod cutcell_planar_mpi;
pub mod cutcell_planar_viscous;
pub mod cutcell_viscous;
mod eos;
pub mod eos2d;
mod eos3d;
mod eqair;
pub mod eqair_cea;
mod error;
mod exact;
pub mod fay_riddell;
pub mod feed_system;
mod ffi;
pub mod ffi_mpi;
mod ffi_park5;
pub mod film_cooling;
mod flux;
pub mod gri30;
pub mod gri30_eq_fixture;
pub mod gri30_equilibrium;
pub mod gri30_fixture;
pub mod gri30_generated;
pub mod gri30_kinetics;
pub mod gri30_mechanism;
pub mod gri30_netrate_fixture;
pub mod gri30_reactor;
pub mod gri30_reversible;
pub mod gri30_thermo;
pub mod gri30_transport_generated;
mod grid;
pub mod grid2d;
mod grid3d;
mod h5;
pub mod hbox_redist;
mod hllc2d;
mod hllc3d;
mod output;
pub mod par_slabs;
pub mod park;
pub mod park2t;
pub mod park5_fortran;
pub mod partition;
mod probe;
mod rectilinear;
mod render2d;
mod restart;
mod sa;
pub mod settle;
mod solver;
mod solver2d;
mod solver3d;
mod solver_u;
pub mod species;
pub mod species_chem;
pub mod species_closure;
pub mod species_fortran;
pub mod species_march;
pub mod species_props;
pub mod species_transport;
pub mod species_viscous;
mod spherecone;
pub mod sponge;
pub mod spray;
mod state;
pub mod state2d;
mod state3d;
mod thermo;
pub mod transport_general;
pub mod troe;
mod turb2d;
mod ugrid;
pub mod uplus_metric;
mod util;
mod vectorize;
mod viscous2d;
mod viscous2d_par;
mod viscous3d;
pub mod viscous_u;
mod wall_dist;
pub mod wall_flux;
pub mod wide_combustion;

pub use axi::{
    advance2d_axi, advance2d_axi_lts, advance2d_axi_rk2, advance2d_model,
    advance2d_model_capped_dts_for_test, advance2d_model_rk2, advance2d_model_visc_lts,
    advance2d_model_visc_lts_heun, advance2d_model_visc_rk2, advance2d_sa_model_rk2,
    face_flow_area, injector_mass_flow, internal_energy_floor, model_local_dts, reservoir_eqair_at,
    reservoir_real_gas, reservoir_real_gas_at,
};
pub use blasius::{BlasiusProfile, BlasiusTable, CF_CONST};
pub use body::{
    apply_solid, apply_solid_combustion, apply_solid_fn, apply_solid_ref, body_cache, solid_mask,
    BodyCache, SolidBody, SolidPolygon, SolidShape,
};
pub use cfl::{cfl_dt, CflStep};
pub use characteristic::{take_diagnostics, BoundaryDiagnostics};
pub use cutcell::{cut_fractions, cut_fractions_corner, CutFractions};
pub use cutcell_march::{advance2d_axi_cut, redistribute_weight, CutField, SMALL_CELL_EPS};
pub use eos::{eos_mach, eos_pressure, eos_sound_speed, eos_temperature};
pub use eos2d::{eos_mach2d, eos_pressure2d, eos_sound_speed2d};
pub use eos3d::{eos_mach3d, eos_pressure3d, eos_sound_speed3d};
pub use eqair::{
    energy_from_pressure as eqair_energy, pressure_from_energy as eqair_pressure,
    sound_speed_from_energy as eqair_sound,
};
pub use error::Error;
pub use exact::{riemann, ExactSolution, PrimState};
pub use flux::{hll_flux, HllFlux};
pub use grid::{grid1d, Grid1d};
pub use grid2d::{grid2d, Grid2d};
pub use grid3d::{grid3d, Bounds3d, Grid3d};
pub use h5::{read_h5, write_h5};
pub use hllc2d::{hllc_flux, FacePrim, Flux4};
pub use hllc3d::{hllc_flux3, FacePrim3, Flux5};
pub use output::{
    write_csv, write_vtk, write_vtk2d, write_vtk2d_combustion, write_vtk2d_model,
    write_vtk2d_park5, write_vtk3d, write_vtk_curv, OutputState,
};
pub use probe::probe_line;
pub use rectilinear::{
    channel_grid2d, midplane_grid2d, rectilinear_grid2d, rectilinear_grid3d, stretched_grid2d,
    Clustering,
};
pub use render2d::{colormap, render_line1d, render_png, render_png_gray, render_png_rect};
pub use restart::{
    mesh_matches, read_restart, read_restart2d, read_restart2d_species, write_restart,
    write_restart2d, write_restart2d_aux, write_restart2d_species, Restart2dMeta, RestartData,
    RestartData2d, RESTART_VERSION,
};
pub use sa::{
    chi, eddy_viscosity, fv1, fv2, fw, g_func, r_func, source, stilde, C_B1, C_B2, C_V1, C_W1,
    C_W2, C_W3, KAPPA, SIGMA,
};
pub use solver::{
    advance, check_physical, euler_solve, Boundary, ConservedState, EulerConfig, EulerLog,
    EulerResult, PhysicalCheck, TerminationReason,
};

/// the characteristic outflow ghost, exposed so a test can check the
/// algebra without marching a field.
///
/// `normal_sign` is the outward normal's sign along the normal velocity
/// component: -1 for the west and south faces, +1 for the east and north
/// faces.
pub fn characteristic_ghost_for_test(
    interior: Prim2d,
    normal_var: usize,
    normal_sign: f64,
    p_back: f64,
    sigma: f64,
    l_ref: f64,
    dt: f64,
) -> Prim2d {
    crate::characteristic::outflow_ghost(
        interior,
        normal_var,
        normal_sign,
        p_back,
        sigma,
        l_ref,
        dt,
    )
}

pub use characteristic::InflowFace;

/// the characteristic inflow ghost, exposed so a test can check the
/// algebra without marching a field.
///
/// `normal_sign` is the outward normal's sign along the normal velocity
/// component: -1 for the west and south faces, +1 for the east and north
/// faces.
pub fn characteristic_inflow_ghost_for_test(
    interior: Prim2d,
    face: crate::characteristic::InflowFace,
    l_ref: f64,
    dt: f64,
) -> Prim2d {
    crate::characteristic::inflow_ghost(interior, &face, l_ref, dt)
}
pub use solver2d::{
    advance2d, advance2d_capped_par, advance2d_par, advance2d_rk2, Bc2d, Boundaries2d,
    InflowProfile, Prim2d, TimeControl,
};
pub use solver3d::{advance3d, advance3d_rk2};
pub use solver_u::{advance_ugrid, advance_ugrid_recon};
pub use spherecone::{SphereCone, SphereConeSdf};
pub use sponge::{Sponge, SpongeSide, SpongeTarget};
pub use state::{cons_to_prim, prim_to_cons};

pub use state2d::{
    check_physical2d, cons_to_prim2d, prim_to_cons2d, state_change2d, ConservedState2d,
    PhysicalCheck2d,
};
pub use state3d::{cons_to_prim3d, prim_to_cons3d, state_change3d, ConservedState3d};
pub use thermo::{
    model_from_config, pressure as thermo_pressure, sound_speed as thermo_sound,
    temperature as thermo_temperature, ThermoModel,
};
pub use turb2d::{advance_turb, parse_production_filter, ProductionFilter, SaParams, TurbState};
pub use ugrid::{MeshDiagnostics, Ugrid};
pub use vectorize::{apply_divergence, simd_capability};
pub use viscous2d::{
    add_viscous, add_viscous_bc, add_viscous_cells, add_viscous_cells_mu, advance2d_sa_lts,
    advance2d_sa_rk2, advance2d_visc_rk2, local_dts, sa_dt_cap, sutherland_mu, TurbCtx, ViscParams,
};
pub use viscous2d_par::{
    add_viscous_cells_par, advance2d_sa_rk2_par, advance2d_visc_rk2_par, advance_turb_par,
    StepConfig,
};
pub use viscous3d::{add_viscous3d, advance3d_visc_rk2, ViscParams3d, Walls3d};
pub use wall_dist::wall_distance2d;

use error::{codes, from_code};

/// version string reported by the fortran kernel library.
pub fn version() -> String {
    let mut buf = [0 as c_char; 64];
    let mut err: c_int = 0;
    // SAFETY: buf is a writable 64-byte buffer; the kernel writes at most its length.
    unsafe {
        ffi::nfor_version(buf.as_mut_ptr(), buf.len() as c_int, &mut err);
    }
    debug_assert_eq!(err, codes::OK, "nfor_version failed");
    let bytes: Vec<u8> = buf
        .iter()
        .map(|&c| c as u8)
        .take_while(|&b| b != 0)
        .collect();
    String::from_utf8_lossy(&bytes).into_owned()
}

/// y = alpha*x + y elementwise (BLAS-like saxpy) over equal-length slices.
pub fn saxpy(alpha: f64, x: &[f64], y: &mut [f64]) -> Result<(), Error> {
    if x.len() != y.len() || x.len() > c_int::MAX as usize {
        return Err(Error::InvalidArgs);
    }
    if x.is_empty() {
        return Ok(());
    }
    let mut err: c_int = 0;
    // SAFETY: both slices are non-empty, equal-length, contiguous f64 arrays.
    unsafe {
        ffi::nfor_saxpy(
            x.len() as c_int,
            alpha,
            x.as_ptr(),
            y.as_mut_ptr(),
            &mut err,
        );
    }
    from_code(err)
}
