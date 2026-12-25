//! the composed engine-injection gate.
//!
//! droplets inject into a combustion chamber, evaporate on the d^2 law, and
//! the vapor burns through the chamber's own nine-species hydrogen chemistry.
//! this is the case that proves the two-way coupling closes, not just the
//! isolated droplet law: the evaporating vapor enters the gas as a per-cell
//! mass, energy and species source (the blown-in film's deposit-loop surface,
//! composed through [`apply_spray_sources`]), and the vapor burns through the
//! operator-split chemistry substep the chamber already carries.
//!
//! the design is docs/research/liquid-injection-method.md (the #63 note),
//! "composed engine-injection case". the note's momentum (drag) channel is the
//! honest gap: the conservation update carries no momentum source and the film
//! deposit loop writes density, energy and species only, so a droplet drag
//! source is a new surface this lane does not ship. that gap is stated plainly
//! here and in the provenance, not papered over.
//!
//! the case runs in one of four modes, each writing a json receipt:
//! - `inject`: full coupling (evaporate, deposit, burn).
//! - `no-inject`: the chamber march with no droplets (the baseline leg).
//! - `inert`: droplets present but no evaporation (no deposit). with no
//!   momentum channel, inert droplets produce no gas coupling, so this leg is
//!   bitwise equal to `no-inject`: the receipt that the momentum channel is
//!   absent.
//! - `chem-off`: evaporate and deposit, but the chemistry is frozen, so the
//!   vapor does not burn: evaporation and transport isolated from combustion.
//!
//! the droplet vapor enters as the mechanism's fuel species (H2), so the
//! droplet fuel is hydrogenous and burns through the existing nine-species
//! hydrogen chemistry. the liquid properties are representative (the lane is
//! generic); the vapor species is H2 to match the mechanism the chamber runs.
//!
//! scope: this is a bounded combustion-chamber demonstration on a modest grid,
//! not the full chamber-throat march. wiring a Lagrangian parcel carrier into
//! the CLI/MPI march loop is scoped as "needs new code" in the note's verdict
//! table, and the full chamber march is unaffordable per leg. this is the
//! cheaper honest subset the brief permits; the compute budget is reported in
//! the provenance.

use nufor_core::chem_lane::ChemLane;
use nufor_core::combustion_march::{
    advance2d_combustion_axi, chemistry_substep9, h2o2_ic_energy_at_temp, CombustionState,
};
use nufor_core::combustion_thermo as ct;
use nufor_core::combustion_viscous_axi::axi_cell_volume;
use nufor_core::spray::{
    apply_spray_sources, burning_rate_constant, deposit, step_evaporation, step_tab, GasState,
    LiquidFuel, Parcel, SpraySources,
};
use nufor_core::{cons_to_prim2d, grid2d, Bc2d, Boundaries2d, ConservedState2d};

// the chamber geometry and march parameters. a bounded axisymmetric chamber,
// small enough that the whole gate (all four legs) runs in seconds, not the
// minutes the full chamber-throat march would cost. this is the cheaper honest
// subset the brief permits; the compute budget is reported in the provenance.
const NX: usize = 12;
const NY: usize = 12;
const LX: f64 = 0.03;
const LY: f64 = 0.03;
// the chamber gas: a hot oxidizer (O2 + N2 diluent) at moderate density. the
// droplet vapor (H2) is the fuel that burns.
const RHO_GAS: f64 = 10.0;
const T_CHAMBER: f64 = 1300.0;
// the march: cfl for the gas-dynamics step, the number of steps, and the
// droplet size. d0 is small enough that the droplets burn out within the
// window, so the burn-out accounting (vapor = injected liquid) closes.
const CFL: f64 = 0.4;
const NSTEPS: usize = 600;
const D0: f64 = 2.0e-5;
const N_PARCELS: usize = 30000;
// the droplet evaporation closure: the gas-phase diffusivity and the surface
// fuel fraction the Spalding number reads.
const DIFFUSIVITY: f64 = 2.0e-5;
const Y_SURFACE: f64 = 0.5;

/// the droplet's liquid fuel. representative light-fuel properties (the lane
/// is generic); the vapor is assigned to the mechanism's H2 species so it burns
/// through the chamber's nine-species hydrogen chemistry.
fn liquid_fuel() -> LiquidFuel {
    LiquidFuel {
        rho_l: 800.0,
        latent_heat: 4.0e5,
        cp_l: 2.4e3,
        surface_tension: 0.02,
        viscosity_l: 5.0e-4,
        molar_mass: 0.100,
        boiling_temperature: 400.0,
    }
}

/// the chamber fill: a hot oxidizer (O2 + N2 diluent) with no initial fuel.
/// the droplet vapor (H2) is the fuel that burns.
fn chamber_fill() -> Vec<f64> {
    let mut fill = vec![0.0; ct::NS];
    fill[ct::IO2] = 0.23;
    fill[ct::IN2] = 0.77;
    fill
}

fn run(mode: &str) -> Result<String, Box<dyn std::error::Error>> {
    let g = grid2d(NX, NY, 0.0, LX, 0.0, LY)?;
    let n = g.nx * g.ny;
    let lane = ChemLane::Li2004;
    let fill = chamber_fill();
    let mut species = CombustionState::with_fill(lane, n, &fill);
    let e_int = h2o2_ic_energy_at_temp(&fill, T_CHAMBER);
    let mut state = ConservedState2d {
        rho: vec![RHO_GAS; n],
        mx: vec![0.0; n],
        my: vec![0.0; n],
        e: vec![RHO_GAS * e_int; n],
    };
    // a closed chamber: slip walls on every face, so the only mass the chamber
    // gains is the vapor the droplets deposit.
    let bc = Boundaries2d {
        west: Bc2d::SlipWall,
        east: Bc2d::SlipWall,
        south: Bc2d::SlipWall,
        north: Bc2d::SlipWall,
    };

    let fuel = liquid_fuel();
    let h2_species = ct::IH2;

    // the mode decides which coupling legs run.
    let inject = mode != "no-inject";
    let evaporate = mode == "inject" || mode == "chem-off";
    let react = mode != "chem-off";

    // inject the droplets: a deterministic lattice spread over the chamber, so
    // the fuel loads the gas uniformly instead of piling into a few cells. a
    // uniform load burns more completely through the substep budget than a
    // concentrated one, and the lattice is reproducible to the bit.
    let mut parcels = Vec::new();
    let mut injected_liquid = 0.0f64;
    if inject {
        // the lattice column count: the integer square root of N_PARCELS,
        // computed with a loop so the example stays on the workspace MSRV
        // (u64::isqrt is stable since Rust 1.84, the workspace is 1.74).
        let mut n_col = 1usize;
        while (n_col + 1) * (n_col + 1) <= N_PARCELS {
            n_col += 1;
        }
        for a in 0..n_col {
            for b in 0..n_col {
                let x = (a as f64 + 0.5) * LX / n_col as f64;
                let y = (b as f64 + 0.5) * LY / n_col as f64;
                let parcel = Parcel::new(&fuel, D0, x, y)?;
                injected_liquid += parcel.mass;
                parcels.push(parcel);
            }
        }
    }

    // the per-cell volumes, so the deposit divides by the owning cell's volume
    // exactly as the film deposit loop does.
    let mut volumes = Vec::with_capacity(n);
    for j in 0..g.ny {
        for i in 0..g.nx {
            volumes.push(axi_cell_volume(&g, i, j));
        }
    }

    let mut total_vapor = 0.0f64;
    let mut broken_parcels = 0usize;
    let mut march_time = 0.0f64;

    for _step in 0..NSTEPS {
        // the gas-dynamics step: the chamber's own axisymmetric march, which
        // computes its cfl-limited dt and returns it.
        let (dt, _resid) =
            advance2d_combustion_axi(&mut state, &mut species, &g, CFL, false, &bc, 1, None)?;
        march_time += dt;

        // the spray leg: evaporate each parcel against the gas cell it sits in,
        // and deposit the vapor's mass, energy and species into that cell.
        if inject {
            let mut sources = SpraySources::zero(n, ct::NS);
            let (u, v, et) = cons_to_prim2d(&state.rho, &state.mx, &state.my, &state.e)?;
            for parcel in parcels.iter_mut() {
                if parcel.d <= 0.0 {
                    continue; // burned out
                }
                let was_broken = parcel.broken;
                // the owning cell.
                let i = ((parcel.x / g.dx) as usize).min(g.nx - 1);
                let j = ((parcel.y / g.dy) as usize).min(g.ny - 1);
                let k = j * g.nx + i;
                // read the cell's gas state through the conserved-to-primitive
                // map and the lane closure, so the droplet ODE integrates inside
                // the cell's own gas state, as the note designs.
                let ke = 0.5 * (u[k] * u[k] + v[k] * v[k]);
                let e_int_k = (et[k] - ke).max(0.0);
                let mut y_cell = vec![0.0; ct::NS];
                species.cell_into(k, &mut y_cell);
                let t_g = lane.temperature_at(e_int_k, &y_cell);
                let p_cell = lane.pressure_at(state.rho[k], e_int_k, &y_cell);
                let gas = GasState {
                    rho_g: state.rho[k],
                    t_g,
                    p: p_cell,
                    u: u[k],
                    v: v[k],
                    diffusivity: DIFFUSIVITY,
                    y_fuel_inf: y_cell[h2_species],
                };
                let k_burn = burning_rate_constant(&fuel, &gas, Y_SURFACE);
                if evaporate {
                    let ev = step_evaporation(&fuel, parcel, k_burn, dt, false)?;
                    // the energy exchange is the latent heat of vaporization the
                    // gas supplies: the cell loses L * dm as the droplet
                    // vaporizes (evaporative cooling). the sensible heating of
                    // the vapor from the boiling point to the cell temperature is
                    // neglected, a stated simplification in the provenance.
                    let energy = -fuel.latent_heat * ev.dm;
                    deposit(&mut sources, k, ev.dm, energy, h2_species, dt);
                }
                // the TAB breakup oscillator: recorded, not fragmenting (the
                // lane is dilute and the note claims no breakup gate).
                let _ = step_tab(&fuel, &gas, parcel, dt);
                if parcel.broken && !was_broken {
                    broken_parcels += 1;
                }
            }
            apply_spray_sources(&mut state, &mut species, &sources, &volumes, dt)?;
            total_vapor += sources.vapor_mass_total;
        }

        // the chemistry leg: the operator-split substep the chamber already
        // carries, burning the vapor the droplets deposited.
        if react {
            chemistry_substep9(&state, &mut species, &g, dt, 1)?;
        }
    }

    // the burn-out accounting: the liquid the parcels still hold.
    let remaining_liquid: f64 = parcels.iter().map(|p| p.mass).sum();

    // the chamber's response: mass, energy, and the mean thermodynamic state.
    let chamber_mass: f64 = (0..n).map(|k| state.rho[k] * volumes[k]).sum();
    let chamber_energy: f64 = (0..n).map(|k| state.e[k] * volumes[k]).sum();
    let (u, _v, et) = cons_to_prim2d(&state.rho, &state.mx, &state.my, &state.e)?;
    let mut t_sum = 0.0f64;
    let mut p_sum = 0.0f64;
    let mut y_h2 = 0.0f64;
    let mut y_o2 = 0.0f64;
    let mut y_h2o = 0.0f64;
    for k in 0..n {
        let ke = 0.5 * (u[k] * u[k] + _v[k] * _v[k]);
        let e_int_k = (et[k] - ke).max(0.0);
        let mut y_cell = vec![0.0; ct::NS];
        species.cell_into(k, &mut y_cell);
        t_sum += lane.temperature_at(e_int_k, &y_cell);
        p_sum += lane.pressure_at(state.rho[k], e_int_k, &y_cell);
        y_h2 += y_cell[h2_species];
        y_o2 += y_cell[ct::IO2];
        y_h2o += y_cell[ct::IH2O];
    }

    let json = format!(
        "{{\n  \"mode\": \"{mode}\",\n  \"steps\": {NSTEPS},\n  \"march_time_s\": {march_time:.12e},\n  \
         \"injected_liquid_kg\": {injected_liquid:.12e},\n  \"total_vapor_kg\": {total_vapor:.12e},\n  \
         \"remaining_liquid_kg\": {remaining_liquid:.12e},\n  \"burned_out_kg\": {burned_out:.12e},\n  \
         \"breakup_events\": {broken_parcels},\n  \"chamber_mass_kg\": {chamber_mass:.12e},\n  \
         \"chamber_energy_j\": {chamber_energy:.12e},\n  \"mean_temperature_k\": {t_mean:.12e},\n  \
         \"mean_pressure_pa\": {p_mean:.12e},\n  \"mean_y_h2\": {y_h2m:.12e},\n  \"mean_y_o2\": {y_o2m:.12e},\n  \
         \"mean_y_h2o\": {y_h2om:.12e},\n  \"params\": {{\n    \"grid\": [{NX}, {NY}],\n    \"domain_m\": [{LX}, {LY}],\n    \
         \"rho_gas_kg_m3\": {RHO_GAS},\n    \"t_chamber_k\": {T_CHAMBER},\n    \"cfl\": {CFL},\n    \
         \"d0_m\": {D0},\n    \"n_parcels\": {n_parcels},\n    \"fuel_rho_l\": {rho_l},\n    \
         \"fuel_latent_heat_j_kg\": {latent_heat},\n    \"diffusivity_m2_s\": {DIFFUSIVITY},\n    \
         \"y_surface\": {Y_SURFACE}\n  }}\n}}\n",
        burned_out = injected_liquid - remaining_liquid,
        t_mean = t_sum / n as f64,
        p_mean = p_sum / n as f64,
        y_h2m = y_h2 / n as f64,
        y_o2m = y_o2 / n as f64,
        y_h2om = y_h2o / n as f64,
        n_parcels = parcels.len(),
        rho_l = fuel.rho_l,
        latent_heat = fuel.latent_heat,
    );
    Ok(json)
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let mode = args.get(1).cloned().unwrap_or_else(|| "inject".to_owned());
    match run(&mode) {
        Ok(json) => println!("{json}"),
        Err(error) => {
            eprintln!("{error}");
            std::process::exit(2);
        }
    }
}
