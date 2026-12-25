//! the d^2-law reference case marcher.
//!
//! this marches a single evaporating droplet against a gas state the case
//! holds fixed, and writes the diameter-squared trace beside the case file.
//! the gas never moves: the droplet ODE reads the fixed gas state, so cell
//! size does not enter and the gate is a zero-dimensional reference against
//! the analytic d^2-law closed form, falsifiable at any grid.
//!
//! the case carries the negative-control knobs:
//! - `transient_heating` turns on finite liquid heat-up, which violates the
//!   quasi-steady assumption and makes early-time d^2 deviate from linear;
//! - `k_perturbation` scales the burning-rate constant by a stated factor,
//!   so the slope shifts by the same factor;
//! - `zero_injection` injects no parcel, so nothing evaporates and the gas
//!   record stays untouched.
//!
//! the trace and a json summary land in the case directory so the python
//! gate can re-derive the slope from the marched receipts.

use std::fmt::Write as _;
use std::path::PathBuf;

use nufor_config::load_droplet_case;
use nufor_core::spray::{
    burning_rate_constant, mass_loss_rate_from_k, step_evaporation, LiquidFuel, Parcel,
};

/// build the fuel the case names.
fn fuel_of(case: &nufor_config::droplet::DropletCase) -> LiquidFuel {
    let f = &case.fuel;
    LiquidFuel {
        rho_l: f.rho_l,
        latent_heat: f.latent_heat,
        cp_l: f.cp_l,
        surface_tension: f.surface_tension,
        viscosity_l: f.viscosity_l,
        molar_mass: f.molar_mass,
        boiling_temperature: f.boiling_temperature,
    }
}

/// build the fixed gas state the case names.
fn gas_of(case: &nufor_config::droplet::DropletCase) -> nufor_core::spray::GasState {
    let g = &case.gas;
    nufor_core::spray::GasState {
        rho_g: g.rho_g,
        t_g: g.t_g,
        p: g.p,
        u: g.u,
        v: g.v,
        diffusivity: g.diffusivity,
        y_fuel_inf: g.y_fuel_inf,
    }
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let case_path = args
        .get(1)
        .cloned()
        .unwrap_or_else(|| "case.toml".to_owned());
    let case_path = PathBuf::from(case_path);
    let out_dir = case_path
        .parent()
        .unwrap_or(std::path::Path::new("."))
        .to_path_buf();

    let case = match load_droplet_case(&case_path) {
        Ok(case) => case,
        Err(error) => {
            eprintln!("{error}");
            std::process::exit(2);
        }
    };

    let fuel = fuel_of(&case);
    let gas = gas_of(&case);
    let m = &case.march;
    let p = &case.parcel;

    // the burning-rate constant the case's own gas state yields, before any
    // perturbation. the gate re-derives this independently in python.
    let k_base = burning_rate_constant(&fuel, &gas, case.gas.y_surface);
    let k = k_base * m.k_perturbation;

    // the zero-injection control: no parcel, so nothing evaporates. the gas
    // record stays untouched and the trace carries only the (unchanged) gas
    // state and the time axis.
    let inject = !m.zero_injection;

    let dt = m.max_step_s;
    let sample = m.sample_interval_s;
    let final_time = m.final_time_s;

    let mut parcel = if inject {
        match Parcel::new(&fuel, p.d0, p.x, p.y) {
            Ok(mut parcel) => {
                if let Some(t0) = p.initial_temperature_k {
                    parcel.t_l = t0;
                }
                parcel
            }
            Err(_) => {
                eprintln!("invalid parcel");
                std::process::exit(2);
            }
        }
    } else {
        // a placeholder parcel that is never stepped.
        Parcel {
            x: 0.0,
            y: 0.0,
            vx: 0.0,
            vy: 0.0,
            d: 0.0,
            t_l: 0.0,
            mass: 0.0,
            tab_y: 0.0,
            tab_ydot: 0.0,
            broken: false,
        }
    };

    // the trace: one row per sample interval, carrying t, d^2, d, mass, and
    // the mass-loss rate at the start of the sample.
    let mut trace = String::new();
    let _ = writeln!(
        trace,
        "t_s,d_squared_m2,d_m,mass_kg,mdot_kg_s,k_m2_s,d0_m,k_base_m2_s"
    );

    let d0 = if inject { p.d0 } else { 0.0 };
    let mut t = 0.0f64;
    // the t = 0 row is written above; the first sampled row lands on the
    // first sample interval, so the trace sits exactly on the sample grid
    // and no stray early step rides into the receipt.
    let mut next_sample = sample;
    let mut total_steps: u64 = 0;
    let mut vapor_mass = 0.0f64;
    let mass0 = parcel.mass;

    // record the initial row at t = 0.
    let mdot0 = if inject {
        mass_loss_rate_from_k(&fuel, k, parcel.d)
    } else {
        0.0
    };
    let _ = writeln!(
        trace,
        "{:.12e},{:.12e},{:.12e},{:.12e},{:.12e},{:.12e},{:.12e},{:.12e}",
        t,
        parcel.d_squared(),
        parcel.d,
        parcel.mass,
        mdot0,
        k,
        d0,
        k_base
    );

    while t < final_time - 1.0e-15 {
        let step = dt.min(final_time - t);
        if inject && step > 0.0 {
            let before = parcel.mass;
            let _ = step_evaporation(&fuel, &mut parcel, k, step, m.transient_heating);
            vapor_mass += (before - parcel.mass).max(0.0);
        }
        t += step;
        total_steps += 1;
        if t + 1.0e-15 >= next_sample {
            let mdot = if inject {
                mass_loss_rate_from_k(&fuel, k, parcel.d)
            } else {
                0.0
            };
            let _ = writeln!(
                trace,
                "{:.12e},{:.12e},{:.12e},{:.12e},{:.12e},{:.12e},{:.12e},{:.12e}",
                t,
                parcel.d_squared(),
                parcel.d,
                parcel.mass,
                mdot,
                k,
                d0,
                k_base
            );
            next_sample += sample;
        }
    }

    // write the trace beside the case file.
    let trace_path = out_dir.join("receipts").join("d2-trace.csv");
    std::fs::create_dir_all(trace_path.parent().unwrap()).expect("the receipts directory");
    std::fs::write(&trace_path, &trace).expect("the trace write");

    // the json summary the gate reads.
    let injected_mass = if inject {
        Parcel::mass_of(&fuel, p.d0)
    } else {
        0.0
    };
    let json = format!(
        "{{\n  \"case\": \"{}\",\n  \"schema_version\": {},\n  \"final_time_s\": {:.12e},\n  \
         \"sample_interval_s\": {:.12e},\n  \"max_step_s\": {:.12e},\n  \"steps\": {},\n  \
         \"transient_heating\": {},\n  \"k_perturbation\": {:.12e},\n  \"zero_injection\": {},\n  \
         \"d0_m\": {:.12e},\n  \"k_base_m2_s\": {:.12e},\n  \"k_m2_s\": {:.12e},\n  \
         \"injected_mass_kg\": {:.12e},\n  \"vapor_mass_kg\": {:.12e},\n  \"final_d2_m2\": {:.12e},\n  \
         \"gas\": {{\"rho_g\": {:.12e}, \"t_g\": {:.12e}, \"p\": {:.12e}, \"diffusivity\": {:.12e}, \
         \"y_fuel_inf\": {:.12e}, \"y_surface\": {:.12e}}},\n  \
         \"fuel\": {{\"rho_l\": {:.12e}, \"latent_heat\": {:.12e}, \"cp_l\": {:.12e}, \
         \"surface_tension\": {:.12e}, \"viscosity_l\": {:.12e}, \"molar_mass\": {:.12e}, \
         \"boiling_temperature\": {:.12e}}}\n}}\n",
        case.name,
        case.schema_version,
        final_time,
        sample,
        dt,
        total_steps,
        m.transient_heating,
        m.k_perturbation,
        m.zero_injection,
        d0,
        k_base,
        k,
        injected_mass,
        vapor_mass,
        parcel.d_squared(),
        gas.rho_g,
        gas.t_g,
        gas.p,
        gas.diffusivity,
        gas.y_fuel_inf,
        case.gas.y_surface,
        fuel.rho_l,
        fuel.latent_heat,
        fuel.cp_l,
        fuel.surface_tension,
        fuel.viscosity_l,
        fuel.molar_mass,
        fuel.boiling_temperature,
    );
    let json_path = out_dir.join("receipts").join("d2-summary.json");
    std::fs::write(&json_path, &json).expect("the summary write");

    println!("case {}", case.name);
    println!("steps {} to t = {:.6e} s", total_steps, t);
    println!("k_base = {:.6e} m2/s, k = {:.6e} m2/s", k_base, k);
    println!(
        "d0 = {:.6e} m, final d^2 = {:.6e} m2",
        d0,
        parcel.d_squared()
    );
    println!(
        "injected mass = {:.6e} kg, vapor = {:.6e} kg",
        injected_mass, vapor_mass
    );
    println!("wrote: {}", trace_path.display());
    println!("wrote: {}", json_path.display());
    let _ = mass0;
}
