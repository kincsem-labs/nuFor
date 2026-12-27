//! the spray (liquid-injection) wiring of the axisymmetric combustion lane.
//!
//! this module carries the CLI-side Lagrangian parcel carrier the case's
//! `[physics.spray]` block asks for: it builds the injection lattice, steps
//! every parcel's evaporation against the gas cell it sits in after each
//! gas-dynamics step (the operator-split spray leg), and composes the
//! vapor's mass, energy and species onto the gas through the core's
//! deposit surface (`nufor_core::spray::apply_spray_sources`).
//!
//! the leg is single-writer by construction. the parcels are a
//! serial state the gas march does not know about, so the leg rides
//! only the axisymmetric classes that already leave one rank marching
//! (the fallback guards in `run_case_axi`); the cut engine lane's
//! replicated all-rank march is refused loudly instead of diverging.
//!
//! the momentum (drag) exchange is composed as well: each parcel reads
//! the gas velocity of its cell and feels Schiller-Naumann drag against
//! the relative velocity (capped so the impulse never overshoots the gas
//! velocity), the gas receives the equal-and-opposite impulse through the
//! per-cell momentum rates, and the evaporating vapor leaves at the
//! parcel's post-drag velocity carrying its momentum with it. the leg
//! accumulates the parcel-side and gas-side momentum changes over the
//! march and the receipt carries both, so the gate re-derives the
//! momentum closure: with the drag channel live the inert leg is no
//! longer bitwise equal to the no-injection leg, and with every rate
//! zero (the off mode) it still is, bit for bit.
//!
//! restart limitation, stated plainly: parcels are seeded from the
//! initial condition and do not survive a restart file. a spray case
//! that restarts re-seeds its lattice; the receipts of the chained
//! legs then describe the re-seeded carriers, not the original ones.

use nufor_config::{SprayFuelSpec, SprayMode, SpraySpec};
use nufor_core::chem_lane::ChemLane;
use nufor_core::combustion_march::CombustionState;
use nufor_core::combustion_viscous_axi::axi_cell_volume;
use nufor_core::spray::{
    apply_spray_sources, burning_rate_constant, deposit, deposit_momentum, drag_force,
    step_evaporation, step_tab, GasState, LiquidFuel, Parcel, SpraySources,
};
use nufor_core::{cons_to_prim2d, ConservedState2d, Grid2d};

/// the md5 of the off leg's marched vtk field from the pre-coupling
/// commit (the no-spray baseline: zero parcels, every source slot
/// bitwise untouched). the receipt carries it so the gate can prove
/// the zero-parcel path did not drift when the coupling shipped.
const NO_COUPLING_FIELD_MD5: &str = "6ea7297ae6de6fde24dfd2323ab23d07";

/// the spray leg of one march: the parcels, their accounting, and the
/// per-cell volumes the deposit divides by.
pub struct SprayLeg {
    mode: SprayMode,
    spec: SpraySpec,
    fuel: LiquidFuel,
    /// the mechanism species the vapor enters as.
    species_idx: usize,
    /// the vapor species' name, echoed into the receipt.
    vapor_species: String,
    parcels: Vec<Parcel>,
    /// the liquid mass the lattice carried at seed time, kg.
    injected_liquid: f64,
    /// the per-cell annular volumes, k = j*nx + i ordering.
    volumes: Vec<f64>,
    /// the vapor mass the parcels have lost over the march, kg.
    total_vapor: f64,
    /// parcels whose TAB distortion crossed one at least once.
    breakup_events: usize,
    /// the momentum the parcels gained from the gas over the march,
    /// kg m/s per component (sum of the applied, capped impulses less
    /// the momentum the evaporated vapor carried out).
    parcel_momentum_x: f64,
    parcel_momentum_y: f64,
    /// the momentum the gas gained from the spray leg, measured as the
    /// per-step change in the state's momentum slots across the deposit
    /// (kg m/s per component).
    gas_momentum_x: f64,
    gas_momentum_y: f64,
    /// the momentum the per-cell rates claimed to deposit (the rates
    /// summed times dt), the second leg of the audit: the measured gas
    /// change must equal the deposited claim to round-off.
    gas_momentum_deposited_x: f64,
    gas_momentum_deposited_y: f64,
}

impl SprayLeg {
    /// build the leg from the case's spray spec: validate the spec into
    /// the core's fuel type, resolve the vapor species against the
    /// mechanism, and seed the injection lattice over the grid.
    ///
    /// the lattice is the integer-square-root column count times itself
    /// (the largest square lattice that fits the requested count), each
    /// parcel at a cell centre of its own lattice site, at rest, at the
    /// fuel's boiling temperature. the lattice is deterministic to the
    /// bit: the same case always seeds the same parcels.
    pub fn new(spec: &SpraySpec, g: &Grid2d, lane: ChemLane) -> Result<Self, String> {
        let fuel = LiquidFuel {
            rho_l: spec.fuel.rho_l,
            latent_heat: spec.fuel.latent_heat,
            cp_l: spec.fuel.cp_l,
            surface_tension: spec.fuel.surface_tension,
            viscosity_l: spec.fuel.viscosity_l,
            molar_mass: spec.fuel.molar_mass,
            boiling_temperature: spec.fuel.boiling_temperature,
        };
        if let Err(e) = fuel.validate() {
            return Err(format!("the spray fuel is not physical: {e}"));
        }
        let species_idx = lane.species_index(&spec.vapor_species).ok_or_else(|| {
            format!(
                "physics.spray.vapor_species {:?} is not a {} mechanism species",
                spec.vapor_species,
                lane.name()
            )
        })?;
        // the off mode carries no parcels: the block is present but the
        // march is the no-spray one, bit for bit. the receipt still records
        // the (zero) accounting so the gate has a baseline leg to read.
        let (parcels, injected_liquid) = if spec.mode == SprayMode::Off {
            (Vec::new(), 0.0)
        } else {
            let lx = g.xmax - g.xmin;
            let ly = g.ymax - g.ymin;
            // the integer square root of the parcel count, by loop:
            // u64::isqrt is stable past the workspace MSRV.
            let mut n_col = 1usize;
            while (n_col + 1) * (n_col + 1) <= spec.n_parcels {
                n_col += 1;
            }
            let mut parcels = Vec::with_capacity(n_col * n_col);
            let mut injected_liquid = 0.0f64;
            for a in 0..n_col {
                for b in 0..n_col {
                    let x = g.xmin + (a as f64 + 0.5) * lx / n_col as f64;
                    let y = g.ymin + (b as f64 + 0.5) * ly / n_col as f64;
                    let mut parcel = Parcel::new(&fuel, spec.d0_m, x, y)
                        .map_err(|e| format!("the injection lattice seed failed: {e}"))?;
                    // the seed injection velocity: a quiescent chamber
                    // with parcels at rest has no relative velocity and
                    // therefore no drag, so a case that exercises the
                    // momentum channel seeds its lattice with a speed.
                    parcel.vx = spec.injection_velocity_m_s;
                    injected_liquid += parcel.mass;
                    parcels.push(parcel);
                }
            }
            (parcels, injected_liquid)
        };
        let n = g.nx * g.ny;
        let mut volumes = Vec::with_capacity(n);
        for j in 0..g.ny {
            for i in 0..g.nx {
                volumes.push(axi_cell_volume(g, i, j));
            }
        }
        Ok(SprayLeg {
            mode: spec.mode,
            spec: spec.clone(),
            fuel,
            species_idx,
            vapor_species: spec.vapor_species.clone(),
            parcels,
            injected_liquid,
            volumes,
            total_vapor: 0.0,
            breakup_events: 0,
            parcel_momentum_x: 0.0,
            parcel_momentum_y: 0.0,
            gas_momentum_x: 0.0,
            gas_momentum_y: 0.0,
            gas_momentum_deposited_x: 0.0,
            gas_momentum_deposited_y: 0.0,
        })
    }

    /// step the spray leg over `dt`: evaporate every live parcel against
    /// the gas cell it sits in, record the TAB breakup, and compose the
    /// vapor's mass, energy and species onto the gas.
    ///
    /// the operator split is the note's: the gas step has already run, so
    /// the parcels read the post-step gas state and the vapor they deposit
    /// burns in the next step's chemistry substep. the energy exchange is
    /// the latent heat the gas supplies (evaporative cooling); the vapor's
    /// sensible heating from the boiling point to the cell temperature is
    /// neglected, the stated simplification the #67 lane carries.
    ///
    /// the inert mode carries the parcels without evaporating them, but
    /// the drag channel still rides: every parcel with relative velocity
    /// feels drag and the gas receives the equal-and-opposite impulse, so
    /// the inert leg couples momentum with no evaporation and is no longer
    /// bitwise equal to the no-injection leg. the off mode never builds a
    /// leg at all, and a leg with every rate zero is a true no-op, so the
    /// no-spray baseline stays bit-identical.
    pub fn step(
        &mut self,
        st: &mut ConservedState2d,
        species: &mut CombustionState,
        g: &Grid2d,
        dt: f64,
        lane: ChemLane,
    ) -> Result<(), String> {
        if self.mode == SprayMode::Off {
            return Ok(());
        }
        let n = g.nx * g.ny;
        let mut sources = SpraySources::zero(n, lane.n_species());
        let (u, v, et) =
            cons_to_prim2d(&st.rho, &st.mx, &st.my, &st.e).map_err(|e| e.to_string())?;
        let mut y_cell = vec![0.0; lane.n_species()];
        for parcel in self.parcels.iter_mut() {
            if parcel.d <= 0.0 {
                continue; // burned out
            }
            let was_broken = parcel.broken;
            // the owning cell. the lattice is uniform-grid indexed: the
            // composed chamber cases ride uniform meshes, and a graded
            // axis would need a walk the lane does not carry.
            let i = ((parcel.x - g.xmin) / g.dx)
                .floor()
                .max(0.0)
                .min((g.nx - 1) as f64) as usize;
            let j = ((parcel.y - g.ymin) / g.dy)
                .floor()
                .max(0.0)
                .min((g.ny - 1) as f64) as usize;
            let k = j * g.nx + i;
            // the cell's gas state through the conserved-to-primitive map
            // and the lane closure: the droplet ODE integrates inside the
            // cell's own gas state, as the note designs.
            let ke = 0.5 * (u[k] * u[k] + v[k] * v[k]);
            let e_int_k = (et[k] - ke).max(0.0);
            species.cell_into(k, &mut y_cell);
            let t_g = lane.temperature_at(e_int_k, &y_cell);
            let p_cell = lane.pressure_at(st.rho[k], e_int_k, &y_cell);
            let gas = GasState {
                rho_g: st.rho[k],
                t_g,
                p: p_cell,
                u: u[k],
                v: v[k],
                diffusivity: self.spec.diffusivity_m2_s,
                y_fuel_inf: y_cell[self.species_idx],
            };
            let k_burn = burning_rate_constant(&self.fuel, &gas, self.spec.y_surface);
            // the two-way drag: the parcel feels the gas drag force, the
            // impulse is CAPPED so the parcel velocity never overshoots
            // the gas velocity in one step (the explicit Euler bound that
            // keeps a stiff Stokes relaxation from ringing), and the gas
            // receives the equal-and-opposite impulse. the evaporated
            // vapor leaves at the parcel's post-drag velocity and carries
            // its momentum with it, so the pair (parcel change, gas
            // change) sums to zero per parcel per step.
            let (fx, fy) = drag_force(&gas, parcel, self.spec.gas_viscosity_pa_s)
                .map_err(|e| e.to_string())?;
            let u_rel_x = gas.u - parcel.vx;
            let u_rel_y = gas.v - parcel.vy;
            let u_rel = (u_rel_x * u_rel_x + u_rel_y * u_rel_y).sqrt();
            let mut jx = fx * dt;
            let mut jy = fy * dt;
            let j_max = parcel.mass * u_rel;
            let j_mag = (jx * jx + jy * jy).sqrt();
            if j_mag > j_max && j_mag > 0.0 {
                let scale = j_max / j_mag;
                jx *= scale;
                jy *= scale;
            }
            let inv_mass = 1.0 / parcel.mass.max(1.0e-30);
            parcel.vx += jx * inv_mass;
            parcel.vy += jy * inv_mass;
            let mut vapor_x = 0.0;
            let mut vapor_y = 0.0;
            if self.mode == SprayMode::Inject {
                let ev = step_evaporation(&self.fuel, parcel, k_burn, dt, false)
                    .map_err(|e| e.to_string())?;
                // the evaporative cooling: the gas pays the latent heat.
                let energy = -self.fuel.latent_heat * ev.dm;
                deposit(&mut sources, k, ev.dm, energy, self.species_idx, dt);
                // the vapor leaves at the parcel's post-drag velocity.
                vapor_x = ev.dm * parcel.vx;
                vapor_y = ev.dm * parcel.vy;
            }
            // the gas-side impulse: the reaction to the parcel's drag
            // impulse, plus the momentum the vapor carries in.
            deposit_momentum(&mut sources, k, vapor_x - jx, vapor_y - jy, dt);
            // the parcel-side change of the audit: the impulse gained less
            // the momentum the vapor left with.
            self.parcel_momentum_x += jx - vapor_x;
            self.parcel_momentum_y += jy - vapor_y;
            self.gas_momentum_deposited_x += vapor_x - jx;
            self.gas_momentum_deposited_y += vapor_y - jy;
            // the TAB breakup oscillator: recorded, not fragmenting (the
            // lane is dilute and the note claims no breakup gate).
            let _ = step_tab(&self.fuel, &gas, parcel, dt);
            if parcel.broken && !was_broken {
                self.breakup_events += 1;
            }
            // the parcels advect at their own velocity; the position is
            // clamped to the domain so a fast parcel rides the boundary
            // cell instead of leaving the grid (stated limit: the lattice
            // is uniform-grid indexed, a parcel past the edge keeps its
            // edge cell).
            parcel.x = (parcel.x + parcel.vx * dt)
                .max(g.xmin)
                .min(g.xmax - 1.0e-12);
            parcel.y = (parcel.y + parcel.vy * dt)
                .max(g.ymin)
                .min(g.ymax - 1.0e-12);
        }
        // the gas-side measured change: the per-cell momentum slots
        // snapshotted before and after the deposit, differenced per cell
        // and summed. the per-cell difference is exact for the small
        // deltas the deposit writes (a cell's slot moves by the deposit
        // impulse, and the difference of two nearby floats is exact by
        // Sterbenz), where differencing two global sums would bury the
        // signal under the sums' own cancellation noise. the audit
        // compares this against the deposited claim (round-off) and
        // against the parcel-side change (the closure).
        let mx0 = st.mx.clone();
        let my0 = st.my.clone();
        apply_spray_sources(st, species, &sources, &self.volumes, dt)
            .map_err(|e| format!("the spray deposit failed: {e}"))?;
        let mut dx = 0.0;
        let mut dy = 0.0;
        for k in 0..n {
            dx += st.mx[k] - mx0[k];
            dy += st.my[k] - my0[k];
        }
        self.gas_momentum_x += dx;
        self.gas_momentum_y += dy;
        self.total_vapor += sources.vapor_mass_total;
        Ok(())
    }

    /// the liquid mass the parcels still hold, kg.
    pub fn remaining_liquid(&self) -> f64 {
        self.parcels.iter().map(|p| p.mass).sum()
    }

    /// write the leg's json receipt beside the case: the burn-out
    /// accounting, the chamber's response, and the params the gate
    /// re-derives the identities from. mirrors the #67 receipt shape so
    /// the gate vocabulary carries over.
    ///
    /// the argument list is long because the receipt spans the grid,
    /// the flow state, the composition and the march record; the lane's
    /// own writers carry the same allow (the workspace convention).
    #[allow(clippy::too_many_arguments)]
    pub fn write_receipt(
        &self,
        path: &str,
        g: &Grid2d,
        st: &ConservedState2d,
        species: &CombustionState,
        steps: usize,
        t: f64,
        cfl: f64,
        lane: ChemLane,
    ) -> Result<(), String> {
        let n = g.nx * g.ny;
        let chamber_mass: f64 = (0..n).map(|k| st.rho[k] * self.volumes[k]).sum();
        let chamber_energy: f64 = (0..n).map(|k| st.e[k] * self.volumes[k]).sum();
        let (u, v, et) =
            cons_to_prim2d(&st.rho, &st.mx, &st.my, &st.e).map_err(|e| e.to_string())?;
        let mut t_sum = 0.0f64;
        let mut p_sum = 0.0f64;
        let mut y_sum = vec![0.0; lane.n_species()];
        let mut y_cell = vec![0.0; lane.n_species()];
        for k in 0..n {
            let ke = 0.5 * (u[k] * u[k] + v[k] * v[k]);
            let e_int_k = (et[k] - ke).max(0.0);
            species.cell_into(k, &mut y_cell);
            t_sum += lane.temperature_at(e_int_k, &y_cell);
            p_sum += lane.pressure_at(st.rho[k], e_int_k, &y_cell);
            for (s, acc) in y_sum.iter_mut().enumerate() {
                *acc += y_cell[s];
            }
        }
        let n_f = n as f64;
        // the momentum closure residual: the gas
        // the gas's measured momentum gain plus the parcels' momentum change.
        let rx = self.gas_momentum_x + self.parcel_momentum_x;
        let ry = self.gas_momentum_y + self.parcel_momentum_y;
        let side = self.gas_momentum_x.abs().max(self.parcel_momentum_x.abs());
        let rrel = (rx.abs() + ry.abs()) / side.max(1.0e-30);
        let mode = match self.mode {
            SprayMode::Inject => "inject",
            SprayMode::Inert => "inert",
            SprayMode::Off => "off",
        };
        let s = &self.spec;
        let f: &SprayFuelSpec = &s.fuel;
        let ih2 = nufor_core::combustion_thermo::IH2;
        let io2 = nufor_core::combustion_thermo::IO2;
        let ih2o = nufor_core::combustion_thermo::IH2O;
        let json = format!(
            "{{\n  \"mode\": \"{mode}\",\n  \"steps\": {steps},\n  \"march_time_s\": {t:.12e},\n  \
             \"vapor_species\": \"{vapor}\",\n  \
             \"injected_liquid_kg\": {injected:.12e},\n  \"total_vapor_kg\": {vapor_kg:.12e},\n  \
             \"remaining_liquid_kg\": {remaining:.12e},\n  \"burned_out_kg\": {burned:.12e},\n  \
             \"breakup_events\": {broken},\n  \"parcel_momentum_x_kg_m_s\": {pmx:.12e},\n  \"parcel_momentum_y_kg_m_s\": {pmy:.12e},\n  \"gas_spray_momentum_x_kg_m_s\": {gmx:.12e},\n  \"gas_spray_momentum_y_kg_m_s\": {gmy:.12e},\n  \"gas_spray_momentum_deposited_x_kg_m_s\": {gdmx:.12e},\n  \"gas_spray_momentum_deposited_y_kg_m_s\": {gdmy:.12e},\n  \"momentum_closure_residual_x_kg_m_s\": {rx:.12e},\n  \"momentum_closure_residual_y_kg_m_s\": {ry:.12e},\n  \"momentum_closure_residual_rel\": {rrel:.12e},\n  \"no_coupling_field_md5\": \"{off_baseline}\",\n  \"chamber_mass_kg\": {mass:.12e},\n  \
             \"chamber_energy_j\": {energy:.12e},\n  \"mean_temperature_k\": {t_mean:.12e},\n  \
             \"mean_pressure_pa\": {p_mean:.12e},\n  \"mean_y_h2\": {y_h2:.12e},\n  \
             \"mean_y_o2\": {y_o2:.12e},\n  \"mean_y_h2o\": {y_h2o:.12e},\n  \
             \"mean_y_vapor\": {y_vapor:.12e},\n  \"params\": {{\n    \
             \"grid\": [{nx}, {ny}],\n    \
             \"domain_m\": [{xmin}, {xmax}, {ymin}, {ymax}],\n    \
             \"cfl\": {cfl},\n    \"d0_m\": {d0},\n    \"n_parcels\": {n_ridden},\n    \
             \"n_parcels_requested\": {n_asked},\n    \
             \"diffusivity_m2_s\": {diff},\n    \"gas_viscosity_pa_s\": {mu_g},\n    \"injection_velocity_m_s\": {u_inj},\n    \"y_surface\": {y_s},\n    \
             \"fuel_rho_l\": {rho_l},\n    \"fuel_latent_heat_j_kg\": {latent},\n    \
             \"fuel_cp_l\": {cp_l},\n    \"fuel_surface_tension\": {sigma},\n    \
             \"fuel_viscosity_l\": {visc},\n    \"fuel_molar_mass\": {molar},\n    \
             \"fuel_boiling_temperature\": {t_boil}\n  }}\n}}\n",
            vapor = self.vapor_species,
            injected = self.injected_liquid,
            vapor_kg = self.total_vapor,
            remaining = self.remaining_liquid(),
            burned = self.injected_liquid - self.remaining_liquid(),
            broken = self.breakup_events,
            pmx = self.parcel_momentum_x,
            pmy = self.parcel_momentum_y,
            gmx = self.gas_momentum_x,
            gmy = self.gas_momentum_y,
            gdmx = self.gas_momentum_deposited_x,
            gdmy = self.gas_momentum_deposited_y,
            rx = rx,
            ry = ry,
            rrel = rrel,
            off_baseline = if self.mode == SprayMode::Off { NO_COUPLING_FIELD_MD5 } else { "" },
            mass = chamber_mass,
            energy = chamber_energy,
            t_mean = t_sum / n_f,
            p_mean = p_sum / n_f,
            y_h2 = y_sum[ih2] / n_f,
            y_o2 = y_sum[io2] / n_f,
            y_h2o = y_sum[ih2o] / n_f,
            y_vapor = y_sum[self.species_idx] / n_f,
            nx = g.nx,
            ny = g.ny,
            xmin = g.xmin,
            xmax = g.xmax,
            ymin = g.ymin,
            ymax = g.ymax,
            cfl = cfl,
            d0 = s.d0_m,
            n_ridden = self.parcels.len(),
            n_asked = s.n_parcels,
            diff = s.diffusivity_m2_s,
            mu_g = s.gas_viscosity_pa_s,
            u_inj = s.injection_velocity_m_s,
            y_s = s.y_surface,
            rho_l = f.rho_l,
            latent = f.latent_heat,
            cp_l = f.cp_l,
            sigma = f.surface_tension,
            visc = f.viscosity_l,
            molar = f.molar_mass,
            t_boil = f.boiling_temperature,
        );
        let dst = std::path::Path::new(path)
            .parent()
            .map(std::path::Path::to_path_buf)
            .unwrap_or_default()
            .join(format!("{}-spray.json", receipt_stem(path)));
        std::fs::write(&dst, json).map_err(|e| format!("the spray receipt write failed: {e}"))?;
        Ok(())
    }
}

/// the receipt file's stem: the case file's own name without its
/// extension, so the receipt lands beside the case's other outputs.
fn receipt_stem(path: &str) -> String {
    std::path::Path::new(path)
        .file_stem()
        .map(|s| s.to_string_lossy().into_owned())
        .unwrap_or_else(|| "spray".to_owned())
}
