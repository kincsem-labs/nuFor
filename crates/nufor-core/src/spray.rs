//! the Lagrangian liquid-injection (droplet) lane.
//!
//! this module carries a dilute spray as point particles: each parcel holds
//! a position, a velocity, a diameter and a liquid temperature, and obeys a
//! zero-dimensional ODE against the gas cell it sits in. the evaporation is
//! the classical square law of Godsave and Spalding,
//!
//! ```text
//! d^2(t) = d0^2 - K t,      mdot = (pi/4) rho_l K d
//! ```
//!
//! with the burning-rate constant K carrying the Spalding transfer number
//! that folds the Stefan-flow blowing correction in,
//!
//! ```text
//! K = 8 (D_G rho_G / rho_l) ln(1 + B_M),   B_M = (Y_s - Y_inf) / (1 - Y_s)
//! ```
//!
//! which reproduces the differential mass-loss form above exactly. the
//! breakup model is the Taylor Analogue Breakup of O'Rourke and Amsden: one
//! auxiliary oscillator coordinate per parcel, the distortion y, driven by
//! the relative velocity and breaking when it crosses unity.
//!
//! the two-way coupling to the gas composes onto the blown-in film's
//! deposit-loop surface: the evaporating vapor enters the cell as a per-cell
//! mass, energy and species source rate, the same pattern the film deposit
//! uses. the momentum (drag) exchange is NOT composed here; the conservation
//! update carries no momentum source and the film deposit loop writes
//! density, energy and species only, so a droplet drag source is a new
//! surface this lane does not ship. that gap is stated plainly, not papered
//! over.
//!
//! the lane is dilute point-particle: no droplet collision, coalescence, or
//! turbulence modulation, and no droplet flame-sheet structure distinct from
//! the finite-rate gas chemistry.

use crate::error::Error;

/// the liquid fuel's properties, held constant across the droplet's life.
///
/// the d^2-law and the TAB model both assume constant liquid properties; a
/// large property swing across the flame is an honest limit of the lane and
/// is stated, not modelled.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct LiquidFuel {
    /// liquid density, kg/m3.
    pub rho_l: f64,
    /// latent heat of vaporization, J/kg.
    pub latent_heat: f64,
    /// liquid specific heat at constant pressure, J/(kg K). the transient
    /// heating control uses it to advance the droplet's own temperature; the
    /// quasi-steady reference never reads it.
    pub cp_l: f64,
    /// surface tension, N/m. drives the TAB restoring force.
    pub surface_tension: f64,
    /// liquid viscosity, Pa s. drives the TAB damping.
    pub viscosity_l: f64,
    /// molar mass, kg/mol. converts the surface mass fraction to the Spalding
    /// number when the case specifies a surface temperature instead.
    pub molar_mass: f64,
    /// the boiling (surface) temperature, K. the quasi-steady reference holds
    /// the droplet surface here; the transient control starts colder.
    pub boiling_temperature: f64,
}

impl LiquidFuel {
    /// reject a non-physical fuel: every property must be positive and finite.
    pub fn validate(&self) -> Result<(), Error> {
        for v in [
            self.rho_l,
            self.latent_heat,
            self.cp_l,
            self.surface_tension,
            self.viscosity_l,
            self.molar_mass,
            self.boiling_temperature,
        ] {
            if !v.is_finite() || v <= 0.0 {
                return Err(Error::InvalidArgs);
            }
        }
        Ok(())
    }
}

/// the gas state a droplet reads, in primitives.
///
/// the composed lane fills this from a cell's conserved state through the
/// conserved-to-primitive map and the lane closure; the zero-dimensional
/// reference case fills it from a held-fixed state directly. the droplet ODE
/// reads only this, so cell size never enters the d^2-law gate.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct GasState {
    /// gas density, kg/m3.
    pub rho_g: f64,
    /// gas temperature, K.
    pub t_g: f64,
    /// gas pressure, Pa.
    pub p: f64,
    /// gas velocity components, m/s. the drag and the TAB forcing read the
    /// relative velocity against these.
    pub u: f64,
    pub v: f64,
    /// the gas-phase mass diffusivity of fuel vapour into the gas, m2/s.
    /// enters K through the Spalding/Godsave transfer.
    pub diffusivity: f64,
    /// the fuel vapour mass fraction far from the droplet. a droplet burning
    /// in pure oxidizer sits at zero; a droplet in its own vapour sits higher.
    pub y_fuel_inf: f64,
}

impl GasState {
    /// reject a non-physical gas state.
    pub fn validate(&self) -> Result<(), Error> {
        if !self.rho_g.is_finite()
            || self.rho_g <= 0.0
            || !self.t_g.is_finite()
            || self.t_g <= 0.0
            || !self.p.is_finite()
            || self.p < 0.0
            || !self.diffusivity.is_finite()
            || self.diffusivity < 0.0
            || !self.y_fuel_inf.is_finite()
            || !(0.0..=1.0).contains(&self.y_fuel_inf)
        {
            return Err(Error::InvalidArgs);
        }
        Ok(())
    }

    /// the speed of the gas, m/s.
    pub fn speed(&self) -> f64 {
        (self.u * self.u + self.v * self.v).sqrt()
    }
}

/// one Lagrangian parcel: a point-particle droplet.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Parcel {
    /// position, m.
    pub x: f64,
    pub y: f64,
    /// velocity, m/s.
    pub vx: f64,
    pub vy: f64,
    /// diameter, m. the d^2-law shrinks this.
    pub d: f64,
    /// the droplet's own (bulk liquid) temperature, K. the quasi-steady
    /// reference holds it at the boiling point; the transient control lets it
    /// heat up, which violates the quasi-steady assumption on purpose.
    pub t_l: f64,
    /// the parcel's mass, kg. carried beside the diameter so the mass and
    /// diameter records can be checked against each other.
    pub mass: f64,
    /// the TAB distortion coordinate y (dimensionless equator displacement).
    /// breakup fires when this crosses one.
    pub tab_y: f64,
    /// the TAB distortion rate dy/dt, 1/s.
    pub tab_ydot: f64,
    /// whether this parcel has broken up (a flag, not a removal: the lane is
    /// dilute and the note claims no breakup gate, so the flag records the
    /// event without fragmenting the parcel here).
    pub broken: bool,
}

impl Parcel {
    /// a new parcel of diameter `d` at rest at the origin, at the fuel's
    /// boiling temperature, undistorted.
    pub fn new(fuel: &LiquidFuel, d: f64, x: f64, y: f64) -> Result<Self, Error> {
        fuel.validate()?;
        if !d.is_finite() || d <= 0.0 {
            return Err(Error::InvalidArgs);
        }
        let mass = std::f64::consts::PI / 6.0 * fuel.rho_l * d * d * d;
        Ok(Parcel {
            x,
            y,
            vx: 0.0,
            vy: 0.0,
            d,
            t_l: fuel.boiling_temperature,
            mass,
            tab_y: 0.0,
            tab_ydot: 0.0,
            broken: false,
        })
    }

    /// the parcel's mass from its diameter, kg.
    pub fn mass_of(fuel: &LiquidFuel, d: f64) -> f64 {
        std::f64::consts::PI / 6.0 * fuel.rho_l * d * d * d
    }

    /// the diameter squared, m2. the d^2-law gate regresses this against t.
    pub fn d_squared(&self) -> f64 {
        self.d * self.d
    }
}

/// the Spalding transfer number that folds the Stefan-flow blowing
/// correction into the burning-rate constant (Spalding 1953).
///
/// `y_s` is the fuel vapour mass fraction at the droplet surface, `y_inf`
/// the free-stream value. the denominator `1 - y_s` is the blowing correction.
pub fn spalding_transfer_number(y_s: f64, y_inf: f64) -> f64 {
    let denom = 1.0 - y_s;
    if denom <= 0.0 {
        // the surface is pure fuel vapour: the transfer number diverges. clamp
        // to a large finite value so K stays finite rather than infinite.
        return 1.0e12;
    }
    (y_s - y_inf) / denom
}

/// the Godsave/Spalding burning-rate constant K, m2/s.
///
/// K = 8 (D_G rho_G / rho_l) ln(1 + B_M). the factor 8 is the classical
/// sphere-law coefficient: substituting K into the note's differential form
/// mdot = (pi/4) rho_l K d and equating it to the Stefan-flow sphere law
/// mdot = 2 pi rho_G D_G d ln(1 + B_M) gives d(d^2)/dt = -K with exactly this
/// K, so the note's two equations and the classical sphere law agree. the
/// derivation is recorded in the case provenance.
pub fn burning_rate_constant(fuel: &LiquidFuel, gas: &GasState, y_surface: f64) -> f64 {
    let b_m = spalding_transfer_number(y_surface, gas.y_fuel_inf);
    8.0 * gas.diffusivity * gas.rho_g / fuel.rho_l * (1.0 + b_m).ln()
}

/// the d^2-law mass-loss rate mdot = (pi/4) rho_l K d, kg/s, from the
/// burning-rate constant K the case uses.
///
/// this is the differential form the gate re-derives: at fixed K the mass
/// loss scales with the diameter. the caller supplies K (the closure
/// [`burning_rate_constant`], possibly scaled by a stated perturbation factor
/// for the K-perturbation control), so the rate and the integrator read the
/// same K.
pub fn mass_loss_rate_from_k(fuel: &LiquidFuel, k: f64, d: f64) -> f64 {
    std::f64::consts::PI / 4.0 * fuel.rho_l * k * d
}

/// the d^2-law mass-loss rate from the gas-state closure, kg/s.
pub fn mass_loss_rate(fuel: &LiquidFuel, gas: &GasState, y_surface: f64, d: f64) -> f64 {
    let k = burning_rate_constant(fuel, gas, surface_fuel_fraction(y_surface));
    mass_loss_rate_from_k(fuel, k, d)
}

/// the surface fuel vapour mass fraction the Spalding number reads.
///
/// the composed lane derives it from the droplet surface temperature and the
/// gas pressure; the zero-dimensional reference supplies it directly. this
/// helper keeps the fraction inside the open interval the Spalding number
/// needs, since a surface fraction of one would diverge the transfer number.
pub fn surface_fuel_fraction(y_ref: f64) -> f64 {
    y_ref.clamp(0.0, 0.999_999)
}

/// the result of stepping one parcel's evaporation.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct EvaporationStep {
    /// the mass the parcel lost this step, kg (non-negative).
    pub dm: f64,
    /// the mass-loss rate at the start of the step, kg/s.
    pub mdot: f64,
    /// the burning-rate constant the step used, m2/s.
    pub k: f64,
}

/// advance one parcel's evaporation over `dt` under the d^2-law.
///
/// the caller supplies the burning-rate constant `k` (the closure
/// [`burning_rate_constant`], optionally scaled by a stated perturbation
/// factor), so the rate the integrator uses and the rate the gate re-derives
/// are the same number.
///
/// the quasi-steady path (`transient_heating = false`) holds the droplet at
/// the boiling point, so K is constant and d^2 falls exactly linearly: the
/// closed form the reference gate checks against. the transient path lets the
/// liquid heat up from its initial temperature toward the boiling point
/// before evaporation begins, which violates the quasi-steady assumption and
/// makes the early-time d^2 deviate from linear: the sensitivity control.
///
/// the heat-up model is a parameter-free energy balance, not a validated
/// transient-heating closure: the convective power the quasi-steady law would
/// spend on latent heat (mdot times L) is redirected into the liquid's
/// sensible heat while the droplet is below its boiling point. it is a
/// sensitivity probe, and the provenance says so.
///
/// the quasi-steady integration is the exact d^2 update (the closed form, so
/// the gate's residual is integrator round-off, not scheme error); the
/// transient heat-up is an explicit step on the liquid temperature.
pub fn step_evaporation(
    fuel: &LiquidFuel,
    parcel: &mut Parcel,
    k: f64,
    dt: f64,
    transient_heating: bool,
) -> Result<EvaporationStep, Error> {
    fuel.validate()?;
    if !dt.is_finite() || dt < 0.0 || !k.is_finite() || k < 0.0 {
        return Err(Error::InvalidArgs);
    }
    let mdot = mass_loss_rate_from_k(fuel, k, parcel.d);

    if transient_heating && parcel.t_l < fuel.boiling_temperature {
        // finite liquid heat-up: the convective power the quasi-steady law
        // would spend on latent heat instead raises the liquid temperature.
        // dT/dt = mdot L / (m cp_l) = (3/2) K L / (d^2 cp_l), which is the
        // latent power over the liquid heat capacity. no mass is lost while
        // the droplet is cold, so its d^2 stays at d0^2 and the early-time
        // record deviates from the linear closed form: the control bites.
        let d2 = parcel.d_squared().max(1.0e-30);
        let dt_heat = 1.5 * k * fuel.latent_heat * dt / (d2 * fuel.cp_l);
        parcel.t_l = (parcel.t_l + dt_heat).min(fuel.boiling_temperature);
        return Ok(EvaporationStep {
            dm: 0.0,
            mdot: 0.0,
            k,
        });
    }

    // the quasi-steady d^2 update: d^2_new = d^2 - K dt, exact. the mass loss
    // follows from the diameter, so the mass and diameter records agree.
    let d2_new = (parcel.d_squared() - k * dt).max(0.0);
    let d_new = d2_new.sqrt();
    let mass_new = Parcel::mass_of(fuel, d_new);
    let dm = (parcel.mass - mass_new).max(0.0);
    parcel.d = d_new;
    parcel.mass = mass_new;
    parcel.t_l = fuel.boiling_temperature;
    Ok(EvaporationStep { dm, mdot, k })
}

/// the TAB constants of O'Rourke and Amsden (1987), as transcribed in the
/// production TAB implementations. C_F is the external-force coefficient,
/// C_k the restoring (spring) coefficient, C_d the damping coefficient, and
/// C_b the critical-amplitude coefficient that sets the breakup threshold at
/// a distortion of one.
pub const TAB_C_F: f64 = 1.0 / 3.0;
pub const TAB_C_K: f64 = 8.0;
pub const TAB_C_D: f64 = 5.0;
pub const TAB_C_B: f64 = 0.5;

/// the TAB distortion oscillator for one parcel over `dt`.
///
/// the equation is the damped, forced harmonic oscillator of the Taylor
/// analogy,
///
/// ```text
/// d^2y/dt^2 + (C_d mu_l / (rho_l a^2)) dy/dt + (C_k sigma / (rho_l a^3)) y
///          = (C_F / C_b) (rho_g / rho_l) u_rel^2 / a^2
/// ```
///
/// with `a` the parcel radius and `u_rel` the relative velocity. the parcel
/// breaks when the distortion crosses one (`y > 1`), the critical amplitude
/// the O'Rourke-Amsden model sets. the integration is an explicit velocity
/// -Verlet-style step; the oscillator is auxiliary, so its integrator error
/// does not enter the d^2-law gate.
pub fn step_tab(
    fuel: &LiquidFuel,
    gas: &GasState,
    parcel: &mut Parcel,
    dt: f64,
) -> Result<bool, Error> {
    fuel.validate()?;
    gas.validate()?;
    if !dt.is_finite() || dt < 0.0 {
        return Err(Error::InvalidArgs);
    }
    let a = (parcel.d / 2.0).max(1.0e-12);
    let u_rel_x = parcel.vx - gas.u;
    let u_rel_y = parcel.vy - gas.v;
    let u_rel_sq = u_rel_x * u_rel_x + u_rel_y * u_rel_y;

    let forcing = (TAB_C_F / TAB_C_B) * (gas.rho_g / fuel.rho_l) * u_rel_sq / (a * a);
    let spring = TAB_C_K * fuel.surface_tension / (fuel.rho_l * a * a * a);
    let damping = TAB_C_D * fuel.viscosity_l / (fuel.rho_l * a * a);

    // explicit step on (y, ydot): accelerate, then advance.
    let accel = forcing - spring * parcel.tab_y - damping * parcel.tab_ydot;
    parcel.tab_ydot += accel * dt;
    parcel.tab_y += parcel.tab_ydot * dt;

    let broke = parcel.tab_y > 1.0;
    if broke {
        parcel.broken = true;
    }
    Ok(broke)
}

/// the per-cell source rates the evaporating vapor deposits into the gas.
///
/// this mirrors the blown-in film's deposit surface: a mass rate, an energy
/// rate and a species rate per cell, which the composed lane adds to the
/// conserved state and the species field. the momentum (drag) exchange is
/// deliberately absent: the conservation update carries no momentum source,
/// so composing a drag source is a new surface this lane does not ship.
#[derive(Clone, Debug, Default)]
pub struct SpraySources {
    /// the vapor's mass rate into each cell, kg/s.
    pub mass_rate: Vec<f64>,
    /// the vapor's energy rate into each cell, W. the latent heat the gas
    /// pays to vaporize the liquid, plus the vapor's sensible enthalpy.
    pub energy_rate: Vec<f64>,
    /// the vapor's species mass rate into each cell, kg/s per species.
    pub species_rate: Vec<Vec<f64>>,
    /// the total liquid mass the parcels lost over the march, kg. the
    /// burn-out gate checks this against the vapor the gas gained.
    pub vapor_mass_total: f64,
}

impl SpraySources {
    /// a zeroed source set over `n` cells and `ns` species.
    pub fn zero(n: usize, ns: usize) -> Self {
        SpraySources {
            mass_rate: vec![0.0; n],
            energy_rate: vec![0.0; n],
            species_rate: vec![vec![0.0; n]; ns],
            vapor_mass_total: 0.0,
        }
    }
}

/// deposit one parcel's evaporation into a cell's source rates.
///
/// `cell` is the owning cell index, `dm` the mass the parcel lost this step
/// (kg), `species` the species index the vapor enters as, `n_species` the
/// mechanism width, and `energy` the energy the parcel hands the gas this
/// step (J). the rates are per second, so the caller multiplies by `dt`
/// when it applies them, exactly as the film deposit does.
pub fn deposit(
    sources: &mut SpraySources,
    cell: usize,
    dm: f64,
    energy: f64,
    species: usize,
    dt: f64,
) {
    if dt <= 0.0 || cell >= sources.mass_rate.len() {
        return;
    }
    let rate = dm / dt;
    sources.mass_rate[cell] += rate;
    sources.energy_rate[cell] += energy / dt;
    if species < sources.species_rate.len() {
        sources.species_rate[species][cell] += rate;
    }
    sources.vapor_mass_total += dm;
}

/// apply a spray's per-cell source rates to the gas, composing onto the
/// blown-in film's deposit-loop surface.
///
/// this mirrors `combustion_viscous_axi`'s film deposit exactly: the rates
/// are per second, so multiplying by `dt` gives the amounts that entered the
/// cell; the state's density and energy are volumetric, so the amounts divide
/// by the cell's volume; and the species enter as mass, shifting the cell's
/// composition by the incoming species' mass over the cell's mass. the
/// momentum slots (mx, my) are deliberately NOT touched: the film deposit
/// loop writes density, energy and species only, and the conservation update
/// carries no droplet-drag source, so composing a drag source is a new surface
/// this lane does not ship. that gap is the honest one the method note names.
///
/// `volumes` carries the owning cell volume per cell (the axisymmetric cell
/// volume on an annular grid, the planar cell volume otherwise), so the same
/// function composes onto either lane.
pub fn apply_spray_sources(
    state: &mut crate::state2d::ConservedState2d,
    species: &mut crate::combustion_march::CombustionState,
    sources: &SpraySources,
    volumes: &[f64],
    dt: f64,
) -> Result<(), Error> {
    let n = state.rho.len();
    if state.mx.len() != n
        || state.my.len() != n
        || state.e.len() != n
        || volumes.len() != n
        || sources.mass_rate.len() != n
    {
        return Err(Error::InvalidArgs);
    }
    if !dt.is_finite() || dt < 0.0 {
        return Err(Error::InvalidArgs);
    }
    // a step with no deposited mass is a true no-op: it must leave the gas
    // state and the species field bitwise untouched, so an inert-droplet leg
    // (no evaporation, and no momentum channel either) reproduces the
    // no-injection leg bitwise. the renormalization that follows a deposit is
    // skipped entirely when nothing was deposited, so it cannot churn the
    // composition's last bits on a zero-source step.
    let mut any = false;
    for k in 0..n {
        if sources.mass_rate[k] <= 0.0 {
            continue;
        }
        let volume = volumes[k];
        if volume <= 0.0 {
            continue;
        }
        any = true;
        let dm = sources.mass_rate[k] * dt;
        let de = sources.energy_rate[k] * dt;
        state.rho[k] += dm / volume;
        state.e[k] += de / volume;
        // the species enter as mass: the cell's composition shifts by the
        // incoming species' mass over the cell's mass, which the injection
        // also raises.
        let inverse_mass = 1.0 / (state.rho[k] * volume).max(1.0e-12);
        for (s, rates) in sources.species_rate.iter().enumerate() {
            if s < species.y.len() {
                species.y[s][k] += rates[k] * dt * inverse_mass;
            }
        }
    }
    if any {
        for k in 0..n {
            species.renorm(k);
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    /// a representative liquid fuel: close to a light hydrocarbon.
    fn fuel() -> LiquidFuel {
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

    /// a hot quiescent oxidizer the droplet burns in.
    fn gas() -> GasState {
        GasState {
            rho_g: 1.2,
            t_g: 1200.0,
            p: 1.0e5,
            u: 0.0,
            v: 0.0,
            diffusivity: 2.0e-5,
            y_fuel_inf: 0.0,
        }
    }

    #[test]
    fn fuel_and_gas_reject_nonphysical_states() {
        let mut f = fuel();
        assert!(f.validate().is_ok());
        f.rho_l = -1.0;
        assert!(f.validate().is_err());
        let mut g = gas();
        assert!(g.validate().is_ok());
        g.rho_g = 0.0;
        assert!(g.validate().is_err());
    }

    #[test]
    fn spalding_number_is_the_classical_form() {
        // a droplet in pure oxidizer: B_M = Y_s / (1 - Y_s).
        let b = spalding_transfer_number(0.5, 0.0);
        assert!((b - 1.0).abs() < 1.0e-12, "B_M = {b}");
        // no vapour anywhere: no transfer.
        assert!(spalding_transfer_number(0.0, 0.0).abs() < 1.0e-12);
    }

    #[test]
    fn mass_loss_scales_with_diameter() {
        // the note's differential form: mdot = (pi/4) rho_l K d. at fixed K
        // the mass loss is linear in d.
        let f = fuel();
        let g = gas();
        let y_s = 0.5;
        let d1 = 5.0e-5;
        let m1 = mass_loss_rate(&f, &g, y_s, d1);
        let m2 = mass_loss_rate(&f, &g, y_s, 2.0 * d1);
        assert!((m2 - 2.0 * m1).abs() / m1 < 1.0e-12, "mdot not linear in d");
    }

    #[test]
    fn d2_law_is_linear_with_constant_slope() {
        // the quasi-steady march must reproduce d^2 = d0^2 - K t exactly.
        let f = fuel();
        let g = gas();
        let y_s = 0.5;
        let k = burning_rate_constant(&f, &g, y_s);
        let d0 = 6.0e-5;
        let mut p = Parcel::new(&f, d0, 0.0, 0.0).unwrap();
        let dt = 1.0e-6;
        let n = 500;
        let mut t = 0.0f64;
        for _ in 0..n {
            step_evaporation(&f, &mut p, k, dt, false).unwrap();
            t += dt;
        }
        let d2 = p.d_squared();
        let expected = d0 * d0 - k * t;
        let rel = (d2 - expected).abs() / expected;
        assert!(rel < 1.0e-9, "d^2 drift from the closed form: rel {rel:e}");
    }

    #[test]
    fn k_perturbation_shifts_the_slope_by_the_factor() {
        // the K-perturbation control: marching with k' = f k must give a
        // d^2 slope of minus f k, so the slope shifts by exactly the factor.
        let f = fuel();
        let g = gas();
        let y_s = 0.5;
        let k = burning_rate_constant(&f, &g, y_s);
        let factor = 1.7;
        let d0 = 6.0e-5;
        let mut p = Parcel::new(&f, d0, 0.0, 0.0).unwrap();
        let dt = 1.0e-6;
        let n = 500;
        let t = n as f64 * dt;
        for _ in 0..n {
            step_evaporation(&f, &mut p, k * factor, dt, false).unwrap();
        }
        // the measured slope from the endpoints.
        let measured = (p.d_squared() - d0 * d0) / t;
        let expected = -k * factor;
        let rel = (measured - expected).abs() / expected.abs();
        assert!(rel < 1.0e-9, "perturbed slope {measured} vs {expected}");
    }

    #[test]
    fn transient_heating_delays_evaporation() {
        // the sensitivity control: a cold droplet must NOT follow the
        // quasi-steady law at early time. its d^2 stays at d0^2 while it
        // heats, so it deviates from the linear closed form.
        let f = fuel();
        let g = gas();
        let y_s = 0.5;
        let k = burning_rate_constant(&f, &g, y_s);
        let d0 = 6.0e-5;
        let mut p = Parcel::new(&f, d0, 0.0, 0.0).unwrap();
        p.t_l = 300.0; // cold start
        let dt = 1.0e-6;
        // a short window: the droplet is still heating, so little evaporation.
        for _ in 0..50 {
            step_evaporation(&f, &mut p, k, dt, true).unwrap();
        }
        let d2_transient = p.d_squared();
        let d2_quasi = d0 * d0 - k * (50.0 * dt);
        assert!(
            d2_transient > d2_quasi,
            "transient heating must lag the quasi-steady law: {} vs {}",
            d2_transient,
            d2_quasi
        );
    }

    #[test]
    fn tab_breaks_under_strong_forcing() {
        // a droplet in a fast stream distorts until it breaks.
        let f = fuel();
        let mut g = gas();
        g.u = 200.0; // a strong relative velocity
        let mut p = Parcel::new(&f, 1.0e-4, 0.0, 0.0).unwrap();
        let dt = 1.0e-6;
        let mut broke = false;
        for _ in 0..20000 {
            if step_tab(&f, &g, &mut p, dt).unwrap() {
                broke = true;
                break;
            }
        }
        assert!(broke, "a high-Weber parcel must break under TAB");
        assert!(p.tab_y > 1.0);
    }

    #[test]
    fn tab_is_quiet_in_a_slow_stream() {
        // a droplet at rest in still gas does not distort: no forcing.
        let f = fuel();
        let g = gas();
        let mut p = Parcel::new(&f, 1.0e-4, 0.0, 0.0).unwrap();
        let dt = 1.0e-5;
        for _ in 0..1000 {
            step_tab(&f, &g, &mut p, dt).unwrap();
        }
        assert!(
            p.tab_y.abs() < 1.0e-6,
            "a quiescent parcel must not distort"
        );
        assert!(!p.broken);
    }

    #[test]
    fn deposit_accumulates_rates_and_mass() {
        let mut s = SpraySources::zero(4, 3);
        let dt = 1.0e-4;
        deposit(&mut s, 2, 1.0e-6, 0.4, 1, dt);
        assert!((s.mass_rate[2] - 1.0e-2).abs() < 1.0e-15);
        assert!((s.species_rate[1][2] - 1.0e-2).abs() < 1.0e-15);
        assert!((s.vapor_mass_total - 1.0e-6).abs() < 1.0e-18);
        // other cells and species untouched.
        assert!(s.mass_rate[0].abs() < 1.0e-15);
        assert!(s.species_rate[0][2].abs() < 1.0e-15);
    }

    #[test]
    fn parcel_mass_matches_diameter() {
        let f = fuel();
        let d = 4.0e-5;
        let p = Parcel::new(&f, d, 0.0, 0.0).unwrap();
        let expected = std::f64::consts::PI / 6.0 * f.rho_l * d * d * d;
        assert!((p.mass - expected).abs() / expected < 1.0e-12);
    }
}
