//! typed case.toml schema; strict structs reject unknown keys.

use std::collections::HashMap;

use serde::{Deserialize, Serialize};

/// top-level case file.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct CaseConfig {
    /// must equal the supported schema version.
    pub schema_version: u32,
    pub metadata: Metadata,
    pub physics: Physics,
    pub mesh: Mesh,
    pub initial_condition: InitialCondition,
    pub boundaries: Boundaries,
    pub numerics: Numerics,
    pub time: TimeControl,
    pub output: Output,
    /// immersed analytic body; absent means an empty domain.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub body: Option<BodySection>,
    /// optional damping sponge on the outer edges; soaks up acoustic
    /// energy before it can reflect off the boundaries.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub sponge: Option<SpongeSpec>,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Metadata {
    /// short case name, used in logs and result files.
    pub name: String,
    /// free text: goal, expected result, history.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub description: Option<String>,
    /// manual revision counter for the case definition.
    #[serde(default = "default_case_revision")]
    pub case_revision: u32,
}

fn default_case_revision() -> u32 {
    1
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Physics {
    /// equation set to solve.
    pub equations: Equations,
    /// ratio of specific heats.
    pub gamma: f64,
    /// specific gas constant, J/(kg K).
    pub gas_constant: f64,
    /// unit convention for reported fields.
    #[serde(default)]
    pub unit_system: UnitSystem,
    /// nondimensionalization reference state.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub reference: Option<ReferenceConditions>,
    /// molecular dynamic viscosity, required by the viscous/rans equation
    /// sets (euler ignores it).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub mu: Option<f64>,
    /// thermodynamic closure: perfect gas, equilibrium air, or one of
    /// the park nonequilibrium lanes.
    #[serde(default)]
    pub eos: Eos,
    /// the working gas, by the 5-species park model's composition:
    /// "air" (default) or "n2" (pure nitrogen, the dissociation
    /// gates). park5 reads it for the initial composition.
    #[serde(default = "default_gas", skip_serializing_if = "is_default_gas")]
    pub gas: String,
    /// molecular prandtl number for the heat flux (default 0.72, air).
    #[serde(
        default = "default_prandtl",
        skip_serializing_if = "is_default_prandtl"
    )]
    pub pr: f64,
    /// spalart-allmaras turbulence settings, required when equations is
    /// rans_2d_sa.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub turbulence: Option<Turbulence>,
    /// isothermal wall temperature (K) for the viscous wall boundary;
    /// omitted or non-positive means the adiabatic wall. the stagnation
    /// heating figures use a cold wall because the published entry
    /// correlations (fay-riddell) are posed at a fixed wall temperature.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub wall_temperature: Option<f64>,
    /// the wall's grey-body emissivity for radiative heat exchange.
    ///
    /// a wall at 3690 k sees the chamber overwhelmingly through
    /// radiation: the blackbody flux at that temperature is 10.5 mw per
    /// square metre, while the fourier conduction through a near-wall
    /// cell is a small fraction of that. omitting this, or setting it
    /// to zero, leaves the wall with conduction only, which exchanges
    /// far less heat than a real chamber wall and cannot move the
    /// flow. one means a black wall.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub wall_emissivity: Option<f64>,
    /// the wall's film heat-transfer coefficient in w per square metre
    /// kelvin. this is the actively-cooled regime: the coolant flowing
    /// through the wall's channels takes energy from the gas at a rate
    /// set by the film coefficient and the gas-to-wall temperature
    /// difference. omitting this leaves the film out and the wall
    /// radiates only.
    ///
    /// this coefficient is the GAS-SIDE resistance of the film. the
    /// coolant's own capacity rate, set by
    /// `wall_coolant_mass_flux` and `wall_coolant_capacity`, is the
    /// second resistance, and the two in series bound the duty the
    /// wall can draw.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub wall_film_coefficient: Option<f64>,

    /// the regenerative coolant's mass flux through the wall, in kg per
    /// square metre second.
    ///
    /// this coolant stays inside the wall's passages. it takes energy
    /// from the wall and leaves by the chamber's own circuit, so it
    /// changes the chamber's ENERGY balance and not its mass balance.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub wall_coolant_mass_flux: Option<f64>,
    /// the regenerative coolant's specific heat capacity, in j per
    /// kilogram kelvin.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub wall_coolant_capacity: Option<f64>,
    /// the regenerative coolant's inlet temperature, in k.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub wall_coolant_temperature: Option<f64>,
    /// the wall liner's thickness in metres.
    ///
    /// the liner's conduction stands in series between the gas-side
    /// film and the coolant's capacity rate, so a thicker liner lowers
    /// the duty the wall draws and runs its inner surface hotter.
    /// omitting this leaves the wall without a liner.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub wall_liner_thickness: Option<f64>,
    /// the wall liner's conductivity in w per metre kelvin.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub wall_liner_conductivity: Option<f64>,
    /// the blowing-in film's mass flux into the chamber, in kg per
    /// square metre second.
    ///
    /// unlike the regenerative coolant, this one CROSSES the wall into
    /// the gas. the chamber's mass balance carries it, and the gas's
    /// composition and enthalpy change with it.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub wall_film_injection_mass_flux: Option<f64>,
    /// the blowing-in coolant's inlet temperature, in k.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub wall_film_injection_temperature: Option<f64>,
    /// the blowing-in coolant's composition: "h2", "o2", "n2", "water",
    /// or "stoich" for the unburned stoichiometric charge.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub wall_film_injection_composition: Option<String>,
    /// the axisymmetric wall's representation: "mask" (the staircase,
    /// a cell is solid when its centre is inside the body) or "cut"
    /// (the wall is resolved by real apertures, each cell cut against
    /// the body's exact signed distance function). the staircase
    /// quantises the throat's area to whole radial rows, so the
    /// choked pressure pays for it; the cut-cell representation gives
    /// the throat an area that does not depend on where the wall falls
    /// against the grid. "cut" needs a signed-distance body and it
    /// costs more per step.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub wall_representation: Option<String>,
    /// which areas the quasi1d seed walks: "mesh" (the axisymmetric
    /// lane's default, the staircase's own annular areas) or "contour"
    /// (the polygon body's true smooth area). the mesh areas are the
    /// capacity the discretised flow really has, but they quantise the
    /// throat to whole radial rows, and a seed built on a quantised
    /// throat hands the marching flow an inception state that already
    /// owes the geometry's area error. "contour" seeds the flow from the
    /// geometry the case actually draws.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub quasi1d_seed_areas: Option<String>,
    /// catalytic wall recombination for the park5 viscous lane:
    /// "none" (dY/dn = 0 at the wall, the default) or "full" (the wall
    /// composition is the equilibrium value at the wall temperature;
    /// atoms recombine on contact and deposit their formation
    /// enthalpy). the definitions follow the production codes' wall
    /// options (LAURA jtype 0 / fully-catalytic; DPLR icatmd 0 / 2).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub catalytic_wall: Option<String>,
    /// the accommodation coefficient of a partially catalytic wall:
    /// the fraction of the atoms that reach the wall and recombine
    /// there, in [0, 1]. only read when `catalytic_wall = "partial"`,
    /// where the wall composition blends the near-wall composition with
    /// the equilibrium one at this fraction.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub catalytic_efficiency: Option<f64>,
    /// the chemistry mechanism the reacting lane runs: "li2004-h2"
    /// (the default nine-species hydrogen set) or "gri30" (the
    /// fifty-three-species methane set). omitted means "li2004-h2".
    /// "gri30" needs `eos = "combustion"`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub mechanism: Option<String>,
    /// combustion chemistry toggle: "on" (the default) runs the
    /// operator-split reaction substep each step; "off" freezes the
    /// composition so a cold-flow case pays nothing for the mechanism.
    /// only read when `eos = "combustion"`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub chemistry: Option<String>,
    /// the composition the case injects, as mass fractions by species
    /// name ("H2", "O2", "H2O", "OH", "H", "O", "HO2", "H2O2", "N2").
    /// omitted means the stoichiometric unburned h2/o2 fill. a
    /// chamber case injects the burned composition here, so the
    /// injection face carries the equilibrium gas rather than the
    /// premix.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub injection: Option<HashMap<String, f64>>,
    /// optional feed-tank block: couples the chamber's reservoir-inflow
    /// face to a lumped tank blowdown (`nufor_core::feed_system::TankFeed`)
    /// so the injected stagnation state decays as the tank drains. absent
    /// means a constant reservoir, the historic behaviour.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub tank_feed: Option<TankFeedSpec>,
    /// the Lagrangian liquid-injection (droplet) spray block: a dilute
    /// point-particle carrier that evaporates on the Godsave/Spalding d^2
    /// law and composes the vapor's mass, energy and species onto the
    /// gas (`nufor_core::spray`). absent means no spray, the historic
    /// behaviour. the lane rides the axisymmetric combustion march only.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub spray: Option<SpraySpec>,
}

impl Physics {
    /// the mechanism the case runs: the named one, or the default
    /// nine-species hydrogen set when the case names none.
    pub fn mechanism_name(&self) -> &str {
        self.mechanism.as_deref().unwrap_or("li2004-h2")
    }

    /// the semantic problems with the mechanism selection; empty means
    /// the selection is legal.
    pub fn mechanism_problems(&self) -> Vec<String> {
        let mut problems = Vec::new();
        let Some(mechanism) = self.mechanism.as_deref() else {
            return problems;
        };
        match mechanism {
            "li2004-h2" => {}
            "gri30" => {
                if self.eos != Eos::Combustion {
                    problems.push(
                        "physics.mechanism \"gri30\" requires physics.eos = \"combustion\""
                            .to_owned(),
                    );
                }
            }
            other => problems.push(format!(
                "physics.mechanism must be \"li2004-h2\" or \"gri30\" (got \"{other}\")"
            )),
        }
        problems
    }
}

/// the feed-tank stanza of a chamber case. temperatures and pressures are
/// held until the first coupled step, so an unfed reservoir is exactly the
/// old fixed-stagnation path.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct TankFeedSpec {
    /// tank volume, m3.
    pub volume: f64,
    /// initial propellant-vapor density in the tank, kg/m3.
    pub rho0: f64,
    /// initial tank temperature, k.
    pub t0: f64,
    /// polytropic index of the discharge (1 isothermal, gamma adiabatic).
    #[serde(default = "default_polytrope")]
    pub polytrope: f64,
    /// vapor gas constant, j/(kg k).
    pub r_gas: f64,
    /// vapor ratio of specific heats (defaults to the case gamma).
    #[serde(default)]
    pub gamma: Option<f64>,
}

fn default_polytrope() -> f64 {
    1.0
}

/// the coupling mode of a spray block.
///
/// - `inject`: the full two-way coupling — parcels evaporate on the d^2
///   law and the vapor composes onto the gas (mass, energy, species).
/// - `inert`: parcels are carried but do not evaporate. the momentum
///   (drag) channel still couples: a parcel with an injection velocity
///   relative to the gas feels drag and pushes the gas, so the inert leg
///   diverges from `no-inject` through momentum alone (the two-way
///   coupling the method note scoped).
/// - `off`: the block is present but no parcels ride. the march is
///   bitwise identical to a case with no spray block at all.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default, Serialize, Deserialize)]
pub enum SprayMode {
    #[default]
    #[serde(rename = "inject")]
    Inject,
    #[serde(rename = "inert")]
    Inert,
    #[serde(rename = "off")]
    Off,
}

/// the liquid-injection (droplet) spray block of a case.
///
/// the lane is the Lagrangian point-particle carrier of
/// `nufor_core::spray` (#67): each parcel holds a position, a diameter
/// and a liquid temperature, evaporates on the Godsave/Spalding d^2 law
/// with the TAB breakup oscillator, and the vapor composes onto the gas
/// through the blown-in film's deposit-loop surface (`apply_spray_sources`).
/// the momentum (drag) exchange composes through the per-cell momentum
/// source rates: the parcel feels Schiller-Naumann drag against the gas's
/// relative velocity, the gas receives the equal-and-opposite impulse, and
/// the evaporating vapor carries its momentum with it. the momentum
/// closure (parcel-side vs gas-side change) is the gate's receipt.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct SpraySpec {
    /// the coupling mode (see [`SprayMode`]). default `inject`.
    #[serde(default)]
    pub mode: SprayMode,
    /// initial droplet diameter, m.
    pub d0_m: f64,
    /// the number of parcels on the injection lattice. the lattice is the
    /// integer-square-root column count times itself, so a case that asks
    /// for a non-square count gets the largest square lattice that fits;
    /// the receipt reports the count that actually rode.
    pub n_parcels: usize,
    /// the gas-phase mass diffusivity of fuel vapour into the gas, m2/s.
    /// enters the burning-rate constant K through the Spalding transfer.
    pub diffusivity_m2_s: f64,
    /// the gas-phase dynamic viscosity, Pa s. the droplet drag force the
    /// two-way coupling composes onto the gas reads it (Schiller-Naumann
    /// drag with the Stokes creeping-flow limit). the lane carries no gas
    /// transport model, so the case states the value it marches with.
    pub gas_viscosity_pa_s: f64,
    /// the injection speed every parcel is seeded with, m/s, along +x.
    /// zero (the default) seeds the lattice at rest against the gas. a
    /// quiescent chamber with parcels at rest has no relative velocity and
    /// therefore no drag; a case that wants the momentum channel exercised
    /// seeds an injection velocity.
    #[serde(default, skip_serializing_if = "is_default_injection_velocity")]
    pub injection_velocity_m_s: f64,
    /// the fuel vapour mass fraction at the droplet surface. the Spalding
    /// transfer number reads it; it must stay below one (the surface is
    /// not pure fuel vapour, or the transfer number diverges).
    pub y_surface: f64,
    /// the mechanism species the vapor enters as, by name ("H2" by
    /// default, so the vapor burns through the hydrogen mechanism the
    /// chamber already runs).
    #[serde(
        default = "default_vapor_species",
        skip_serializing_if = "is_default_vapor_species"
    )]
    pub vapor_species: String,
    /// the liquid fuel's properties, held constant across the droplet's
    /// life (the d^2-law and TAB both assume constant properties).
    pub fuel: SprayFuelSpec,
}

fn default_vapor_species() -> String {
    "H2".to_string()
}

fn is_default_vapor_species(s: &str) -> bool {
    s == "H2"
}

fn is_default_injection_velocity(v: &f64) -> bool {
    *v == 0.0
}

/// the liquid fuel's properties of a spray block.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct SprayFuelSpec {
    /// liquid density, kg/m3.
    pub rho_l: f64,
    /// latent heat of vaporization, J/kg.
    pub latent_heat: f64,
    /// liquid specific heat at constant pressure, J/(kg K).
    pub cp_l: f64,
    /// surface tension, N/m. drives the TAB restoring force.
    pub surface_tension: f64,
    /// liquid viscosity, Pa s. drives the TAB damping.
    pub viscosity_l: f64,
    /// molar mass, kg/mol.
    pub molar_mass: f64,
    /// the boiling (surface) temperature, K.
    pub boiling_temperature: f64,
}

impl SpraySpec {
    /// the semantic problems with the spray block; empty means legal.
    ///
    /// every droplet quantity must be positive and finite, the surface
    /// vapour fraction must stay below one (the Spalding transfer
    /// number diverges at one), and the fuel's seven properties must
    /// all be positive and finite, mirroring
    /// `nufor_core::spray::LiquidFuel::validate`. the lane rejects a
    /// case that would silently mis-evaporate rather than clamping it.
    pub fn problems(&self) -> Vec<String> {
        let mut problems = Vec::new();
        if !self.d0_m.is_finite() || self.d0_m <= 0.0 {
            problems.push(format!(
                "physics.spray.d0_m must be a positive finite diameter in metres (got {})",
                self.d0_m
            ));
        }
        if self.n_parcels == 0 {
            problems.push("physics.spray.n_parcels must be >= 1".to_owned());
        }
        if !self.diffusivity_m2_s.is_finite() || self.diffusivity_m2_s <= 0.0 {
            problems.push(format!(
                "physics.spray.diffusivity_m2_s must be a positive finite diffusivity in m2/s \
                 (got {})",
                self.diffusivity_m2_s
            ));
        }
        if !self.gas_viscosity_pa_s.is_finite() || self.gas_viscosity_pa_s <= 0.0 {
            problems.push(format!(
                "physics.spray.gas_viscosity_pa_s must be a positive finite gas viscosity in Pa s \
                 (got {}); the droplet drag force divides through by it",
                self.gas_viscosity_pa_s
            ));
        }
        if !self.injection_velocity_m_s.is_finite() || self.injection_velocity_m_s < 0.0 {
            problems.push(format!(
                "physics.spray.injection_velocity_m_s must be finite and non-negative (got {})",
                self.injection_velocity_m_s
            ));
        }
        if !self.y_surface.is_finite() || self.y_surface < 0.0 || self.y_surface >= 1.0 {
            problems.push(format!(
                "physics.spray.y_surface must be finite and in [0, 1) (got {}); the surface is \
                 not pure fuel vapour, or the Spalding transfer number diverges",
                self.y_surface
            ));
        }
        if self.vapor_species.trim().is_empty() {
            problems.push("physics.spray.vapor_species must name a mechanism species".to_owned());
        }
        self.fuel.problems("physics.spray.fuel", &mut problems);
        problems
    }
}

impl SprayFuelSpec {
    /// the semantic problems with the fuel's seven properties; every one
    /// must be positive and finite. the prefix names the stanza the
    /// problems are reported under.
    fn problems(&self, prefix: &str, problems: &mut Vec<String>) {
        for (name, value) in [
            ("rho_l", self.rho_l),
            ("latent_heat", self.latent_heat),
            ("cp_l", self.cp_l),
            ("surface_tension", self.surface_tension),
            ("viscosity_l", self.viscosity_l),
            ("molar_mass", self.molar_mass),
            ("boiling_temperature", self.boiling_temperature),
        ] {
            if !value.is_finite() || value <= 0.0 {
                problems.push(format!(
                    "{prefix}.{name} must be positive and finite (got {value})"
                ));
            }
        }
    }
}

/// the sa turbulence block of a rans_2d_sa case.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Turbulence {
    /// freestream modified viscosity nu_tilde; the convention is 3*nu.
    pub nu_tilde_inf: f64,
    /// turbulent prandtl number for the eddy heat flux (default 0.9).
    #[serde(
        default = "default_prandtl_t",
        skip_serializing_if = "is_default_prandtl_t"
    )]
    pub pr_t: f64,
    /// how the sa production shear samples the velocity field. default
    /// ("off") reproduces every existing march bit for bit; "even_odd"
    /// filters the samples feeding the production shear (see below).
    #[serde(default, skip_serializing_if = "SaProductionFilter::is_default")]
    pub sa_production_filter: SaProductionFilter,
}

/// the sa production-shear sampler selection of a rans_2d_sa case.
///
/// the collocated centered fv pair admits a parity-selective discrete mode
/// (the near-wall u+ checkerboard, documented in
/// docs/research/uplus-checkerboard.md): the sa production term, evaluated
/// from centered differences of the alternating u itself, regenerates the
/// mode in phase and self-excites it from round off. the filter is keyed to
/// break that feedback inside the sa source sampling only:
///
/// - "off": bare centered velocity (historical numerics, default).
/// - "even_odd": one binomial wall-normal filtering step,
///   `u_j + (u_{j-1} - 2 u_j + u_{j+1}) / 4`, on the velocity samples that
///   enter the production shear before the vorticity stencil. its fourier
///   transfer cos^2(theta/2) is exactly zero at the nyquist (alternating)
///   wavenumber and one at zero, so the diagnosed mode is annihilated while
///   constants, linear ramps, and the resolved mean shear survive. bounded:
///   the operator never amplifies.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default, Serialize, Deserialize)]
pub enum SaProductionFilter {
    #[default]
    #[serde(rename = "off")]
    Off,
    #[serde(rename = "even_odd")]
    EvenOdd,
}

impl SaProductionFilter {
    fn is_default(&self) -> bool {
        *self == Self::Off
    }
}

fn default_gas() -> String {
    "air".to_string()
}

fn is_default_gas(g: &str) -> bool {
    g == "air"
}

fn default_prandtl() -> f64 {
    0.72
}

fn default_prandtl_t() -> f64 {
    0.9
}

fn is_default_prandtl(v: &f64) -> bool {
    *v == 0.72
}

fn is_default_prandtl_t(v: &f64) -> bool {
    *v == 0.9
}

/// thermodynamic closure for the compressible equation sets.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize, Default)]
pub enum Eos {
    /// constant gamma, constant R (the classical closure).
    #[default]
    #[serde(rename = "perfect")]
    Perfect,
    /// equilibrium air curve fits: p, T, a as functions of (rho, e).
    #[serde(rename = "eqair")]
    EqAir,
    /// park two-temperature: perfect-gas n2 fluxes with a live
    /// vibrational energy field (landau-teller relaxation).
    #[serde(rename = "park2t")]
    Park2t,
    /// park 5-species finite-rate chemistry: mass-fraction fields
    /// with advective transport and the park-1990 reaction set
    /// (forward rates plus equilibrium constants for the backward
    /// direction). inviscid cartesian only for now.
    #[serde(rename = "park5")]
    Park5,
    /// h2/o2 combustion: the li 2004 9-species reaction set with
    /// nasa-7 thermochemistry, advected mass fractions and an
    /// operator-split chemistry substep. inviscid cartesian only.
    #[serde(rename = "combustion")]
    Combustion,
}

#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Equations {
    #[serde(rename = "euler_1d")]
    Euler1d,
    #[serde(rename = "euler_2d")]
    Euler2d,
    #[serde(rename = "euler_3d")]
    Euler3d,
    /// axisymmetric euler: the planar fluxes with the annular update
    /// (face radii and the p/r geometric source). the mesh's y axis is
    /// the radius; the south boundary is the symmetry axis.
    #[serde(rename = "euler_axi")]
    EulerAxi,
    #[serde(rename = "rans_2d_sa")]
    Rans2dSa,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize, Default)]
#[serde(rename_all = "snake_case")]
pub enum UnitSystem {
    #[default]
    Si,
    Nondim,
}

#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ReferenceConditions {
    pub rho: f64,
    pub p: f64,
    pub u: f64,
    /// length scale, m in SI.
    pub l: f64,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Mesh {
    /// number of cells in the 1D domain. optional only when the mesh is
    /// an imported unstructured file via `path` (its cell count is the
    /// file's), required for all generated grids.
    #[serde(default)]
    pub nx: u32,
    /// domain left edge.
    #[serde(default)]
    pub x0: f64,
    /// domain right edge.
    #[serde(default)]
    pub x1: f64,
    /// cells in y (required for euler_2d/3d).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub ny: Option<u32>,
    /// y-domain lower edge.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub y0: Option<f64>,
    /// y-domain upper edge.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub y1: Option<f64>,
    /// cells in z (required for euler_3d).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub nz: Option<u32>,
    /// z-domain lower edge.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub z0: Option<f64>,
    /// z-domain upper edge.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub z1: Option<f64>,
    /// how the mesh is produced: "uniform" from nx/x0/x1, "file" loading a
    /// list of cell centers from `path`, or "clustered" stretching the y (and
    /// optionally x) axis toward a wall with `first_cell`/`growth`.
    #[serde(default = "default_mesh_source")]
    pub source: String,
    /// cell-center mesh file read when source = "file".
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub path: Option<String>,
    /// mesh-file dialect when source = "file": "vtk" (rectilinear/structured
    /// points) or "coordinates" (per-axis face lists). auto-detected when absent.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub format: Option<String>,
    /// first-cell height on a clustered axis (source = "clustered").
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub first_cell: Option<f64>,
    /// geometric growth ratio on a clustered axis (source = "clustered").
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub growth: Option<f64>,
    /// where source = "clustered" refines: "wall" (bottom), "top",
    /// "channel" (both sides), or "midplane" (the center face); defaults
    /// to "wall". Midplane uses first_cell at the center and growth as the
    /// maximum permitted ratio, reducing it to fit the half-domain.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub cluster: Option<String>,
}

fn default_mesh_source() -> String {
    "uniform".to_owned()
}

#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(tag = "type", rename_all = "snake_case")]
pub enum InitialCondition {
    Uniform {
        rho: f64,
        u: f64,
        p: f64,
        /// the fill's temperature, in kelvin. the reacting lane reads it
        /// when it is set: a premix below its ignition limit stays cold
        /// however long the march runs, so a case that wants the mix to
        /// burn says how hot it starts.
        #[serde(default, skip_serializing_if = "Option::is_none")]
        t: Option<f64>,
    },
    /// left/right constant states, e.g. a shock tube.
    TwoState { left: State, right: State },
    /// an over-pressured sphere in ambient surroundings (the classic blast);
    /// natural for the 2D and 3D equations.
    Blast {
        /// radius of the fireball.
        radius: f64,
        /// ambient state outside the fireball.
        ambient: State,
        /// high-pressure fireball state.
        fireball: State,
    },
    /// the isentropic area-mach solution of the case's own contour, seeded
    /// per column from a stagnation state. a chamber-throat case starts at
    /// the choked quasi-1d steady state instead of slamming it from rest.
    Quasi1d {
        /// stagnation pressure.
        p0: f64,
        /// stagnation temperature.
        t0: f64,
    },
}

#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct State {
    pub rho: f64,
    /// x-velocity.
    pub u: f64,
    /// y-velocity, when the context has one (1d states ignore it).
    #[serde(default, skip_serializing_if = "is_zero")]
    pub v: f64,
    pub p: f64,
    /// the state's temperature, in kelvin. a reacting lane needs it:
    /// a premix's temperature decides whether its chain reaction runs
    /// at all, and a uniform fill cannot carry one otherwise.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub t: Option<f64>,
}

fn is_zero(v: &f64) -> bool {
    *v == 0.0
}

/// the state a `subsonic_outflow` side carries. only the back pressure
/// matters there: the ghost copies the interior and pins the pressure.
/// the density and velocity are accepted and ignored, so a case that
/// spells out a full state still loads.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct OutflowState {
    /// the back pressure the exit holds.
    pub p: f64,
    /// ignored: the outflow takes its density from the interior.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub rho: Option<f64>,
    /// ignored: the outflow takes its velocity from the interior.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub u: Option<f64>,
    /// ignored: the outflow takes its velocity from the interior.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub v: Option<f64>,
    /// ignored: the outflow takes its temperature from the interior.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub t: Option<f64>,
    /// the relaxation coefficient of a characteristic outflow, the
    /// dimensionless sigma of the Rudy-Strikwerda pressure relaxation.
    /// zero makes the face perfectly non-reflecting, which cannot hold
    /// the mean pressure at the target.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub relaxation: Option<f64>,
}

/// an immersed analytic body. the meridian is evaluated per cell; the
/// mask (and cut cells where the solver supports them) come from the
/// same signed distance. `inside` convention: negative distance is
/// inside the solid.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(tag = "type", rename_all = "snake_case")]
pub enum BodySection {
    /// a sphere-cone body of revolution: a spherical nose cap of nose
    /// radius `rn` tangent to a conical flank of half-angle
    /// `delta_deg` (degrees), flaring to base radius `rb`. `xc` is the
    /// axial station of the sphere center, so the nose tip sits at
    /// `xc - rn`.
    SphereCone {
        /// nose radius R_N.
        rn: f64,
        /// cone half-angle in degrees.
        delta_deg: f64,
        /// base radius R_b.
        rb: f64,
        /// axial station of the sphere center.
        xc: f64,
    },
    /// a circle (a cylinder in 2d planar, a sphere in axisymmetric).
    Sphere { r: f64, cx: f64, cy: f64 },
    /// a closed polygon from its vertices, ordered around the boundary.
    Polygon {
        /// vertex list, [[x, y], ...] in mesh units.
        verts: Vec<(f64, f64)>,
    },
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Boundaries {
    pub left: BoundaryKind,
    pub right: BoundaryKind,
    /// extra 2d sides (top/bottom aliases) honored by the 2d solvers; the
    /// 1d runner ignores them.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub top: Option<BoundaryKind>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub bottom: Option<BoundaryKind>,
    /// the inflow profile when a side is `profile_inflow`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub inflow_profile: Option<InflowProfileSpec>,
    /// the fixed state a `supersonic_inflow` side carries.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub inflow_state: Option<State>,
    /// the back pressure a `subsonic_outflow` side holds; only the
    /// pressure field is read.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub outflow_state: Option<OutflowState>,
    /// the injector area a `reservoir_inflow` side feeds through, in
    /// square metres. a rocket chamber is fed through an injector at
    /// its head, not across its whole face: the feed has to supply the
    /// throat's mass flow, and the throat passes a small fraction of
    /// the chamber's flow area. without the area the feed either
    /// stalls or floods.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub injector_area: Option<f64>,
    /// a harmonic modulation of a `reservoir_inflow` side's stagnation
    /// pressure: pt(t) = pt * (1 + amplitude * sin(2*pi*frequency_hz*t)).
    /// the modulation is a probe of the chamber's response to the feed,
    /// the way a feed system actually gets driven; the mean is held
    /// fixed, so amplitude 0 (or an absent block) is the unforced
    /// reservoir and the march is bit-identical to no modulation at
    /// all. needs a side set to `reservoir_inflow`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub modulation: Option<ReservoirModulation>,
}

/// a harmonic modulation of a reservoir-inflow face's stagnation
/// pressure, for the combustion-stability forcing experiment.
///
/// the reservoir's stagnation pressure oscillates as
/// pt(t) = pt * (1 + amplitude * sin(2*pi*frequency_hz*t)), with the
/// reservoir temperature and the injection composition held fixed. the
/// mean of the sine is zero, so the settled baseline is undisturbed:
/// amplitude 0 reduces to the unforced reservoir bit for bit. the
/// reservoir's density follows the pressure at fixed temperature (the
/// ideal-gas relation the case's own reservoir state already obeys),
/// so the choked injector flux modulates with the pressure.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ReservoirModulation {
    /// the modulation amplitude, a fraction of the stagnation pressure.
    /// 0 is the unforced reservoir: the march is bit-identical to no
    /// modulation at all. negative values phase-flip the drive. the
    /// magnitude must stay below one, or the trough would drive the
    /// stagnation pressure to zero or below.
    pub amplitude: f64,
    /// the drive frequency in hertz; must be positive.
    pub frequency_hz: f64,
    /// the march time at which the drive switches on. before it the
    /// reservoir holds its base state, so a case can settle first and
    /// drive after (the stability experiment's shape). 0 drives from the
    /// start, the note's minimal form.
    #[serde(default)]
    pub start_time: f64,
    /// the march time at which the drive switches off, if given. after
    /// it the reservoir returns to its base state, so the march measures
    /// the growth or decay of the response with the drive removed. unset
    /// drives to the end of the march.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub stop_time: Option<f64>,
}

/// a damping sponge: an outer band of cells that relaxes the state
/// toward the freestream with a strength that ramps quadratically from
/// zero at the inner edge to `strength` at the boundary. applied once per
/// full step, after the heun average.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct SpongeSpec {
    /// number of cells the sponge spans on each active edge.
    pub depth_cells: usize,
    /// physical width of the sponge band on each active edge, in metres.
    ///
    /// a cell count is not a physical depth: on a graded axis the outer
    /// cells are the coarse ones, so a band of N cells can span metres
    /// and reach past the body. when set, the band is cut at this width
    /// as well, and the cell count stays as the upper limit.
    #[serde(default)]
    pub depth_m: Option<f64>,
    /// e-folds of acoustic amplitude the band absorbs during one transit
    /// of the band. the peak relaxation rate is derived from this number,
    /// the sound speed and the band's geometry, so the same setting
    /// absorbs the same amount on any grid. the ramp is quadratic:
    /// w(d) = (1 - d/depth)^2, d measured from the boundary inward.
    pub absorption: f64,
    /// which edges carry the sponge; absent means all four.
    #[serde(default)]
    pub edges: Option<Vec<SpongeEdge>>,
}

/// which outer edge a sponge covers.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum SpongeEdge {
    Left,
    Right,
    Top,
    Bottom,
}

/// how a profile-inflow side prescribes its boundary layer.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields, rename_all = "snake_case", tag = "type")]
pub enum InflowProfileSpec {
    /// the blasius laminar layer; `leading_edge` is the virtual x station
    /// where the layer starts, upstream of or at the inflow face.
    Blasius {
        /// the virtual leading-edge x station (same units as mesh.x0).
        leading_edge: f64,
    },
    /// a tabulated profile: y, u, v columns read from `path`.
    Table {
        /// the profile file: one `y u v` row per line, y strictly increasing.
        path: String,
    },
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum BoundaryKind {
    Wall,
    Inflow,
    Outflow,
    Periodic,
    /// inflow carrying a boundary-layer profile (see inflow_profile).
    ProfileInflow,
    /// a fixed supersonic inflow state (see inflow_state).
    SupersonicInflow,
    /// a subsonic reservoir inflow: the ghost holds a state consistent
    /// with the stagnation state in `inflow_state` interpreted as
    /// (rho, u, v, p) of a reservoir where u is ignored; the face state
    /// relaxes to the local pressure so pressure information leaves the
    /// domain (the chamber-inflow treatment the nozzle case uses).
    ReservoirInflow,
    /// a subsonic outflow at a fixed back pressure: the ghost copies
    /// the interior except the pressure, which is pinned to
    /// `outflow_state.p` (see outflow_state). used for the nozzle
    /// studies whose exit is subsonic.
    SubsonicOutflow,
    /// an inviscid slip wall: the ghost mirrors the normal velocity.
    /// the axisymmetric south boundary uses this as the symmetry axis.
    SlipWall,
    /// supersonic outflow: the ghost copies the interior state.
    SupersonicOutflow,
    /// a subsonic characteristic outflow: the ghost is built from the
    /// linearized-euler characteristic decomposition, so an acoustic wave
    /// reaching the face leaves instead of reflecting. the back pressure
    /// comes from `outflow_state.p`.
    CharacteristicOutflow,
    /// a subsonic characteristic inflow: the ghost is built from the
    /// linearized-euler characteristic decomposition, so the face passes
    /// acoustic information in both directions. the reservoir state comes
    /// from `inflow_state`.
    CharacteristicInflow,
}

#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Numerics {
    /// riemann solver / approximate flux.
    pub flux: FluxScheme,
    /// spatial reconstruction order.
    pub reconstruction: Reconstruction,
    /// CFL number for the explicit time step.
    pub cfl: f64,
    /// advance each cell at its own stability bound instead of one global
    /// increment: a steady-state acceleration, not time-accurate.
    #[serde(default)]
    pub local_time_stepping: bool,
    /// worker threads for the threaded marches; 1 (the default) keeps the
    /// serial kernels.
    #[serde(default)]
    pub threads: usize,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum FluxScheme {
    Hll,
    Hllc,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Reconstruction {
    FirstOrder,
    Muscl,
}

fn default_residual_streak() -> usize {
    1
}

fn skip_if_false(v: &bool) -> bool {
    !*v
}

fn skip_if_zero_u64(v: &u64) -> bool {
    *v == 0
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct TimeControl {
    /// stop time; 0.0 with no other criterion is rejected.
    #[serde(default)]
    pub final_time: f64,
    /// hard cap on iterations.
    #[serde(default)]
    pub max_steps: u64,
    /// stop early when the residual drops below this for the requested
    /// consecutive-step window.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub residual_target: Option<f64>,
    /// how many consecutive steps must meet residual_target before the
    /// march stops; one preserves the original single-step stop.
    #[serde(default = "default_residual_streak")]
    pub residual_streak: usize,
    /// seed the run from this 2d restart file instead of the initial
    /// condition; the mesh dims must match the case.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub restart_in: Option<String>,
    /// write a 2d restart file to this path when the run ends.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub restart_out: Option<String>,
    /// run the in-loop settle detector: watch the sonic station's mass
    /// flow and stop early once its window qualifies. off unless set.
    #[serde(default, skip_serializing_if = "skip_if_false")]
    pub settle_enabled: bool,
    /// steps excluded from the verdict before judging starts, the
    /// analogue of the bracket's warm-up.
    #[serde(default, skip_serializing_if = "skip_if_zero_u64")]
    pub settle_warmup_steps: u64,
    /// the judged window in samples; zero disables the detector even
    /// when settle_enabled is true.
    #[serde(default, skip_serializing_if = "skip_if_zero_u64")]
    pub settle_window: u64,
    /// how many standard errors the fitted slope may stand from flat
    /// before the window counts as trending; unset judges the window's
    /// drift against its noise alone.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub settle_slope_tolerance: Option<f64>,
    /// whether a qualified window may end the march; false reports only.
    #[serde(default, skip_serializing_if = "skip_if_false")]
    pub settle_decision: bool,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Output {
    /// write cadence in solver steps.
    pub interval_steps: u64,
    /// which writers run (CSV, VTK, HDF5).
    pub formats: Vec<OutputFormat>,
    /// fields written, e.g. rho, u, p.
    pub fields: Vec<String>,
    /// keep every interval field as `vtk-<step>.vtk` beside the case.
    ///
    /// the march overwrites `<name>.vtk` on each interval, so a study that
    /// needs the field history has to rescue each snapshot. doing it in
    /// the march itself avoids the race a filesystem watcher has with the
    /// overwrite. off by default because the history costs disk.
    #[serde(default)]
    pub keep_interval_fields: bool,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum OutputFormat {
    Csv,
    Vtk,
    Hdf5,
}
