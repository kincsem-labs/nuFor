//! the zero-dimensional liquid-injection (droplet) case schema.
//!
//! a droplet case is a single evaporating parcel against a gas state the
//! case holds fixed. the gas never marches: the droplet ODE reads the fixed
//! gas state, so cell size does not enter and the case is a zero-dimensional
//! reference against the analytic d^2-law closed form. this is the schema
//! the `d2-law-reference` case under `cases/liquid-injection/` carries; the
//! composed engine-injection case rides the full `CaseConfig` schema instead,
//! with a `[physics.droplet_injection]` block.

use std::fmt;
use std::path::{Path, PathBuf};

use serde::{Deserialize, Serialize};

/// the schema version the crate understands.
pub const DROPLET_SCHEMA_VERSION: u32 = 1;

/// why a droplet case was rejected.
#[derive(Debug)]
pub enum DropletError {
    /// the file could not be read.
    Io {
        path: PathBuf,
        source: std::io::Error,
    },
    /// the file is not valid TOML or does not match the schema.
    Parse { message: String },
    /// schema_version is present but not the supported version.
    UnsupportedVersion { found: u32, supported: u32 },
    /// the case parsed but broke a semantic rule.
    Invalid { problems: Vec<String> },
}

impl fmt::Display for DropletError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            DropletError::Io { path, source } => {
                write!(f, "cannot read case file {}: {source}", path.display())
            }
            DropletError::Parse { message } => {
                write!(f, "invalid case toml: {message}")
            }
            DropletError::UnsupportedVersion { found, supported } => {
                write!(
                    f,
                    "unsupported droplet schema version {found}, this build supports {supported}"
                )
            }
            DropletError::Invalid { problems } => {
                write!(f, "droplet case validation failed: {}", problems.join("; "))
            }
        }
    }
}

impl std::error::Error for DropletError {}

/// a zero-dimensional droplet evaporation case.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct DropletCase {
    /// must equal the supported schema version.
    pub schema_version: u32,
    /// the case name, used in the trace header and the output files.
    pub name: String,
    /// the fixed gas state the droplet evaporates against.
    pub gas: GasStateSpec,
    /// the liquid fuel's properties, held constant.
    pub fuel: FuelSpec,
    /// the injected parcel.
    pub parcel: ParcelSpec,
    /// the march settings.
    pub march: MarchSpec,
}

/// the fixed gas state. velocities default to quiescent.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct GasStateSpec {
    /// gas density, kg/m3.
    pub rho_g: f64,
    /// gas temperature, K.
    pub t_g: f64,
    /// gas pressure, Pa.
    pub p: f64,
    /// gas velocity x, m/s (default 0).
    #[serde(default)]
    pub u: f64,
    /// gas velocity y, m/s (default 0).
    #[serde(default)]
    pub v: f64,
    /// gas-phase mass diffusivity of fuel vapour, m2/s.
    pub diffusivity: f64,
    /// free-stream fuel vapour mass fraction (default 0: pure oxidizer).
    #[serde(default)]
    pub y_fuel_inf: f64,
    /// fuel vapour mass fraction at the droplet surface; the Spalding number
    /// reads this. must lie in [0, 1).
    pub y_surface: f64,
}

/// the liquid fuel's constant properties.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct FuelSpec {
    /// liquid density, kg/m3.
    pub rho_l: f64,
    /// latent heat of vaporization, J/kg.
    pub latent_heat: f64,
    /// liquid specific heat, J/(kg K). the transient control reads it.
    pub cp_l: f64,
    /// surface tension, N/m. the TAB restoring force reads it.
    pub surface_tension: f64,
    /// liquid viscosity, Pa s. the TAB damping reads it.
    pub viscosity_l: f64,
    /// molar mass, kg/mol.
    pub molar_mass: f64,
    /// boiling (surface) temperature, K.
    pub boiling_temperature: f64,
}

/// the injected parcel.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ParcelSpec {
    /// initial diameter, m.
    pub d0: f64,
    /// initial liquid temperature, K. omitted means the boiling point, which
    /// is the quasi-steady start; a colder start is the transient control.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub initial_temperature_k: Option<f64>,
    /// injection position x, m (default 0).
    #[serde(default)]
    pub x: f64,
    /// injection position y, m (default 0).
    #[serde(default)]
    pub y: f64,
}

/// the march settings, including the negative-control knobs.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct MarchSpec {
    /// how long the march runs, seconds.
    pub final_time_s: f64,
    /// how finely the diameter-squared trace is sampled, seconds.
    pub sample_interval_s: f64,
    /// the largest step the march may take, seconds.
    pub max_step_s: f64,
    /// transient liquid heating on: the parcel starts cold and must heat up
    /// before it evaporates, violating quasi-steady. the sensitivity control.
    /// default false (the quasi-steady reference).
    #[serde(default)]
    pub transient_heating: bool,
    /// a stated perturbation factor on the burning-rate constant K. default
    /// 1.0 (unperturbed); the gate's K-perturbation control sets it to a
    /// factor and checks the slope shifts by the same factor.
    #[serde(default = "default_k_perturbation")]
    pub k_perturbation: f64,
    /// zero injection: no parcel is injected, so nothing evaporates and the
    /// gas record stays untouched. the zero-injection control. default false.
    #[serde(default)]
    pub zero_injection: bool,
}

fn default_k_perturbation() -> f64 {
    1.0
}

/// every violated rule; empty means the case is valid.
pub fn validate(case: &DropletCase) -> Vec<String> {
    let mut problems = Vec::new();

    if case.name.trim().is_empty() {
        problems.push("name must not be empty".to_owned());
    }
    let g = &case.gas;
    for (name, v) in [
        ("gas.rho_g", g.rho_g),
        ("gas.t_g", g.t_g),
        ("gas.p", g.p),
        ("gas.diffusivity", g.diffusivity),
    ] {
        if !v.is_finite() || v <= 0.0 {
            problems.push(format!("{name} must be > 0 (got {v})"));
        }
    }
    if !g.y_fuel_inf.is_finite() || !(0.0..=1.0).contains(&g.y_fuel_inf) {
        problems.push(format!(
            "gas.y_fuel_inf must lie in [0,1] (got {})",
            g.y_fuel_inf
        ));
    }
    if !g.y_surface.is_finite() || g.y_surface < 0.0 || g.y_surface >= 1.0 {
        problems.push(format!(
            "gas.y_surface must lie in [0,1) (got {})",
            g.y_surface
        ));
    }
    let f = &case.fuel;
    for (name, v) in [
        ("fuel.rho_l", f.rho_l),
        ("fuel.latent_heat", f.latent_heat),
        ("fuel.cp_l", f.cp_l),
        ("fuel.surface_tension", f.surface_tension),
        ("fuel.viscosity_l", f.viscosity_l),
        ("fuel.molar_mass", f.molar_mass),
        ("fuel.boiling_temperature", f.boiling_temperature),
    ] {
        if !v.is_finite() || v <= 0.0 {
            problems.push(format!("{name} must be > 0 (got {v})"));
        }
    }
    let p = &case.parcel;
    if !p.d0.is_finite() || p.d0 <= 0.0 {
        problems.push(format!("parcel.d0 must be > 0 (got {})", p.d0));
    }
    if let Some(t0) = p.initial_temperature_k {
        if !t0.is_finite() || t0 <= 0.0 {
            problems.push(format!(
                "parcel.initial_temperature_k must be > 0 (got {t0})"
            ));
        }
    }
    let m = &case.march;
    if !m.final_time_s.is_finite() || m.final_time_s <= 0.0 {
        problems.push(format!(
            "march.final_time_s must be > 0 (got {})",
            m.final_time_s
        ));
    }
    if !m.sample_interval_s.is_finite() || m.sample_interval_s <= 0.0 {
        problems.push(format!(
            "march.sample_interval_s must be > 0 (got {})",
            m.sample_interval_s
        ));
    }
    if !m.max_step_s.is_finite() || m.max_step_s <= 0.0 {
        problems.push(format!(
            "march.max_step_s must be > 0 (got {})",
            m.max_step_s
        ));
    }
    if m.sample_interval_s > m.final_time_s {
        problems.push("march.sample_interval_s must not exceed march.final_time_s".to_owned());
    }
    if !m.k_perturbation.is_finite() || m.k_perturbation <= 0.0 {
        problems.push(format!(
            "march.k_perturbation must be > 0 (got {})",
            m.k_perturbation
        ));
    }

    problems
}

/// parse and validate a droplet case from a string.
pub fn parse_droplet_toml(input: &str) -> Result<DropletCase, DropletError> {
    let parsed: DropletCase = toml::from_str(input).map_err(|err| DropletError::Parse {
        message: err.to_string(),
    })?;
    if parsed.schema_version != DROPLET_SCHEMA_VERSION {
        return Err(DropletError::UnsupportedVersion {
            found: parsed.schema_version,
            supported: DROPLET_SCHEMA_VERSION,
        });
    }
    let problems = validate(&parsed);
    if problems.is_empty() {
        Ok(parsed)
    } else {
        Err(DropletError::Invalid { problems })
    }
}

/// read, parse, and validate a droplet case file.
pub fn load_droplet_case(path: impl AsRef<Path>) -> Result<DropletCase, DropletError> {
    let text = std::fs::read_to_string(path.as_ref()).map_err(|source| DropletError::Io {
        path: path.as_ref().to_path_buf(),
        source,
    })?;
    parse_droplet_toml(&text)
}

#[cfg(test)]
mod tests {
    use super::*;

    const GOOD: &str = r#"
schema_version = 1
name = "good droplet case"

[gas]
rho_g = 1.2
t_g = 1200.0
p = 101325.0
diffusivity = 2.0e-5
y_surface = 0.5

[fuel]
rho_l = 800.0
latent_heat = 4.0e5
cp_l = 2400.0
surface_tension = 0.02
viscosity_l = 5.0e-4
molar_mass = 0.1
boiling_temperature = 400.0

[parcel]
d0 = 1.0e-4

[march]
final_time_s = 1.0e-2
sample_interval_s = 1.0e-4
max_step_s = 1.0e-5
"#;

    #[test]
    fn a_good_case_parses() {
        let case = parse_droplet_toml(GOOD).expect("the case parses");
        assert_eq!(case.name, "good droplet case");
        assert!((case.gas.rho_g - 1.2).abs() < 1.0e-12);
        assert!((case.parcel.d0 - 1.0e-4).abs() < 1.0e-18);
        assert!(!case.march.transient_heating);
        assert!((case.march.k_perturbation - 1.0).abs() < 1.0e-12);
        assert!(!case.march.zero_injection);
    }

    #[test]
    fn a_future_schema_version_is_refused() {
        let text = GOOD.replace("schema_version = 1", "schema_version = 99");
        let error = parse_droplet_toml(&text).expect_err("the version is refused");
        assert!(matches!(
            error,
            DropletError::UnsupportedVersion {
                found: 99,
                supported: DROPLET_SCHEMA_VERSION
            }
        ));
    }

    #[test]
    fn an_unknown_field_is_refused() {
        let text = GOOD.replace("name = \"good droplet case\"", "name = \"x\"\nmystery = 1");
        assert!(matches!(
            parse_droplet_toml(&text),
            Err(DropletError::Parse { .. })
        ));
    }

    #[test]
    fn a_nonpositive_diameter_is_refused() {
        let text = GOOD.replace("d0 = 1.0e-4", "d0 = -1.0");
        let error = parse_droplet_toml(&text).expect_err("the diameter is refused");
        match error {
            DropletError::Invalid { problems } => {
                assert!(problems.iter().any(|p| p.contains("parcel.d0")));
            }
            other => panic!("unexpected error: {other}"),
        }
    }

    #[test]
    fn a_surface_fraction_of_one_is_refused() {
        let text = GOOD.replace("y_surface = 0.5", "y_surface = 1.0");
        let error = parse_droplet_toml(&text).expect_err("the fraction is refused");
        match error {
            DropletError::Invalid { problems } => {
                assert!(problems.iter().any(|p| p.contains("gas.y_surface")));
            }
            other => panic!("unexpected error: {other}"),
        }
    }

    #[test]
    fn a_sample_interval_longer_than_the_horizon_is_refused() {
        let text = GOOD.replace("sample_interval_s = 1.0e-4", "sample_interval_s = 1.0");
        let error = parse_droplet_toml(&text).expect_err("the interval is refused");
        match error {
            DropletError::Invalid { problems } => {
                assert!(problems.iter().any(|p| p.contains("must not exceed")));
            }
            other => panic!("unexpected error: {other}"),
        }
    }
}
