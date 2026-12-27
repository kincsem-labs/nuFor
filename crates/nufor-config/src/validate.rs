//! semantic validation of a parsed case: termination criteria and physical ranges.

use super::schema::{BoundaryKind, CaseConfig, InitialCondition};

impl CaseConfig {
    /// return every violated rule; empty means the case is valid.
    pub fn validate(&self) -> Vec<String> {
        let mut problems = Vec::new();

        if self.metadata.name.trim().is_empty() {
            problems.push("metadata.name must not be empty".to_owned());
        }
        if self.metadata.case_revision < 1 {
            problems.push(format!(
                "metadata.case_revision must be >= 1 (got {})",
                self.metadata.case_revision
            ));
        }

        if self.physics.gamma <= 1.0 {
            problems.push(format!(
                "physics.gamma must be > 1 (got {})",
                self.physics.gamma
            ));
        }
        if self.physics.gas_constant <= 0.0 {
            problems.push(format!(
                "physics.gas_constant must be > 0 (got {})",
                self.physics.gas_constant
            ));
        }
        if let Some(reference) = &self.physics.reference {
            check_positive(reference.rho, "physics.reference.rho", &mut problems);
            check_positive(reference.p, "physics.reference.p", &mut problems);
            check_positive(reference.l, "physics.reference.l", &mut problems);
        }
        if let Some(mu) = self.physics.mu {
            check_positive(mu, "physics.mu", &mut problems);
        }
        check_positive(self.physics.pr, "physics.pr", &mut problems);
        problems.extend(self.physics.mechanism_problems());
        if let Some(sp) = &self.sponge {
            if sp.depth_cells == 0 {
                problems.push("sponge.depth_cells must be >= 1".to_owned());
            }
            if let Some(d) = sp.depth_m {
                if !d.is_finite() || d <= 0.0 {
                    problems.push(format!(
                        "sponge.depth_m must be a positive finite width in metres (got {d})"
                    ));
                }
            }
            if !sp.absorption.is_finite() || sp.absorption <= 0.0 {
                problems.push(format!(
                    "sponge.absorption must be a positive finite number of e-folds per transit (got {})",
                    sp.absorption
                ));
            }
            if let Some(cells) = &sp.edges {
                if cells.is_empty() {
                    problems.push("sponge.edges must name at least one edge when set".to_owned());
                }
                let mut seen = std::collections::HashSet::new();
                for e in cells {
                    if !seen.insert(*e) {
                        problems.push(format!("sponge.edges lists the same edge twice: {e:?}"));
                    }
                }
            }
        }
        if self.physics.equations == super::schema::Equations::Rans2dSa {
            match &self.physics.turbulence {
                None => problems.push(
                    "physics.turbulence is required when equations = \"rans_2d_sa\"".to_owned(),
                ),
                Some(t) => {
                    check_positive(
                        t.nu_tilde_inf,
                        "physics.turbulence.nu_tilde_inf",
                        &mut problems,
                    );
                    check_positive(t.pr_t, "physics.turbulence.pr_t", &mut problems);
                }
            }
            if self.physics.mu.is_none() {
                problems.push("physics.mu is required when equations = \"rans_2d_sa\"".to_owned());
            }
        }

        // an imported mesh replaces the generated grid, so the synthetic
        // extents are meaningless and skipped. this covers both the
        // unstructured gmsh mesh and the imported rectilinear mesh, whose
        // face coordinates the file itself carries.
        let imported = self.mesh.source == "file";
        if imported {
            // nothing to validate until the file is parsed; mesh-check
            // covers the imported topology.
        } else {
            if self.mesh.nx < 2 {
                problems.push(format!("mesh.nx must be >= 2 (got {})", self.mesh.nx));
            }
            if self.mesh.x1 <= self.mesh.x0 {
                problems.push(format!(
                    "mesh.x1 must be > mesh.x0 (got [{}, {}])",
                    self.mesh.x0, self.mesh.x1
                ));
            }
        }
        if self.mesh.source == "clustered" {
            match self.mesh.first_cell {
                Some(h) if h <= 0.0 => {
                    problems.push("mesh.first_cell must be > 0".to_owned());
                }
                None => {
                    problems
                        .push("mesh.first_cell is required when source = \"clustered\"".to_owned());
                }
                _ => {}
            }
            if let Some(r) = self.mesh.growth {
                if r <= 1.0 {
                    problems.push(
                        "mesh.growth must be > 1 (use source = \"uniform\" otherwise)".to_owned(),
                    );
                }
            }
            if let Some(mode) = &self.mesh.cluster {
                if !matches!(mode.as_str(), "wall" | "channel" | "midplane" | "top") {
                    problems.push(format!(
                        "mesh.cluster must be \"wall\", \"channel\", \"midplane\", or \"top\" (got \"{mode}\")"
                    ));
                }
            }
        }

        // a profile-inflow side needs its profile spec, and a spec without a
        // profile-inflow side would silently do nothing.
        let is_profile = |k: &BoundaryKind| matches!(k, BoundaryKind::ProfileInflow);
        let has_profile_side = is_profile(&self.boundaries.left)
            || is_profile(&self.boundaries.right)
            || self.boundaries.top.as_ref().is_some_and(is_profile)
            || self.boundaries.bottom.as_ref().is_some_and(is_profile);
        if has_profile_side && self.boundaries.inflow_profile.is_none() {
            problems.push(
                "boundaries.inflow_profile is required when a side is \"profile_inflow\""
                    .to_owned(),
            );
        }
        if !has_profile_side && self.boundaries.inflow_profile.is_some() {
            problems.push(
                "boundaries.inflow_profile is set but no side is \"profile_inflow\"".to_owned(),
            );
        }
        // the injector area only means something on a reservoir inflow,
        // and it has to be a positive area.
        if let Some(state) = &self.boundaries.inflow_state {
            if let Some(t) = state.t {
                check_positive(t, "boundaries.inflow_state.t", &mut problems);
            }
        }
        if let Some(state) = &self.boundaries.outflow_state {
            check_positive(state.p, "boundaries.outflow_state.p", &mut problems);
            if let Some(sigma) = state.relaxation {
                if !sigma.is_finite() || sigma < 0.0 {
                    problems.push(
                        "boundaries.outflow_state.relaxation must be a finite non-negative number"
                            .to_owned(),
                    );
                }
            }
        }
        // a characteristic outflow needs the back pressure it relaxes toward,
        // and a characteristic inflow needs the reservoir state.
        let is_characteristic_outflow =
            |k: &BoundaryKind| matches!(k, BoundaryKind::CharacteristicOutflow);
        let is_characteristic_inflow =
            |k: &BoundaryKind| matches!(k, BoundaryKind::CharacteristicInflow);
        let has_characteristic_outflow = is_characteristic_outflow(&self.boundaries.left)
            || is_characteristic_outflow(&self.boundaries.right)
            || self
                .boundaries
                .top
                .as_ref()
                .is_some_and(is_characteristic_outflow)
            || self
                .boundaries
                .bottom
                .as_ref()
                .is_some_and(is_characteristic_outflow);
        let has_characteristic_inflow = is_characteristic_inflow(&self.boundaries.left)
            || is_characteristic_inflow(&self.boundaries.right)
            || self
                .boundaries
                .top
                .as_ref()
                .is_some_and(is_characteristic_inflow)
            || self
                .boundaries
                .bottom
                .as_ref()
                .is_some_and(is_characteristic_inflow);
        if has_characteristic_outflow && self.boundaries.outflow_state.is_none() {
            problems.push(
                "boundaries.outflow_state is required when a side is \"characteristic_outflow\""
                    .to_owned(),
            );
        }
        if has_characteristic_inflow && self.boundaries.inflow_state.is_none() {
            problems.push(
                "boundaries.inflow_state is required when a side is \"characteristic_inflow\""
                    .to_owned(),
            );
        }
        if let Some(area) = self.boundaries.injector_area {
            check_positive(area, "boundaries.injector_area", &mut problems);
            if !matches!(self.boundaries.left, BoundaryKind::ReservoirInflow)
                && !matches!(self.boundaries.right, BoundaryKind::ReservoirInflow)
            {
                problems.push(
                    "boundaries.injector_area needs a side set to \"reservoir_inflow\"".to_owned(),
                );
            }
        }
        if let Some(modu) = &self.boundaries.modulation {
            if !matches!(self.boundaries.left, BoundaryKind::ReservoirInflow)
                && !matches!(self.boundaries.right, BoundaryKind::ReservoirInflow)
            {
                problems.push(
                    "boundaries.modulation needs a side set to \"reservoir_inflow\"".to_owned(),
                );
            }
            if !modu.frequency_hz.is_finite() || modu.frequency_hz <= 0.0 {
                problems.push(format!(
                    "boundaries.modulation.frequency_hz must be a positive finite number (got {})",
                    modu.frequency_hz
                ));
            }
            if !modu.amplitude.is_finite() || modu.amplitude.abs() >= 1.0 {
                problems.push(format!(
                    "boundaries.modulation.amplitude must be finite and below 1 in magnitude \
                     (got {}); the trough would drive the stagnation pressure to zero or below",
                    modu.amplitude
                ));
            }
            if !modu.start_time.is_finite() || modu.start_time < 0.0 {
                problems.push(format!(
                    "boundaries.modulation.start_time must be a finite number >= 0 (got {})",
                    modu.start_time
                ));
            }
            if let Some(stop) = modu.stop_time {
                if !stop.is_finite() || stop < modu.start_time {
                    problems.push(format!(
                        "boundaries.modulation.stop_time must be finite and >= start_time (got {})",
                        stop
                    ));
                }
            }
            if self.physics.tank_feed.is_some() {
                problems.push(
                    "boundaries.modulation and physics.tank_feed both drive the reservoir's \
                     stagnation pressure and cannot combine yet"
                        .to_owned(),
                );
            }
        }
        if let Some(tank) = &self.physics.tank_feed {
            check_positive(tank.volume, "physics.tank_feed.volume", &mut problems);
            check_positive(tank.rho0, "physics.tank_feed.rho0", &mut problems);
            check_positive(tank.t0, "physics.tank_feed.t0", &mut problems);
            check_positive(tank.polytrope, "physics.tank_feed.polytrope", &mut problems);
            check_positive(tank.r_gas, "physics.tank_feed.r_gas", &mut problems);
            if let Some(g) = tank.gamma {
                if g.partial_cmp(&1.0) != Some(std::cmp::Ordering::Greater) {
                    problems.push("physics.tank_feed.gamma must exceed 1.0".to_owned());
                }
            }
            if let Some(area) = self.boundaries.injector_area {
                if area.partial_cmp(&0.0) != Some(std::cmp::Ordering::Greater) {
                    problems.push(
                        "physics.tank_feed needs a positive boundaries.injector_area".to_owned(),
                    );
                }
            } else {
                problems.push("physics.tank_feed needs boundaries.injector_area set".to_owned());
            }
        }

        // the Lagrangian spray block rides the axisymmetric combustion
        // march only: it composes the vapor onto the blown-in film's
        // deposit-loop surface, which is a combustion-lane surface. a
        // spray block on any other lane would silently do nothing, so
        // the case is rejected rather than ignored.
        if let Some(spray) = &self.physics.spray {
            if self.physics.equations != super::schema::Equations::EulerAxi {
                problems.push(format!(
                    "physics.spray rides the axisymmetric combustion march only; \
                     equations = {:?} cannot carry it",
                    self.physics.equations
                ));
            }
            if self.physics.eos != super::schema::Eos::Combustion {
                problems.push(format!(
                    "physics.spray composes onto the combustion lane's deposit \
                     surface; eos = {:?} cannot carry it",
                    self.physics.eos
                ));
            }
            problems.extend(spray.problems());
        }

        match &self.initial_condition {
            InitialCondition::Uniform { rho, p, t, .. } => {
                check_positive(*rho, "initial_condition.rho", &mut problems);
                check_positive(*p, "initial_condition.p", &mut problems);
                if let Some(t) = t {
                    check_positive(*t, "initial_condition.t", &mut problems);
                }
            }
            InitialCondition::TwoState { left, right } => {
                check_positive(left.rho, "initial_condition.left.rho", &mut problems);
                check_positive(left.p, "initial_condition.left.p", &mut problems);
                check_positive(right.rho, "initial_condition.right.rho", &mut problems);
                check_positive(right.p, "initial_condition.right.p", &mut problems);
                if let Some(t) = left.t {
                    check_positive(t, "initial_condition.left.t", &mut problems);
                }
                if let Some(t) = right.t {
                    check_positive(t, "initial_condition.right.t", &mut problems);
                }
            }
            InitialCondition::Blast {
                radius,
                ambient,
                fireball,
            } => {
                if *radius <= 0.0 {
                    problems.push(format!(
                        "initial_condition.radius must be > 0 (got {radius})"
                    ));
                }
                check_positive(ambient.rho, "initial_condition.ambient.rho", &mut problems);
                check_positive(ambient.p, "initial_condition.ambient.p", &mut problems);
                check_positive(
                    fireball.rho,
                    "initial_condition.fireball.rho",
                    &mut problems,
                );
                check_positive(fireball.p, "initial_condition.fireball.p", &mut problems);
            }
            InitialCondition::Quasi1d { p0, t0 } => {
                check_positive(*p0, "initial_condition.p0", &mut problems);
                check_positive(*t0, "initial_condition.t0", &mut problems);
            }
        }

        let cfl = self.numerics.cfl;
        if cfl <= 0.0 || cfl > 1.0 {
            problems.push(format!("numerics.cfl must be in (0, 1] (got {cfl})"));
        }

        if self.time.final_time < 0.0 {
            problems.push(format!(
                "time.final_time must be >= 0 (got {})",
                self.time.final_time
            ));
        }
        if let Some(target) = self.time.residual_target {
            if target <= 0.0 {
                problems.push(format!("time.residual_target must be > 0 (got {target})"));
            }
        }
        if self.time.residual_streak == 0 {
            problems.push("time.residual_streak must be >= 1 (got 0)".to_owned());
        }
        let has_termination = self.time.final_time > 0.0
            || self.time.max_steps > 0
            || self.time.residual_target.is_some();
        if !has_termination {
            problems.push(
                "time needs a termination criterion: final_time > 0, max_steps > 0, or residual_target"
                    .to_owned(),
            );
        }

        if self.output.interval_steps < 1 {
            problems.push(format!(
                "output.interval_steps must be >= 1 (got {})",
                self.output.interval_steps
            ));
        }
        if self.output.formats.is_empty() {
            problems.push("output.formats must list at least one format".to_owned());
        }
        if self.output.fields.is_empty() {
            problems.push("output.fields must list at least one field".to_owned());
        }
        for field in &self.output.fields {
            if field.trim().is_empty() {
                problems.push("output.fields entries must not be empty".to_owned());
            }
        }

        problems
    }
}

fn check_positive(value: f64, context: &str, problems: &mut Vec<String>) {
    if value <= 0.0 {
        problems.push(format!("{context} must be > 0 (got {value})"));
    }
}

#[cfg(test)]
mod tests {
    use super::super::parse_case_toml;
    use super::CaseConfig;

    fn valid_case() -> &'static str {
        r#"
schema_version = 1

[metadata]
name = "sod-shock-tube"
case_revision = 1

[physics]
equations = "euler_1d"
gamma = 1.4
gas_constant = 287.0

[mesh]
nx = 100
x0 = 0.0
x1 = 1.0

[initial_condition]
type = "two_state"
left = { rho = 1.0, u = 0.0, p = 1.0 }
right = { rho = 0.125, u = 0.0, p = 0.1 }

[boundaries]
left = "wall"
right = "wall"

[numerics]
flux = "hll"
reconstruction = "first_order"
cfl = 0.5

[time]
final_time = 0.2
max_steps = 10000

[output]
interval_steps = 100
formats = ["csv", "vtk"]
fields = ["rho", "u", "p"]
"#
    }

    fn problems_for(toml: &str) -> Vec<String> {
        parse_case_toml(toml)
            .err()
            .map(|err| match err {
                super::super::ConfigError::Invalid { problems } => problems,
                other => vec![other.to_string()],
            })
            .unwrap_or_default()
    }

    #[test]
    fn valid_case_passes() {
        let config = parse_case_toml(valid_case()).expect("valid case should parse");
        assert!(CaseConfig::validate(&config).is_empty());
    }

    #[test]
    fn termination_by_residual_alone_is_enough() {
        let toml = valid_case().replace("[time]\nfinal_time = 0.2\n", "[time]\n");
        assert!(problems_for(&toml).is_empty(), "max_steps across the check");
    }

    #[test]
    fn accepts_a_stated_temperature() {
        let toml = valid_case().replace(
            "left = { rho = 1.0, u = 0.0, p = 1.0 }",
            "left = { rho = 1.0, u = 0.0, p = 1.0, t = 1600.0 }",
        );
        assert!(
            problems_for(&toml).is_empty(),
            "a stated temperature is a legal state"
        );
    }

    #[test]
    fn rejects_a_nonpositive_temperature() {
        let toml = valid_case().replace(
            "left = { rho = 1.0, u = 0.0, p = 1.0 }",
            "left = { rho = 1.0, u = 0.0, p = 1.0, t = -100.0 }",
        );
        let problems = problems_for(&toml);
        assert!(
            problems
                .iter()
                .any(|p| p.contains("initial_condition.left.t")),
            "expected a temperature error, got {problems:?}"
        );
    }

    #[test]
    fn rejects_missing_termination() {
        let toml =
            valid_case().replace("[time]\nfinal_time = 0.2\nmax_steps = 10000\n", "[time]\n");
        let problems = problems_for(&toml);
        assert!(
            problems.iter().any(|p| p.contains("termination criterion")),
            "expected a termination error, got {problems:?}"
        );
    }

    #[test]
    fn rejects_bad_density() {
        let toml = valid_case().replace("right = { rho = 0.125", "right = { rho = -0.125");
        let problems = problems_for(&toml);
        assert!(problems.iter().any(|p| p.contains("right.rho")));
    }

    #[test]
    fn rejects_zero_pressure() {
        let toml = valid_case().replace(
            "left = { rho = 1.0, u = 0.0, p = 1.0 }",
            "left = { rho = 1.0, u = 0.0, p = 0.0 }",
        );
        let problems = problems_for(&toml);
        assert!(problems.iter().any(|p| p.contains("left.p")));
    }

    #[test]
    fn rejects_gamma_not_above_one() {
        for gamma in ["1.0", "0.9"] {
            let toml = valid_case().replace("gamma = 1.4", &format!("gamma = {gamma}"));
            let problems = problems_for(&toml);
            assert!(
                problems.iter().any(|p| p.contains("gamma")),
                "gamma = {gamma} should fail, got {problems:?}"
            );
        }
    }

    #[test]
    fn rejects_gas_constant_nonpositive() {
        let toml = valid_case().replace("gas_constant = 287.0", "gas_constant = 0.0");
        let problems = problems_for(&toml);
        assert!(problems.iter().any(|p| p.contains("gas_constant")));
    }

    #[test]
    fn rejects_mesh_with_fewer_than_two_cells() {
        let toml = valid_case().replace("nx = 100", "nx = 1");
        let problems = problems_for(&toml);
        assert!(problems.iter().any(|p| p.contains("nx")));
    }

    #[test]
    fn rejects_inverted_or_flat_domain() {
        for (x0, x1) in [("1.0", "1.0"), ("1.0", "0.5")] {
            let toml = valid_case()
                .replace("x0 = 0.0", &format!("x0 = {x0}"))
                .replace("x1 = 1.0", &format!("x1 = {x1}"));
            let problems = problems_for(&toml);
            assert!(
                problems.iter().any(|p| p.contains("mesh.x1")),
                "domain [{x0}, {x1}] should fail, got {problems:?}"
            );
        }
    }

    #[test]
    fn rejects_cfl_out_of_range() {
        for cfl in ["0.0", "-0.1", "1.5"] {
            let toml = valid_case().replace("cfl = 0.5", &format!("cfl = {cfl}"));
            let problems = problems_for(&toml);
            assert!(
                problems.iter().any(|p| p.contains("cfl")),
                "cfl = {cfl} should fail, got {problems:?}"
            );
        }
    }

    #[test]
    fn rejects_negative_final_time() {
        let toml = valid_case().replace("final_time = 0.2", "final_time = -1.0");
        let problems = problems_for(&toml);
        assert!(problems.iter().any(|p| p.contains("final_time")));
    }

    #[test]
    fn rejects_negative_residual_target() {
        let toml = valid_case().replace(
            "max_steps = 10000\n",
            "max_steps = 10000\nresidual_target = -1.0\n",
        );
        let problems = problems_for(&toml);
        assert!(problems.iter().any(|p| p.contains("residual_target")));
    }

    #[test]
    fn accepts_a_consecutive_residual_streak() {
        let toml = valid_case().replace(
            "max_steps = 10000\n",
            "max_steps = 10000\nresidual_target = 1.0\nresidual_streak = 500\n",
        );
        let config = parse_case_toml(&toml).expect("a residual streak should parse");
        assert_eq!(config.time.residual_streak, 500);
        assert!(CaseConfig::validate(&config).is_empty());
    }

    #[test]
    fn rejects_a_zero_residual_streak() {
        let toml = valid_case().replace(
            "max_steps = 10000\n",
            "max_steps = 10000\nresidual_target = 1.0\nresidual_streak = 0\n",
        );
        let problems = problems_for(&toml);
        assert!(problems.iter().any(|p| p.contains("residual_streak")));
    }

    #[test]
    fn rejects_zero_output_interval() {
        let toml = valid_case().replace("interval_steps = 100", "interval_steps = 0");
        let problems = problems_for(&toml);
        assert!(problems.iter().any(|p| p.contains("interval_steps")));
    }

    #[test]
    fn rejects_empty_formats_or_fields() {
        let empty_formats = valid_case().replace("formats = [\"csv\", \"vtk\"]", "formats = []");
        assert!(problems_for(&empty_formats)
            .iter()
            .any(|p| p.contains("formats")));
        let empty_fields = valid_case().replace("fields = [\"rho\", \"u\", \"p\"]", "fields = []");
        assert!(problems_for(&empty_fields)
            .iter()
            .any(|p| p.contains("fields")));
    }

    #[test]
    fn rejects_blank_name() {
        let toml = valid_case().replace("name = \"sod-shock-tube\"", "name = \"  \"");
        let problems = problems_for(&toml);
        assert!(problems.iter().any(|p| p.contains("name")));
    }

    #[test]
    fn defaults_apply_when_omitted() {
        let toml = valid_case()
            .replace("unit_system = \"si\"\n", "")
            .replace("case_revision = 1\n", "");
        let config = parse_case_toml(&toml).expect("defaults should fill omitted fields");
        assert_eq!(config.metadata.case_revision, 1);
        assert_eq!(config.physics.unit_system, super::super::UnitSystem::Si);
    }

    fn sa_case() -> String {
        valid_case()
            .replace("equations = \"euler_1d\"", "equations = \"rans_2d_sa\"")
            .replace("gamma = 1.4\n", "gamma = 1.4\nmu = 0.05\npr = 0.72\n")
            .replace("[mesh]\nnx = 100\n", "[mesh]\nnx = 32\nny = 32\n")
            + "\n[physics.turbulence]\nnu_tilde_inf = 0.15\npr_t = 0.9\n"
    }

    #[test]
    fn rans_case_parses_and_validates() {
        let config = parse_case_toml(&sa_case()).expect("rans case should parse");
        assert_eq!(config.physics.equations, super::super::Equations::Rans2dSa);
        assert!((config.physics.mu.unwrap() - 0.05).abs() < 1e-12);
        assert!((config.physics.turbulence.unwrap().nu_tilde_inf - 0.15).abs() < 1e-12);
        assert!(config.validate().is_empty(), "{:?}", config.validate());
    }

    #[test]
    fn sa_production_filter_defaults_off_and_parses_even_odd() {
        // the default case must carry the historical numerics: the key is
        // absent and resolves to off.
        let config = parse_case_toml(&sa_case()).expect("rans case should parse");
        let t = config.physics.turbulence.unwrap();
        assert_eq!(
            t.sa_production_filter,
            super::super::SaProductionFilter::Off
        );
        // the opt-in value parses through the same block.
        let filtered = sa_case().replace(
            "[physics.turbulence]\nnu_tilde_inf = 0.15\npr_t = 0.9\n",
            "[physics.turbulence]\nnu_tilde_inf = 0.15\npr_t = 0.9\nsa_production_filter = \"even_odd\"\n",
        );
        let config = parse_case_toml(&filtered).expect("filtered rans case should parse");
        assert_eq!(
            config.physics.turbulence.unwrap().sa_production_filter,
            super::super::SaProductionFilter::EvenOdd
        );
        assert!(config.validate().is_empty(), "{:?}", config.validate());
        // an unknown sampler name is rejected at parse, not silently ignored.
        let bogus = sa_case().replace(
            "pr_t = 0.9\n",
            "pr_t = 0.9\nsa_production_filter = \"banana\"\n",
        );
        let problems = problems_for(&bogus);
        assert!(!problems.is_empty(), "bogus filter must fail validation");
    }

    #[test]
    fn rans_case_requires_turbulence_block_and_mu() {
        let no_turb = sa_case().replace(
            "[physics.turbulence]\nnu_tilde_inf = 0.15\npr_t = 0.9\n",
            "",
        );
        let problems = problems_for(&no_turb);
        assert!(
            problems.iter().any(|p| p.contains("physics.turbulence")),
            "got {problems:?}"
        );
        let no_mu = sa_case().replace("mu = 0.05\n", "");
        let problems = problems_for(&no_mu);
        assert!(
            problems.iter().any(|p| p.contains("physics.mu")),
            "got {problems:?}"
        );
    }

    #[test]
    fn mechanism_selects_the_run_width_and_needs_the_combustion_eos() {
        let bogus = valid_case().replace(
            "gas_constant = 287.0",
            "gas_constant = 287.0\nmechanism = \"bogus\"",
        );
        let problems = problems_for(&bogus);
        assert!(
            problems.iter().any(|p| p.contains("physics.mechanism")),
            "an unknown mechanism should fail, got {problems:?}"
        );

        let gri_without_combustion = valid_case().replace(
            "gas_constant = 287.0",
            "gas_constant = 287.0\nmechanism = \"gri30\"",
        );
        let problems = problems_for(&gri_without_combustion);
        assert!(
            problems.iter().any(|p| p.contains("physics.mechanism")),
            "gri30 without the combustion eos should fail, got {problems:?}"
        );

        let gri = gri_without_combustion.replace(
            "gas_constant = 287.0",
            "gas_constant = 287.0\neos = \"combustion\"",
        );
        let config = parse_case_toml(&gri).expect("gri30 with the combustion eos should parse");
        assert_eq!(config.physics.mechanism.as_deref(), Some("gri30"));

        let config =
            parse_case_toml(valid_case()).expect("a case without a mechanism should parse");
        assert_eq!(config.physics.mechanism, None);
        assert_eq!(config.physics.mechanism_name(), "li2004-h2");
    }

    /// a minimal legal spray case: the axisymmetric combustion lane with
    /// a droplet block. the lane guards (axi + combustion eos) are the
    /// ones under test; everything else rides the base fixture's shape.
    fn spray_case() -> String {
        let base = valid_case()
            .replace("equations = \"euler_1d\"", "equations = \"euler_axi\"")
            .replace(
                "gas_constant = 287.0",
                "gas_constant = 527.2\neos = \"combustion\"",
            )
            .replace("[mesh]\nnx = 100\n", "[mesh]\nnx = 32\nny = 32\n")
            .replace(
                "left = { rho = 1.0, u = 0.0, p = 1.0 }\nright = { rho = 0.125, u = 0.0, p = 0.1 }",
                "rho = 10.0\nu = 0.0\np = 1.0e5",
            )
            .replace(
                "[initial_condition]\ntype = \"two_state\"",
                "[initial_condition]\ntype = \"uniform\"",
            )
            .replace(
                "left = \"wall\"\nright = \"wall\"",
                "left = \"slip_wall\"\nright = \"slip_wall\"",
            );
        base + "\n[physics.spray]\nd0_m = 2.0e-5\nn_parcels = 64\ndiffusivity_m2_s = 2.0e-5\ngas_viscosity_pa_s = 2.0e-5\ny_surface = 0.5\n\n[physics.spray.fuel]\nrho_l = 800.0\nlatent_heat = 4.0e5\ncp_l = 2400.0\nsurface_tension = 0.02\nviscosity_l = 5.0e-4\nmolar_mass = 0.100\nboiling_temperature = 400.0\n"
    }

    #[test]
    fn spray_case_parses_and_validates() {
        let config = parse_case_toml(&spray_case()).expect("spray case should parse");
        let spray = config.physics.spray.as_ref().expect("spray block");
        assert_eq!(spray.mode, super::super::SprayMode::Inject);
        assert_eq!(spray.vapor_species, "H2");
        assert!(
            CaseConfig::validate(&config).is_empty(),
            "{:?}",
            CaseConfig::validate(&config)
        );
    }

    #[test]
    fn spray_rejects_a_non_axi_lane() {
        let toml = spray_case().replace("equations = \"euler_axi\"", "equations = \"euler_2d\"");
        let problems = problems_for(&toml);
        assert!(
            problems.iter().any(|p| p.contains("physics.spray")),
            "a spray block on a non-axi lane must fail, got {problems:?}"
        );
    }

    #[test]
    fn spray_rejects_a_non_combustion_eos() {
        let toml = spray_case().replace("eos = \"combustion\"\n", "");
        let problems = problems_for(&toml);
        assert!(
            problems.iter().any(|p| p.contains("physics.spray")),
            "a spray block without the combustion eos must fail, got {problems:?}"
        );
    }

    #[test]
    fn spray_problems_catch_nonphysical_values() {
        // the diameter, the parcel count, the surface fraction and every
        // fuel property must be physical; the block rejects rather than
        // clamps, so a silent mis-evaporation cannot ride.
        for (bad, want, needle) in [
            ("d0_m = 2.0e-5", "d0_m = 0.0", "d0_m"),
            ("n_parcels = 64", "n_parcels = 0", "n_parcels"),
            ("y_surface = 0.5", "y_surface = 1.0", "y_surface"),
            (
                "diffusivity_m2_s = 2.0e-5",
                "diffusivity_m2_s = -1.0",
                "diffusivity",
            ),
            (
                "gas_viscosity_pa_s = 2.0e-5",
                "gas_viscosity_pa_s = 0.0",
                "gas_viscosity",
            ),
            (
                "gas_viscosity_pa_s = 2.0e-5",
                "gas_viscosity_pa_s = -3.0e-5",
                "gas_viscosity",
            ),
            (
                "gas_viscosity_pa_s = 2.0e-5",
                "gas_viscosity_pa_s = 2.0e-5\ninjection_velocity_m_s = -1.0",
                "injection_velocity",
            ),
            ("rho_l = 800.0", "rho_l = -800.0", "rho_l"),
            ("latent_heat = 4.0e5", "latent_heat = 0.0", "latent_heat"),
        ] {
            let toml = spray_case().replace(bad, want);
            let problems = problems_for(&toml);
            assert!(
                problems.iter().any(|p| p.contains(needle)),
                "{bad} -> {want} must fail with a {needle} problem, got {problems:?}"
            );
        }
    }

    #[test]
    fn spray_modes_parse_and_an_unknown_key_fails() {
        for mode in ["inject", "inert", "off"] {
            let toml = spray_case().replace(
                "[physics.spray]\n",
                &format!("[physics.spray]\nmode = \"{mode}\"\n"),
            );
            let config = parse_case_toml(&toml).expect("spray mode should parse");
            let want = match mode {
                "inject" => super::super::SprayMode::Inject,
                "inert" => super::super::SprayMode::Inert,
                _ => super::super::SprayMode::Off,
            };
            assert_eq!(config.physics.spray.unwrap().mode, want);
        }
        // the block is strict: an unknown key is a parse failure, not a
        // silently ignored setting.
        let toml = spray_case().replace("n_parcels = 64\n", "n_parcels = 64\ncolor = \"blue\"\n");
        assert!(
            parse_case_toml(&toml).is_err(),
            "unknown spray keys must fail"
        );
    }

    #[test]
    fn boundary_sides_parse_for_2d() {
        let with_sides = valid_case().replace(
            "[boundaries]\nleft = \"wall\"\nright = \"wall\"",
            "[boundaries]\nleft = \"wall\"\nright = \"wall\"\ntop = \"outflow\"\nbottom = \"outflow\"",
        );
        let config = parse_case_toml(&with_sides).expect("2d sides should parse");
        assert_eq!(
            config.boundaries.bottom,
            Some(super::super::BoundaryKind::Outflow)
        );
    }
}
