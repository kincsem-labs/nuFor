//! characterization fence for the mpi dispatch matrix: which physics combos
//! an `mpirun -np 2` run SERVES on a named lane, REFUSES with a nonzero exit,
//! or hands to the loud serial rank-0 fallback.
//!
//! why this file exists
//! ====================
//! the dispatch in `run_case_2d` / `run_case_axi` routes a case to a parallel
//! lane on (eos, viscosity mu, turbulence, cut, mesh). pr #96 (open, not yet
//! merged) targets one silent divergence in this class: a viscous
//! two-temperature case (eos = park2t, mu > 0) falls through to the generic
//! perfect-gas lane, which has no Landau-Teller vibrational substep, so it
//! marches WITHOUT the physics the serial park2t march runs every step. until
//! #96 merges the defect is LIVE on main, and nobody caught the class because
//! no test pinned which combos the mpi lane serves versus refuses. this file
//! is that fence: every combo below pins the observed contract at `mpirun -np
//! 2`, so the class cannot ship silent again.
//!
//! the contract has three shapes, and the tests keep them apart:
//!
//! - SERVED: exit 0 and the lane's branch marker in stdout. the marker carries
//!   its space on purpose: the generic lane prints a bare `[mpi]`, so a
//!   marker-less match would not prove the dedicated lane ran.
//! - REFUSED: nonzero exit plus a refusal message on stderr. the run says no
//!   instead of pretending.
//! - FALLBACK: exit 0 but a loud notice and the serial rank-0 march. served in
//!   the sense that the run completes, but NOT on an mpi lane; the notice is
//!   the proof it did not claim a parallel lane it did not use.
//!
//! KNOWN ISSUES (silent divergence, see findings below)
//! ====================================================
//! two combos are SERVED on the WRONG physics lane: the run exits 0 on the
//! generic `[mpi]` lane while the case's two-temperature physics is dropped.
//! they are pinned as current behavior with a `KNOWN-ISSUE` label, NOT fixed
//! here (tests-only lane, zero production diff). pr #96 (open) flips the first
//! to a refusal; when it merges, the matching pin flips with it.
//!
//! findings: combo -> served / refused / known-issue (measured at mpirun -np 2)
//! ============================================================================
//!
//! | combo                              | verdict        | evidence                |
//! |------------------------------------|----------------|-------------------------|
//! | perfect, mu = 0 (inviscid)         | SERVED  [mpi]  | generic perfect-gas lane|
//! | perfect, mu > 0 (viscous)          | SERVED  [mpi]  | dedicated viscous kernel|
//! | perfect, sa turbulence             | SERVED  [mpi]  | dedicated sa kernel     |
//! | park2t, mu = 0 (inviscid 2t)       | SERVED [mpi park2t] | dedicated two-t lane|
//! | park2t, mu > 0 (viscous 2t, #96)   | KNOWN-ISSUE    | served on generic [mpi],|
//! |                                    | (silent diverg.)| no Landau-Teller substep|
//! | park2t, sa turbulence              | KNOWN-ISSUE    | same class as #96:      |
//! |                                    | (silent diverg.)| served on generic [mpi]|
//! | park5, body                        | SERVED [mpi park5] | rank-invariance lane, not serial parity |
//! | eqair, inviscid                    | SERVED  [mpi]  | eqair kernel            |
//! | cut, perfect, inviscid             | SERVED  [mpi cut]  | windowed cut lane|
//! | cut, perfect, viscous              | FALLBACK       | "serves the inviscid form|
//! |                                    |                | only" + serial rank-0   |
//! | cut, park2t                        | REFUSED exit 1 | "does not serve the park|
//! |                                    |                | two-temperature eos"    |
//! | perfect, sa, production filter     | REFUSED exit 2 | "sa_production_filter   |
//! |   = even_odd                       |                | serves the serial ... only" |
//! | engine cut (axi combustion + cut)  | SERVED axisymmetric-mpi-cut | windowed split-merge lane |
//!
//! the KNOWN-ISSUE rows are the manager's triage list: they are the #96 class
//! still live on main (pr #96 is open, not merged). a later fix flips their
//! assertions from "served on the wrong lane" to "refused"; until then the
//! fence documents the defect instead of hiding it.
//!
//! every test that invokes mpirun is `#[ignore]`d: bare `cargo test` has no
//! mpirun on the path, so the suite skips them and they run via the mpi gate
//! lane (case_gates.sh / manual mpirun). each march is tiny (a handful of
//! steps on a small grid) so the gate stays fast.

use std::path::{Path, PathBuf};
use std::process::{Command, Output};

fn bin() -> &'static str {
    env!("CARGO_BIN_EXE_nufor")
}

/// the openmpi runtime directory, when the loader cannot find it on its own.
/// distro packaging splits the mpicc runtime out of the default search path,
/// so the binary fails to start without this (box quirk: the runtime lives
/// under /usr/lib64/openmpi).
fn mpi_lib_dir() -> Option<&'static str> {
    [
        "/usr/lib64/openmpi/lib",
        "/usr/lib/x86_64-linux-gnu/openmpi/lib",
        "/usr/lib/openmpi/lib",
    ]
    .into_iter()
    .find(|dir| {
        Path::new(dir).join("libmpi_mpifh.so.40").exists()
            || Path::new(dir).join("libmpi_mpifh.so").exists()
    })
}

/// the mpirun launcher, when mpi is installed on this machine.
fn mpirun() -> Option<&'static str> {
    [
        "/usr/lib64/openmpi/bin/mpirun",
        "/usr/bin/mpirun",
        "/usr/local/bin/mpirun",
    ]
    .into_iter()
    .find(|p| Path::new(p).exists())
}

fn tmpdir(tag: &str) -> PathBuf {
    let d = std::env::temp_dir().join(format!("nufor_mpi_dispatch_{tag}_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(&d).unwrap();
    d
}

fn with_mpi_env(cmd: &mut Command) {
    if let Some(dir) = mpi_lib_dir() {
        let existing = std::env::var("LD_LIBRARY_PATH").unwrap_or_default();
        let joined = if existing.is_empty() {
            dir.to_string()
        } else {
            format!("{dir}:{existing}")
        };
        cmd.env("LD_LIBRARY_PATH", joined);
    }
}

/// the branch markers the dispatch prints. the spaces are load-bearing: a
/// bare `[mpi]` match would also hit `[mpi park2t]`, `[mpi park5]` and
/// `[mpi cut]`, so the dedicated-lane assertions key on the spaced forms.
const M_GENERIC: &str = "[mpi]";
const M_PARK2T: &str = "[mpi park2t]";
const M_PARK5: &str = "[mpi park5]";
const M_CUT: &str = "[mpi cut]";
const M_ENGINE_CUT: &str = "axisymmetric-mpi-cut";

/// a refusal / fallback fragment the dispatch prints on stderr.
const N_CUT_PARK2T: &str = "does not serve the park two-temperature eos";
const N_CUT_VISC: &str = "serves the inviscid form only";
const N_FALLBACK: &str = "falling back to the serial rank-0 march";
const N_SA_FILTER: &str = "sa_production_filter serves the serial";

/// the cut-lane body: a diamond whose faces the embedded boundary resolves.
const CUT_BODY: &str = "\
[body]
type = \"polygon\"
verts = [
  [0.75, 0.0],
  [1.0, 0.25],
  [1.25, 0.0],
  [1.0, -0.25]
]
";

/// the engine-cut body: a coarse chamber throat contour for the axisymmetric
/// combustion cut lane (the committed chamber-throat geometry, decimated).
const ENGINE_BODY: &str = "\
[body]
type = \"polygon\"
verts = [[0.000750, 0.099995], [0.050000, 0.080000], [0.100000, 0.045000], [0.165000, 0.100000], [0.000000, 0.100000]]
";

/// the knob set that selects one dispatch combo. every field maps to a axis
/// the dispatcher reads: eos, viscosity, turbulence, cut, mesh.
struct Opts {
    name: &'static str,
    equations: &'static str,
    eos: &'static str,
    gas: &'static str,
    mu: bool,
    turbulence: bool,
    sa_filter: bool,
    cut: bool,
    body_sphere: bool,
    engine: bool,
}

impl Default for Opts {
    fn default() -> Self {
        Self {
            name: "dispatch",
            equations: "euler_2d",
            eos: "perfect",
            gas: "air",
            mu: false,
            turbulence: false,
            sa_filter: false,
            cut: false,
            body_sphere: false,
            engine: false,
        }
    }
}

/// build the case toml for one combo. the shared body is the planar euler
/// shape the probes ran: supersonic inflow left, supersonic outflow right,
/// slip walls top and bottom, a uniform seed, and a step cap so the march is
/// tiny. the sa and engine variants swap their own blocks in.
fn case_toml(o: &Opts) -> String {
    if o.engine {
        return engine_case(o);
    }
    let mut s = String::new();
    s.push_str("schema_version = 1\n\n");
    s.push_str(&format!(
        "[metadata]\nname = \"{}\"\ncase_revision = 1\n\n",
        o.name
    ));

    // [physics]: the eos, the gas, and the viscosity that routes the run.
    s.push_str("[physics]\n");
    s.push_str(&format!("equations = \"{}\"\n", o.equations));
    let (gamma, gas_constant) = match o.eos {
        "park2t" | "park5" => ("1.4", "296.8"),
        _ => ("1.4", "287.0"),
    };
    s.push_str(&format!("gamma = {gamma}\ngas_constant = {gas_constant}\n"));
    s.push_str(&format!("eos = \"{}\"\n", o.eos));
    if o.eos == "park2t" || o.eos == "park5" {
        s.push_str(&format!("gas = \"{}\"\n", o.gas));
    }
    if o.mu || o.turbulence {
        s.push_str("mu = 1.716e-5\npr = 0.72\n");
    }
    if o.turbulence {
        s.push_str("wall_temperature = 0.0\n\n");
        s.push_str("[physics.turbulence]\n");
        s.push_str("nu_tilde_inf = 3.0e-6\npr_t = 0.9\n");
        if o.sa_filter {
            s.push_str("sa_production_filter = \"even_odd\"\n");
        }
    }
    if o.cut {
        // cut rides the physics block as wall_representation.
        s.push_str("\nwall_representation = \"cut\"\n");
    }
    s.push('\n');

    // [mesh]: small and fast. cut and eqair keep their probed extents.
    s.push_str("[mesh]\n");
    if o.cut {
        s.push_str("nx = 64\nny = 32\nx0 = 0.0\nx1 = 2.0\ny0 = -0.5\ny1 = 0.5\n");
    } else if o.eos == "eqair" {
        s.push_str("nx = 64\nny = 16\nx0 = 0.0\nx1 = 8.0\ny0 = -3.5\ny1 = 3.5\n");
    } else {
        s.push_str("nx = 64\nny = 16\nx0 = 0.0\nx1 = 1.0\ny0 = 0.0\ny1 = 0.25\n");
    }
    s.push_str("source = \"uniform\"\n\n");

    // [initial_condition]: a uniform seed. the density/pressure follow the
    // eos so the closure reads a physical state.
    s.push_str("[initial_condition]\ntype = \"uniform\"\n");
    match o.eos {
        "park2t" => s.push_str("rho = 1.4e-5\nu = 0.0\np = 1.0\n"),
        "park5" => s.push_str("rho = 0.01\nu = 1000.0\np = 500.0\n"),
        "eqair" => s.push_str("rho = 0.01\nu = 6691.0\np = 685.0\n"),
        _ if o.turbulence => s.push_str("rho = 1.2\nu = 12.0\np = 101325.0\n"),
        _ => s.push_str("rho = 1.2\nu = 0.0\np = 101325.0\n"),
    }
    s.push('\n');

    // [body]: the sphere for the park5 body combo, the diamond for cut.
    if o.body_sphere {
        s.push_str("[body]\ntype = \"sphere\"\nr = 0.05\ncx = 0.5\ncy = 0.125\n\n");
    }

    // [boundaries]: sa runs a duct (outflow + wall); everything else is a
    // supersonic channel with a matching inflow state.
    s.push_str("[boundaries]\n");
    if o.turbulence {
        s.push_str(
            "left = \"outflow\"\nright = \"outflow\"\nbottom = \"wall\"\ntop = \"outflow\"\n\n",
        );
    } else {
        s.push_str("left = \"supersonic_inflow\"\nright = \"supersonic_outflow\"\n");
        s.push_str("bottom = \"slip_wall\"\ntop = \"slip_wall\"\n\n");
        s.push_str("[boundaries.inflow_state]\n");
        match o.eos {
            "park2t" => s.push_str("rho = 1.4e-5\nu = 0.0\np = 1.0\n"),
            "park5" => s.push_str("rho = 0.01\nu = 1000.0\np = 500.0\n"),
            "eqair" => s.push_str("rho = 0.01\nu = 6691.0\np = 685.0\n"),
            _ => s.push_str("rho = 1.2\nu = 0.0\np = 101325.0\n"),
        }
        s.push('\n');
    }

    s.push_str("[numerics]\nflux = \"hllc\"\nreconstruction = \"muscl\"\ncfl = 0.4\n");
    if o.cut {
        s.push_str("threads = 1\n");
    }
    s.push('\n');

    // [time]: a step cap ends the march; the far-off final time keeps the
    // stop decision on the cap alone. sa keeps its probed physical time.
    s.push_str("[time]\n");
    if o.turbulence {
        s.push_str("final_time = 0.002\nmax_steps = 20\n");
    } else {
        s.push_str("final_time = 1.0e30\nmax_steps = 12\n");
    }
    s.push_str("restart_out = \"restart.nuf2\"\n\n");

    s.push_str("[output]\ninterval_steps = 100000\nformats = [\"vtk\"]\nfields = [\"rho\"]\n");

    if o.cut {
        s.push('\n');
        s.push_str(CUT_BODY);
    }
    s
}

/// the axisymmetric engine-cut case: combustion eos + cut wall rides the
/// windowed split-merge lane, announced by the `axisymmetric-mpi-cut` marker.
fn engine_case(o: &Opts) -> String {
    let mut s = String::new();
    s.push_str("schema_version = 1\n\n");
    s.push_str(&format!(
        "[metadata]\nname = \"{}\"\ncase_revision = 1\n\n",
        o.name
    ));
    s.push_str("[physics]\n");
    s.push_str("equations = \"euler_axi\"\ngamma = 1.2\ngas_constant = 527.2\n");
    s.push_str("wall_representation = \"cut\"\neos = \"combustion\"\ngas = \"h2o2\"\nchemistry = \"on\"\n\n");
    s.push_str("[physics.injection]\n");
    s.push_str("H2 = 0.01583304\nO2 = 0.07194470\nH2O = 0.77605355\nOH = 0.11605824\n");
    s.push_str("H = 0.00232724\nO = 0.01719592\nHO2 = 0.00049223\nH2O2 = 0.00009298\n\n");
    s.push_str("[mesh]\nnx = 64\nny = 24\nx0 = 0.0\nx1 = 0.165\ny0 = 0.0\ny1 = 0.1\nsource = \"uniform\"\n\n");
    s.push_str("[initial_condition]\ntype = \"quasi1d\"\np0 = 7.0e6\nt0 = 3676.53\n\n");
    s.push_str("[boundaries]\nleft = \"reservoir_inflow\"\nright = \"subsonic_outflow\"\n");
    s.push_str("bottom = \"slip_wall\"\ntop = \"slip_wall\"\ninjector_area = 7.014600e-04\n\n");
    s.push_str("[boundaries.outflow_state]\np = 542900.0\n\n");
    s.push_str("[boundaries.inflow_state]\nrho = 6.191099\nu = 0.0\nv = 0.0\np = 12000000.0\n\n");
    s.push_str(
        "[numerics]\nflux = \"hllc\"\nreconstruction = \"muscl\"\ncfl = 0.3\nthreads = 1\n\n",
    );
    s.push_str("[time]\nfinal_time = 1.0e30\nmax_steps = 8\nrestart_out = \"restart.nuf2\"\n\n");
    s.push_str("[output]\ninterval_steps = 100000\nformats = [\"vtk\"]\nfields = [\"rho\"]\n\n");
    s.push_str(ENGINE_BODY);
    s
}

/// run the case under mpirun at the given rank count, return the combined
/// output and the exit status. the launcher flags match the existing mpi
/// gates (--allow-run-as-root --oversubscribe); the env carries the openmpi
/// runtime path.
fn run_mpi(dir: &Path, np: usize) -> Output {
    let mpirun = mpirun().expect("mpirun not found");
    let mut cmd = Command::new(mpirun);
    cmd.current_dir(dir)
        .args(["--allow-run-as-root", "--oversubscribe"])
        .args(["-np", &np.to_string()])
        .arg(bin())
        .args(["run", "case.toml"]);
    with_mpi_env(&mut cmd);
    cmd.output().unwrap()
}

/// write the case, run it under mpirun, and hand back the stdout/stderr/exit.
fn march(o: &Opts, np: usize) -> (PathBuf, String, String, Option<i32>) {
    let dir = tmpdir(o.name);
    std::fs::write(dir.join("case.toml"), case_toml(o)).unwrap();
    let out = run_mpi(&dir, np);
    let stdout = String::from_utf8_lossy(&out.stdout).into_owned();
    let stderr = String::from_utf8_lossy(&out.stderr).into_owned();
    (dir, stdout, stderr, out.status.code())
}

/// a served combo: exit 0, the named lane marker in stdout, and the restart
/// file present (the march really ran, not an early exit).
fn assert_served(o: &Opts, marker: &str) {
    let (dir, stdout, stderr, code) = march(o, 2);
    assert_eq!(
        code,
        Some(0),
        "{}: served combo must exit 0 (code {code:?})\nstdout: {stdout}\nstderr: {stderr}",
        o.name
    );
    assert!(
        stdout.contains(marker),
        "{}: served combo must report the `{marker}` lane marker\nstdout: {stdout}\nstderr: {stderr}",
        o.name
    );
    assert!(
        dir.join("restart.nuf2").exists(),
        "{}: served combo must write the restart file (liveness)\nstdout: {stdout}\nstderr: {stderr}",
        o.name
    );
    let _ = std::fs::remove_dir_all(&dir);
}

/// a refused combo: nonzero exit and the refusal fragment on stderr.
fn assert_refused(o: &Opts, refusal: &str) {
    let (dir, stdout, stderr, code) = march(o, 2);
    assert!(
        code != Some(0),
        "{}: refused combo must exit nonzero (got 0)\nstdout: {stdout}\nstderr: {stderr}",
        o.name
    );
    assert!(
        stderr.contains(refusal),
        "{}: refused combo must print `{refusal}` on stderr\nstdout: {stdout}\nstderr: {stderr}",
        o.name
    );
    let _ = std::fs::remove_dir_all(&dir);
}

// ---------------------------------------------------------------------------
// served combos
// ---------------------------------------------------------------------------

/// perfect gas, inviscid: the generic perfect-gas lane serves it.
#[test]
#[ignore]
fn perfect_inviscid_is_served_on_the_generic_lane() {
    let o = Opts {
        name: "perfect-inviscid",
        ..Default::default()
    };
    assert_served(&o, M_GENERIC);
}

/// perfect gas, viscous: the dedicated perfect-gas viscous kernel serves it
/// on the same bare `[mpi]` marker (the viscous port is its own kernel, not a
/// separate branch label).
#[test]
#[ignore]
fn perfect_viscous_is_served_on_the_generic_lane() {
    let o = Opts {
        name: "perfect-viscous",
        mu: true,
        ..Default::default()
    };
    assert_served(&o, M_GENERIC);
}

/// perfect gas with sa turbulence: the dedicated sa kernel serves it on the
/// bare `[mpi]` marker.
#[test]
#[ignore]
fn perfect_sa_is_served_on_the_generic_lane() {
    let o = Opts {
        name: "perfect-sa",
        equations: "rans_2d_sa",
        mu: true,
        turbulence: true,
        ..Default::default()
    };
    assert_served(&o, M_GENERIC);
}

/// park2t, inviscid: the dedicated two-temperature lane serves it. the marker
/// carries the space so the assertion cannot be satisfied by the generic
/// lane's bare `[mpi]`.
#[test]
#[ignore]
fn park2t_inviscid_is_served_on_the_park2t_lane() {
    let o = Opts {
        name: "park2t-inviscid",
        eos: "park2t",
        gas: "n2",
        ..Default::default()
    };
    assert_served(&o, M_PARK2T);
}

/// park5 with a body: the park5 lane serves it. the contract is RANK
/// INVARIANCE, not serial parity (the mpi path is a different discretisation
/// of the same physics), so this fence only pins that the lane is claimed.
#[test]
#[ignore]
fn park5_body_is_served_on_the_park5_lane() {
    let o = Opts {
        name: "park5-body",
        eos: "park5",
        gas: "n2",
        body_sphere: true,
        ..Default::default()
    };
    assert_served(&o, M_PARK5);
}

/// equilibrium air, inviscid: the eqair kernel serves it on the bare `[mpi]`
/// marker.
#[test]
#[ignore]
fn eqair_inviscid_is_served_on_the_generic_lane() {
    let o = Opts {
        name: "eqair-inviscid",
        eos: "eqair",
        ..Default::default()
    };
    assert_served(&o, M_GENERIC);
}

/// planar cut, perfect, inviscid: the windowed cut lane serves it.
#[test]
#[ignore]
fn cut_inviscid_is_served_on_the_cut_lane() {
    let o = Opts {
        name: "cut-inviscid",
        cut: true,
        ..Default::default()
    };
    assert_served(&o, M_CUT);
}

/// engine cut (axisymmetric combustion + cut wall): the windowed split-merge
/// lane serves it, announced by the `axisymmetric-mpi-cut` marker.
#[test]
#[ignore]
fn engine_cut_is_served_on_the_axisymmetric_cut_lane() {
    let o = Opts {
        name: "engine-cut",
        engine: true,
        ..Default::default()
    };
    assert_served(&o, M_ENGINE_CUT);
}

// ---------------------------------------------------------------------------
// refused combos
// ---------------------------------------------------------------------------

/// planar cut + park2t: the cut lane refuses the two-temperature eos (its
/// scope is the euler operator; the vibrational substep rides the serial
/// march's loop tail). nonzero exit plus the refusal message.
#[test]
#[ignore]
fn cut_park2t_is_refused() {
    let o = Opts {
        name: "cut-park2t",
        eos: "park2t",
        gas: "n2",
        cut: true,
        ..Default::default()
    };
    assert_refused(&o, N_CUT_PARK2T);
}

/// sa production filter under mpi: the filter lives in the serial rust sa
/// kernels and cannot reach the fortran rans core, so the dispatch refuses
/// loudly instead of dropping the requested numerics.
#[test]
#[ignore]
fn sa_production_filter_is_refused() {
    let o = Opts {
        name: "sa-filter",
        equations: "rans_2d_sa",
        mu: true,
        turbulence: true,
        sa_filter: true,
        ..Default::default()
    };
    assert_refused(&o, N_SA_FILTER);
}

// ---------------------------------------------------------------------------
// fallback combos (served, but on the serial rank-0 march, not an mpi lane)
// ---------------------------------------------------------------------------

/// planar cut + viscous: the viscous cut term is not windowable yet (the
/// interior momentum stencil's reach is unbounded across solid runs), so the
/// run announces the inviscid-only scope and falls back to the serial rank-0
/// march. exit 0, but NOT on the `[mpi cut]` lane: the fallback notice is the
/// proof it did not claim a parallel lane.
#[test]
#[ignore]
fn cut_viscous_falls_back_to_serial() {
    let o = Opts {
        name: "cut-viscous",
        cut: true,
        mu: true,
        ..Default::default()
    };
    let (dir, stdout, stderr, code) = march(&o, 2);
    assert_eq!(
        code,
        Some(0),
        "cut-viscous: the fallback must still exit 0 (code {code:?})\nstdout: {stdout}\nstderr: {stderr}"
    );
    assert!(
        stderr.contains(N_CUT_VISC) && stderr.contains(N_FALLBACK),
        "cut-viscous: the fallback must announce the inviscid-only scope and \
         the serial rank-0 handoff\nstdout: {stdout}\nstderr: {stderr}"
    );
    assert!(
        !stdout.contains(M_CUT),
        "cut-viscous: the fallback must NOT claim the `[mpi cut]` lane\nstdout: {stdout}"
    );
    let _ = std::fs::remove_dir_all(&dir);
}

// ---------------------------------------------------------------------------
// KNOWN-ISSUE combos (silent divergence, see findings in the file header)
// ---------------------------------------------------------------------------

/// KNOWN-ISSUE: silent divergence, see findings.
///
/// eos = park2t with mu > 0 (the #96 case). under mpirun the run is SERVED on
/// the generic `[mpi]` lane and exits 0, but that lane is a perfect-gas march
/// with NO Landau-Teller vibrational substep: it drops the two-temperature
/// physics the serial park2t march runs every step. this is the defect class
/// pr #96 fixes. the pin below asserts the CURRENT (wrong) behavior so the
/// fence documents it; it is NOT a fix. when pr #96 merges, this combo becomes
/// a refusal (nonzero exit) and this assertion must flip with it.
#[test]
#[ignore]
fn park2t_viscous_silently_diverges_on_the_generic_lane() {
    let o = Opts {
        name: "park2t-viscous",
        eos: "park2t",
        gas: "n2",
        mu: true,
        ..Default::default()
    };
    let (dir, stdout, stderr, code) = march(&o, 2);
    // KNOWN-ISSUE: served on the wrong lane. exit 0 + the bare `[mpi]` marker
    // + NO `[mpi park2t]` marker = the two-temperature physics was dropped.
    assert_eq!(
        code,
        Some(0),
        "KNOWN-ISSUE (#96): park2t viscous currently exits 0 on the generic \
         lane; a nonzero exit means pr #96 landed and this pin must flip to a \
         refusal assertion\nstdout: {stdout}\nstderr: {stderr}"
    );
    assert!(
        stdout.contains(M_GENERIC),
        "KNOWN-ISSUE (#96): expected the generic `[mpi]` lane to serve this \
         combo today\nstdout: {stdout}\nstderr: {stderr}"
    );
    assert!(
        !stdout.contains(M_PARK2T),
        "KNOWN-ISSUE (#96): the `[mpi park2t]` lane must NOT appear; its \
         presence would mean the two-temperature substep ran and the defect \
         is already fixed\nstdout: {stdout}"
    );
    let _ = std::fs::remove_dir_all(&dir);
}

/// KNOWN-ISSUE: silent divergence, see findings.
///
/// eos = park2t with sa turbulence (rans_2d_sa). same class as #96: the run
/// is SERVED on the generic `[mpi]` rans lane and exits 0, but that lane has
/// no Landau-Teller vibrational substep, so the two-temperature physics the
/// serial park2t+sa march runs is dropped. pinned as current behavior, not
/// fixed here; a fix flips this to a refusal.
#[test]
#[ignore]
fn park2t_sa_silently_diverges_on_the_generic_lane() {
    let o = Opts {
        name: "park2t-sa",
        eos: "park2t",
        gas: "n2",
        equations: "rans_2d_sa",
        mu: true,
        turbulence: true,
        ..Default::default()
    };
    let (dir, stdout, stderr, code) = march(&o, 2);
    // KNOWN-ISSUE: served on the wrong lane, two-temperature physics dropped.
    assert_eq!(
        code,
        Some(0),
        "KNOWN-ISSUE: park2t sa currently exits 0 on the generic rans lane; a \
         nonzero exit means a fix landed and this pin must flip to a refusal \
         assertion\nstdout: {stdout}\nstderr: {stderr}"
    );
    assert!(
        stdout.contains(M_GENERIC),
        "KNOWN-ISSUE: expected the generic `[mpi]` rans lane to serve this \
         combo today\nstdout: {stdout}\nstderr: {stderr}"
    );
    assert!(
        !stdout.contains(M_PARK2T),
        "KNOWN-ISSUE: the `[mpi park2t]` lane must NOT appear for the sa \
         variant; its presence would mean the vibrational substep ran\nstdout: {stdout}"
    );
    let _ = std::fs::remove_dir_all(&dir);
}
