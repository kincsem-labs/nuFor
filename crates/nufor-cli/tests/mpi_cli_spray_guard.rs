//! cli-level mpi gate for the spray leg's single-rank guard.
//!
//! the Lagrangian spray leg (`[physics.spray]`) is serial single-writer
//! state: the parcels, their accounting and the deposit are one rank's
//! work. the axisymmetric combustion march it rides has no all-rank mpi
//! kernel -- the li2004 fortran core (`nuforcombmpi.f90`) is annular-only
//! and serves the planar lane, not `run_case_axi` -- so a spray case under
//! `mpirun -np N` refuses the replicated all-rank march and falls to the
//! loud rank-0 fallback, the one serial writer the guard leaves standing.
//! the non-root ranks stand down silently (the #56 one-writer idiom), which
//! keeps them off the report html.
//!
//! this gate pins that contract at np=2 on a tiny closed-chamber spray case:
//!
//! - the run exits 0;
//! - the spray fallback notice appears EXACTLY once, and names the cause
//!   ("single-writer serial state"); rank 0 announces, the non-root rank
//!   stands down silently;
//! - no GRIP line (the annular combustion kernel's signature) appears;
//! - one march summary, one report: the single writer produces the field;
//! - the np field is BITWISE equal to the serial field: rank 0 runs the
//!   untouched serial march, exactly as the serial run does;
//! - the serial run carries no notice at all: the guard is a no-op
//!   outside mpirun.
//!
//! the fixture is a closed slip-wall chamber with a seeded droplet lattice:
//! the march moves the field (liveness) while the grid stays tiny (8x8, 40
//! steps). the case is the committed engine-injection-cli shape scaled down.

use std::path::{Path, PathBuf};
use std::process::{Command, Output};

fn bin() -> &'static str {
    env!("CARGO_BIN_EXE_nufor")
}

/// the openmpi runtime directory, when the loader cannot find it on its
/// own. distro packaging splits the mpicc runtime out of the default
/// search path.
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
    let d = std::env::temp_dir().join(format!("nufor_mpi_spray_{tag}_{}", std::process::id()));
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

/// the case name; the runner keys its outputs off it.
const CASE_NAME: &str = "spray-guard";

/// the notice's shared tail (the axisymmetric lanes announce with the
/// same words) and the token that names why THIS one cannot serve: the
/// spray leg's single-writer serial state.
const NOTICE_TAIL: &str = "falling back to the serial rank-0 march";
const NOTICE_CAUSE: &str = "single-writer serial state";

/// the tiny closed-chamber spray fixture: the committed engine-injection-cli
/// physics block (axisymmetric, combustion, h2o2, seeded droplet lattice)
/// scaled to an 8x8 grid and 40 steps so the gate stays fast. the droplets
/// evaporate and deposit, so the march actually moves the field (liveness).
fn spray_case() -> String {
    [
        "schema_version = 1\n\n",
        "[metadata]\nname = \"spray-guard\"\n\n",
        "[physics]\nequations = \"euler_axi\"\neos = \"combustion\"\ngas = \"h2o2\"\nchemistry = \"off\"\n",
        "gas_constant = 288.4\ngamma = 1.2\n\n",
        "[physics.injection]\nO2 = 0.23\nN2 = 0.77\n\n",
        "[physics.spray]\nmode = \"inject\"\nd0_m = 2.0e-5\nn_parcels = 256\n",
        "diffusivity_m2_s = 2.0e-5\ngas_viscosity_pa_s = 3.5e-5\n",
        "injection_velocity_m_s = 20.0\ny_surface = 0.5\nvapor_species = \"H2\"\n\n",
        "[physics.spray.fuel]\nrho_l = 800.0\nlatent_heat = 400000.0\ncp_l = 2400.0\n",
        "surface_tension = 0.02\nviscosity_l = 5.0e-4\nmolar_mass = 0.100\n",
        "boiling_temperature = 400.0\n\n",
        "[mesh]\nnx = 8\nny = 8\nx0 = 0.0\nx1 = 0.03\ny0 = 0.0\ny1 = 0.03\nsource = \"uniform\"\n\n",
        "[initial_condition]\ntype = \"uniform\"\nrho = 10.0\nu = 0.0\np = 3.75e6\nt = 1300.0\n\n",
        "[boundaries]\nleft = \"slip_wall\"\nright = \"slip_wall\"\nbottom = \"slip_wall\"\ntop = \"slip_wall\"\n\n",
        "[numerics]\nflux = \"hllc\"\nreconstruction = \"muscl\"\ncfl = 0.4\nthreads = 1\n\n",
        "[time]\nfinal_time = 0.0\nmax_steps = 40\n\n",
        "[output]\nformats = [\"vtk\"]\ninterval_steps = 1000\nfields = [\"rho\"]\n",
    ]
    .concat()
}

struct Run {
    stdout: String,
    stderr: String,
    field: Vec<u8>,
}

/// run the case once, serial or under mpirun, and read the field the
/// runner wrote next to the case.
fn run_once(dir: &Path, np: Option<usize>) -> Run {
    let mut cmd = if let Some(np) = np {
        let launcher = mpirun().expect("mpirun not found");
        let mut c = Command::new(launcher);
        c.args(["--allow-run-as-root", "--oversubscribe"])
            .args(["-np", &np.to_string()]);
        c.arg(bin()).arg("run");
        c
    } else {
        let mut c = Command::new(bin());
        c.arg("run");
        c
    };
    cmd.current_dir(dir).arg("case.toml");
    with_mpi_env(&mut cmd);
    let out: Output = cmd.output().unwrap();
    let stdout = String::from_utf8_lossy(&out.stdout).into_owned();
    let stderr = String::from_utf8_lossy(&out.stderr).into_owned();
    assert!(
        out.status.success(),
        "np={np:?} run failed with {:?}\n{stdout}\n{stderr}",
        out.status.code()
    );
    let field =
        std::fs::read(dir.join(format!("{CASE_NAME}.vtk"))).expect("the runner wrote the field");
    assert!(!field.is_empty(), "the runner wrote an empty field");
    Run {
        stdout,
        stderr,
        field,
    }
}

/// the density plane of the snapshot, for the liveness check.
fn density_plane(bytes: &[u8]) -> Vec<f64> {
    let text = String::from_utf8_lossy(bytes);
    let marker = "SCALARS density double 1\nLOOKUP_TABLE default\n";
    let start = text
        .find(marker)
        .map(|i| i + marker.len())
        .expect("the density field");
    let rest = &text[start..];
    let end = rest
        .find("\nSCALARS ")
        .or_else(|| rest.find("\nPOINT_DATA "))
        .unwrap_or(rest.len());
    rest[..end]
        .split_whitespace()
        .map(|v| v.parse().unwrap())
        .collect()
}

#[test]
fn spray_under_mpirun_falls_back_to_one_serial_writer() {
    let case = spray_case();
    let dir = tmpdir("guard");
    std::fs::write(dir.join("case.toml"), &case).unwrap();

    // the serial reference: the guard must be a no-op here. no notice,
    // and the march must have left the seed (liveness: a field that never
    // moved would make the byte comparison below trivial).
    let serial = run_once(&dir, None);
    assert!(
        !serial.stderr.contains(NOTICE_TAIL) && !serial.stdout.contains(NOTICE_TAIL),
        "the serial run announced the mpi fallback; the guard must be a no-op outside mpirun \
         (stdout: {} stderr: {})",
        serial.stdout,
        serial.stderr
    );
    let rho = density_plane(&serial.field);
    assert!(!rho.is_empty(), "the field carries no density samples");
    let (lo, hi) = rho
        .iter()
        .fold((f64::MAX, f64::MIN), |(lo, hi), v| (lo.min(*v), hi.max(*v)));
    assert!(
        hi > lo,
        "the serial field is uniform (rho = {lo}); the spray march moved nothing"
    );

    // mpirun is required for the guard leg; skip it gracefully where the
    // launcher is not installed (the serial leg above always runs).
    if mpirun().is_none() {
        eprintln!("mpirun not found; skipping the np=2 guard leg");
        let _ = std::fs::remove_dir_all(&dir);
        return;
    }

    let r = run_once(&dir, Some(2));
    let log = format!("{}{}", r.stdout, r.stderr);

    // (a) one announcing writer: rank 0 announces the fallback and marches;
    // the non-root rank stands down silently.
    assert_eq!(
        log.matches(NOTICE_TAIL).count(),
        1,
        "np=2: the fallback notice must appear exactly once, from the writer alone \
         (stdout: {} stderr: {})",
        r.stdout,
        r.stderr
    );
    assert!(
        log.contains(NOTICE_CAUSE),
        "np=2: the notice must name the single-writer serial cause (stderr: {})",
        r.stderr
    );

    // (b) the annular kernel's signature is gone: the li2004 fortran core
    // never ran for this axisymmetric spray case.
    assert!(
        !log.contains("GRIP"),
        "np=2: GRIP appeared; the annular combustion kernel ran for an axisymmetric spray case \
         (stdout: {} stderr: {})",
        r.stdout,
        r.stderr
    );

    // (c) single writer: one march summary, one report.
    assert_eq!(
        r.stdout.matches("think: axisymmetric").count(),
        1,
        "np=2: the march summary must appear once, from the writer alone (stdout: {})",
        r.stdout
    );
    assert_eq!(
        r.stdout.matches("report:").count(),
        1,
        "np=2: the report must appear once, from the writer alone (stdout: {})",
        r.stdout
    );

    // (d) rank invariance: rank 0 runs the untouched serial march, so its
    // field is the serial field, byte for byte.
    assert_eq!(
        serial.field.len(),
        r.field.len(),
        "np=2 field length changed vs the serial march"
    );
    assert_eq!(
        serial.field, r.field,
        "np=2 field is not bitwise identical to the serial field"
    );
    let _ = std::fs::remove_dir_all(&dir);
}
