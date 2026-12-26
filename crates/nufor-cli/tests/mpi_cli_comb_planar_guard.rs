//! cli-level mpi gate for the planar combustion lane's rank guard.
//!
//! the mpi nine-species combustion kernel (`nuforcombmpi.f90`) is
//! annular-only: its conservative update r-weights the radial flux by the
//! face radii and carries a p/rc source. before the guard, `mpirun -np N`
//! on a planar `euler_2d` combustion case -- the ramjet-duct shape,
//! `y0 = 0` -- routed through that kernel anyway (the dispatch gated on
//! mechanism, viscosity and body, but never on the geometry): the
//! innermost face radius collapses to zero, the p/rc source runs away,
//! the density goes negative and the GRIP positivity guard clamps it.
//! measured on cases/ramjet-duct (li2004-h2, 120x16, 20 steps): serial
//! marches the uniform inflow exactly (density ratio 1.00, peak 2.24e4 Pa);
//! the annular kernel at np=1 blows the peak pressure to 5.87e8 Pa (direct
//! field readout, cases/mpi-hardening/receipts/combustion-bug-fields.json)
//! and marks GRIP at the inflow at every rank count.
//!
//! the guard (run_case_2d) refuses to claim a planar combustion case for
//! the mpi lane and falls through to the serial rank-0 march -- the same
//! one-writer idiom as the o-grid guard. the contract checked here, at
//! np=2 on a tiny planar blast-seeded combustion case:
//!
//! - the run exits 0;
//! - the fallback notice appears EXACTLY once, and names the lane
//!   (rank 0 announces; the non-root rank stands down silently);
//! - no GRIP line (the fortran comb kernel's signature) appears anywhere;
//! - one march summary, one report: the single writer produces the field;
//! - the np field is BITWISE equal to the serial field: rank 0 runs the
//!   untouched serial march, exactly as the serial run does;
//! - the serial run carries no notice at all: the guard is a no-op
//!   outside mpirun.
//!
//! the fixture is a planar blast wave in li2004-h2 (the ramjet-duct
//! physics block with y0 = 0): the fireball makes the march actually
//! move the field (liveness) while the grid stays tiny (32x12, 20 steps).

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
    let d = std::env::temp_dir().join(format!("nufor_mpi_comb_{tag}_{}", std::process::id()));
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

/// the plane case name; the runner keys its outputs off it.
const CASE_NAME: &str = "comb-planar-guard";

/// the notice's shared tail (the axisymmetric lanes announce with the
/// same words) and the token that names why this one cannot serve.
const NOTICE_TAIL: &str = "falling back to the serial rank-0 march";
const NOTICE_CAUSE: &str = "annular-only";

/// the planar combustion fixture: the ramjet-duct physics block
/// (li2004-h2, chemistry on) with y0 = 0, a blast seed so the march
/// moves the field, and a tiny grid so the gate stays fast.
fn planar_case() -> String {
    [
        "schema_version = 1\n\n",
        "[metadata]\nname = \"comb-planar-guard\"\n\n",
        "[physics]\nequations = \"euler_2d\"\ngamma = 1.4\ngas_constant = 287.0\n",
        "eos = \"combustion\"\nmechanism = \"li2004-h2\"\nchemistry = \"on\"\n\n",
        "[physics.injection]\nH2 = 0.008731\nO2 = 0.230983\nN2 = 0.760286\n\n",
        "[mesh]\nnx = 32\nny = 12\nx0 = 0.0\nx1 = 0.4\ny0 = 0.0\ny1 = 0.1\n",
        "source = \"uniform\"\n\n",
        "[initial_condition]\ntype = \"blast\"\nradius = 0.05\n",
        "[initial_condition.ambient]\n",
        "rho = 0.058\nu = 0.0\nv = 0.0\np = 20000.0\nt = 1200.0\n\n",
        "[initial_condition.fireball]\n",
        "rho = 0.07\nu = 0.0\nv = 0.0\np = 60000.0\nt = 1200.0\n\n",
        "[boundaries]\nleft = \"supersonic_inflow\"\nright = \"supersonic_outflow\"\n",
        "bottom = \"slip_wall\"\ntop = \"slip_wall\"\n\n",
        "[boundaries.inflow_state]\n",
        "rho = 0.05807200929152149\nu = 2083.132256963057\nv = 0.0\np = 20000.0\nt = 1200.0\n\n",
        "[numerics]\nflux = \"hllc\"\nreconstruction = \"muscl\"\ncfl = 0.3\nthreads = 1\n\n",
        "[time]\nfinal_time = 1.0e30\nmax_steps = 20\n\n",
        "[output]\ninterval_steps = 100000\nformats = [\"vtk\"]\nfields = [\"rho\"]\n",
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
fn planar_combustion_under_mpirun_falls_back_to_one_serial_writer() {
    let case = planar_case();
    let dir = tmpdir("guard");
    std::fs::write(dir.join("case.toml"), &case).unwrap();

    // the serial reference: the guard must be a no-op here. no notice,
    // and the march must have left the blast seed (liveness: a field
    // that never moved would make the byte comparison below trivial).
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
        "the serial field is uniform (rho = {lo}); the march moved nothing"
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
        "np=2: the notice must name the annular-only cause (stderr: {})",
        r.stderr
    );

    // (b) the annular kernel's signature is gone: the GRIP positivity
    // guard fired on every planar run before the guard landed.
    assert!(
        !log.contains("GRIP"),
        "np=2: GRIP appeared; the annular combustion kernel still ran for a planar case \
         (stdout: {} stderr: {})",
        r.stdout,
        r.stderr
    );

    // (c) single writer: one march summary, one report.
    assert_eq!(
        r.stdout.matches("think: 2d").count(),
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
