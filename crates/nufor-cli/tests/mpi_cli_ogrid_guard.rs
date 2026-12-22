//! cli-level mpi gate for the curvilinear o-grid lane's rank guard.
//!
//! the o-grid runner (`run_case_axi_curv`, selected by
//! `[mesh] source = "sphere-cone-o-grid"`) has no mpi decomposition:
//! before the guard, `mpirun -np N` ran the full serial march on EVERY
//! rank and every rank raced rank 0 onto the same output files (one
//! summary and one "wrote:" line PER RANK, all aiming at the single vtk
//! path). that race was measured on the curv-axi-twin commission and
//! recorded there as the lane's open finding
//! (`cases/curv-axi-twin/PROVENANCE.md`). the guard at the top of the
//! runner stands the non-root ranks down with a loud notice, so one
//! announcing writer produces the field.
//!
//! the contract checked here, at np=2..3 on a tiny capsule o-grid:
//!
//! - the run exits 0;
//! - the fallback notice appears EXACTLY once and names the o-grid lane
//!   (rank 0 announces; the non-root ranks stand down silently after
//!   finalizing);
//! - single writer: one march summary, one field write, one report --
//!   the duplicated-writer signature is gone;
//! - the np field is BITWISE equal to the serial field: rank 0 runs the
//!   untouched serial march, so its bytes are the serial bytes (the
//!   curvilinear kernel is deterministic single-threaded f64 arithmetic;
//!   the serial twin's committed record proves that invariance,
//!   `cases/curv-axi-twin`);
//! - the serial run carries no notice at all: the guard is a no-op
//!   outside mpirun.
//!
//! the fixture is the capsule geometry of the curvilinear unit tests
//! (`crates/nufor-core/tests/curvilinear.rs:11`) at 32x16, capped at 20
//! steps: small enough for the gate, marched far enough that the density
//! field leaves the uniform seed (liveness).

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
    let d = std::env::temp_dir().join(format!("nufor_mpi_ogrid_{tag}_{}", std::process::id()));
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

/// the case name; every output the runner leaves keys off it.
const CASE_NAME: &str = "ogrid-mpi-guard";

/// the notice's shared tail (the other axisymmetric lanes announce with
/// the same words) and the prefix that names this lane.
const NOTICE_TAIL: &str = "falling back to the serial rank-0 march";
const NOTICE_LANE: &str = "curvilinear o-grid";

/// the tiny o-grid fixture: the capsule of the curvilinear unit tests
/// (sphere-cone rn 1.9, delta 9.5663 deg, rb 2.365, xc 3.9), the M22
/// eqair freestream the lane's tests use, 32x16 cells, 20 steps. the
/// far-off final time keeps the stop decision on the step cap alone,
/// the schedule convention the engine-cut and curv-axi-twin fixtures
/// use.
fn ogrid_case() -> String {
    let mut s = String::new();
    s.push_str("schema_version = 1\n\n[metadata]\nname = \"ogrid-mpi-guard\"\n\n");
    s.push_str("[physics]\nequations = \"euler_axi\"\neos = \"eqair\"\ngamma = 1.4\ngas_constant = 287\n\n");
    s.push_str("[mesh]\nnx = 32\nny = 16\nx0 = 0\nx1 = 9.5\ny0 = 0\ny1 = 4\nsource = \"sphere-cone-o-grid\"\n\n");
    s.push_str("[initial_condition]\ntype = \"uniform\"\nrho = 0.004\nu = 6960.0\np = 287.0\n\n");
    s.push_str("[boundaries]\nleft = \"supersonic_inflow\"\nright = \"supersonic_outflow\"\nbottom = \"slip_wall\"\ntop = \"slip_wall\"\n\n");
    s.push_str(
        "[body]\ntype = \"sphere_cone\"\nrn = 1.9\ndelta_deg = 9.5663\nrb = 2.365\nxc = 3.9\n\n",
    );
    s.push_str("[numerics]\nflux = \"hllc\"\nreconstruction = \"first_order\"\ncfl = 0.4\n\n");
    s.push_str("[time]\nfinal_time = 1.0e30\nmax_steps = 20\n\n");
    s.push_str("[output]\ninterval_steps = 1000\nformats = [\"vtk\"]\nfields = [\"rho\"]\n");
    s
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
    Run {
        stdout,
        stderr,
        field,
    }
}

/// the density plane of the curvilinear snapshot, for the liveness check.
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

/// compare two fields and report the first place they differ.
fn assert_same_field(a: &[u8], b: &[u8], np: usize) {
    if a == b {
        return;
    }
    let first = a
        .iter()
        .zip(b.iter())
        .position(|(x, y)| x != y)
        .unwrap_or(a.len().min(b.len()));
    panic!(
        "serial and np={np} fields disagree: first differing byte at offset {first} \
         (serial {} bytes). the o-grid runner's output moved with the rank count; \
         rank 0 must run the untouched serial march.",
        a.len(),
    );
}

#[test]
fn ogrid_guard_announces_once_and_leaves_one_serial_writer() {
    let case = ogrid_case();
    let dir = tmpdir("guard");
    std::fs::write(dir.join("case.toml"), &case).unwrap();

    // the serial reference: the guard must be a no-op here. no notice,
    // and the march must have left the uniform seed (liveness: a field
    // that never moved would make the byte comparison below trivial).
    let serial = run_once(&dir, None);
    assert!(
        !serial.stderr.contains(NOTICE_TAIL) && !serial.stdout.contains(NOTICE_TAIL),
        "the serial run announced the mpi fallback; the guard must be a no-op \
         outside mpirun (stdout: {} stderr: {})",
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

    for np in 2..=3usize {
        let r = run_once(&dir, Some(np));
        let log = format!("{}{}", r.stdout, r.stderr);

        // (b) one announcing writer: rank 0 announces the fallback and
        // marches; the non-root ranks stand down silently.
        assert_eq!(
            log.matches(NOTICE_TAIL).count(),
            1,
            "np={np}: the fallback notice must appear exactly once, from the \
             writer alone (stdout: {} stderr: {})",
            r.stdout,
            r.stderr
        );
        assert!(
            r.stderr.contains(NOTICE_LANE),
            "np={np}: the notice must name the o-grid lane (stderr: {})",
            r.stderr
        );

        // (c) single writer: one march summary, one field write, one
        // report. the pre-guard signature was one of each PER RANK.
        assert_eq!(
            r.stdout.matches("think: axisymmetric o-grid").count(),
            1,
            "np={np}: the march summary must appear once, from the writer alone \
             (stdout: {})",
            r.stdout
        );
        assert_eq!(
            r.stdout.matches("wrote:").count(),
            1,
            "np={np}: the field write must appear once, from the writer alone \
             (stdout: {})",
            r.stdout
        );
        assert_eq!(
            r.stdout.matches("report:").count(),
            1,
            "np={np}: the report write must appear once, from the writer alone \
             (stdout: {})",
            r.stdout
        );

        // (d) rank invariance: rank 0 runs the untouched serial march,
        // so its field is the serial field, byte for byte.
        assert_same_field(&serial.field, &r.field, np);
    }
    let _ = std::fs::remove_dir_all(&dir);
}
