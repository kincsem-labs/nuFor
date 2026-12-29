//! cli-level mpi gate for the curvilinear o-grid lane.
//!
//! the o-grid runner (`run_case_axi_curv`, selected by
//! `[mesh] source = "sphere-cone-o-grid"`) used to have no mpi
//! decomposition: `mpirun -np N` ran the full serial march on EVERY
//! rank and every rank raced rank 0 onto the same output files (one
//! summary and one "wrote:" line PER RANK, all aiming at the single vtk
//! path). that race was measured on the curv-axi-twin commission and
//! recorded there (`cases/curv-axi-twin/PROVENANCE.md`); the interim
//! guard stood the non-root ranks down with a notice until the lane
//! itself landed.
//!
//! the lane now exists (`nufor_core::curvilinear_mpi`): every rank holds
//! the full replicated state, advances its owned column slab through the
//! shared serial kernel (prepare on the full state, flux/update on the
//! owned range), and the gather/bcast merge moves bytes, never
//! arithmetic. the contract checked here:
//!
//! - the run exits 0 at every rank count;
//! - the run took the mpi lane: the `[mpi o-grid]` branch marker appears
//!   EXACTLY once (rank 0's summary). a silent fall-back to the old
//!   one-writer guard, or a run that never reached the mpi branch, fails
//!   this assertion instead of passing on a serial field;
//! - the old fallback notice is gone at every rank count;
//! - single writer: one march summary, one field write, one report --
//!   the duplicated-writer race signature stays dead;
//! - the np field is BITWISE equal to the serial field at np=1..4: the
//!   merge is byte-moving, the kernel arithmetic per cell is the serial
//!   kernel's, and the dt reductions fold the full replicated state
//!   every rank already holds. a rank race, a torn merge, or a diverging
//!   stencil shows up here as a byte difference, not a tolerance;
//! - the serial run carries no marker and no notice: the mpi branch is
//!   a no-op outside mpirun;
//! - the committed curv-axi-twin record (`cases/curv-axi-twin`, the
//!   serial twin the ledger item names as the validation baseline) is
//!   reproduced BYTE FOR BYTE under mpirun np=2: the lane's field equals
//!   the committed record, closing the ledger's "future MPI work
//!   validates against the curv-axi-twin record" requirement.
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
const CASE_NAME: &str = "ogrid-mpi-lane";

/// the mpi branch marker the runner prints in its summary, and the old
/// guard's notice tail (its reappearance would mean the lane regressed
/// to the one-writer fallback).
const LANE_MARKER: &str = "[mpi o-grid]";
const NOTICE_TAIL: &str = "falling back to the serial rank-0 march";

/// the tiny o-grid fixture: the capsule of the curvilinear unit tests
/// (sphere-cone rn 1.9, delta 9.5663 deg, rb 2.365, xc 3.9), the M22
/// eqair freestream the lane's tests use, 32x16 cells, 20 steps. the
/// far-off final time keeps the stop decision on the step cap alone,
/// the schedule convention the engine-cut and curv-axi-twin fixtures
/// use.
fn ogrid_case() -> String {
    let mut s = String::new();
    s.push_str("schema_version = 1\n\n[metadata]\nname = \"ogrid-mpi-lane\"\n\n");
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
         (serial {} bytes). the o-grid mpi lane's output moved with the rank count; \
         the merge must be byte-moving and every rank's prepare folds the full \
         replicated state, so the np field is the serial field bit for bit.",
        a.len(),
    );
}

#[test]
fn ogrid_mpi_lane_matches_the_serial_field_at_every_rank_count() {
    let case = ogrid_case();
    let dir = tmpdir("lane");
    std::fs::write(dir.join("case.toml"), &case).unwrap();

    // the serial reference: the mpi branch must be a no-op here. no
    // marker, no notice, and the march must have left the uniform seed
    // (liveness: a field that never moved would make the byte comparison
    // below trivial).
    let serial = run_once(&dir, None);
    assert!(
        !serial.stdout.contains(LANE_MARKER) && !serial.stderr.contains(LANE_MARKER),
        "the serial run printed the mpi branch marker; the mpi branch must be \
         a no-op outside mpirun (stdout: {} stderr: {})",
        serial.stdout,
        serial.stderr
    );
    assert!(
        !serial.stderr.contains(NOTICE_TAIL) && !serial.stdout.contains(NOTICE_TAIL),
        "the serial run announced the mpi fallback; the lane now serves the \
         o-grid (stdout: {} stderr: {})",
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

    for np in 1..=4usize {
        let r = run_once(&dir, Some(np));
        let log = format!("{}{}", r.stdout, r.stderr);

        // the run took the mpi lane: rank 0's summary carries the branch
        // marker exactly once. a silent fall-back to the old one-writer
        // guard (or any other serial path) fails here instead of passing
        // on a coincidentally equal field.
        assert_eq!(
            r.stdout.matches(LANE_MARKER).count(),
            1,
            "np={np}: the mpi branch marker must appear exactly once, from \
             rank 0's summary (stdout: {} stderr: {})",
            r.stdout,
            r.stderr
        );
        assert!(
            !log.contains(NOTICE_TAIL),
            "np={np}: the old one-writer fallback notice must be gone; the \
             lane serves every rank (stdout: {} stderr: {})",
            r.stdout,
            r.stderr
        );

        // single writer: one march summary, one field write, one
        // report. the pre-lane race signature was one of each PER RANK;
        // a rank that raced the outputs onto the same paths shows up
        // here as a duplicated line.
        assert_eq!(
            r.stdout.matches("think: axisymmetric o-grid").count(),
            1,
            "np={np}: the march summary must appear once, from rank 0 alone \
             (stdout: {})",
            r.stdout
        );
        assert_eq!(
            r.stdout.matches("wrote:").count(),
            1,
            "np={np}: the field write must appear once, from rank 0 alone \
             (stdout: {})",
            r.stdout
        );
        assert_eq!(
            r.stdout.matches("report:").count(),
            1,
            "np={np}: the report write must appear once, from rank 0 alone \
             (stdout: {})",
            r.stdout
        );

        // rank invariance: the merge moves bytes and every rank's
        // prepare folds the full replicated state, so the np field is
        // the serial field bit for bit.
        assert_same_field(&serial.field, &r.field, np);
    }
    let _ = std::fs::remove_dir_all(&dir);
}

/// the committed curv-axi-twin record, reproduced under mpirun. the
/// ledger item this lane closes names the record as the validation
/// baseline: the np field must equal it byte for byte, not merely
/// equal the serial march re-run in the same session.
#[test]
fn ogrid_mpi_lane_reproduces_the_committed_curv_axi_twin_record() {
    let committed = PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("..")
        .join("..")
        .join("cases")
        .join("curv-axi-twin");
    let reference =
        std::fs::read(committed.join("receipts").join("reference.vtk")).expect("the record");

    let dir = tmpdir("twin");
    std::fs::copy(committed.join("case.toml"), dir.join("case.toml")).unwrap();

    // np=2: the seam straddles the domain at 96 columns, so both the
    // interior stencil and the seam faces are exercised by two ranks.
    let launcher = mpirun().expect("mpirun not found");
    let mut cmd = Command::new(launcher);
    cmd.args(["--allow-run-as-root", "--oversubscribe", "-np", "2"])
        .arg(bin())
        .arg("run")
        .arg("case.toml")
        .current_dir(&dir);
    with_mpi_env(&mut cmd);
    let out: Output = cmd.output().unwrap();
    let stdout = String::from_utf8_lossy(&out.stdout).into_owned();
    let stderr = String::from_utf8_lossy(&out.stderr).into_owned();
    assert!(
        out.status.success(),
        "the committed case failed under mpirun np=2: {:?}\n{stdout}\n{stderr}",
        out.status.code()
    );
    assert_eq!(
        stdout.matches(LANE_MARKER).count(),
        1,
        "np=2 did not take the mpi o-grid lane (stdout: {stdout})"
    );
    assert!(
        stdout.contains("steps: 400"),
        "the march did not reach the committed 400-step cap (stdout: {stdout})"
    );

    let field = std::fs::read(dir.join("curv-axi-twin.vtk")).expect("the runner wrote the field");
    if field != reference {
        let first = field
            .iter()
            .zip(reference.iter())
            .position(|(x, y)| x != y)
            .unwrap_or(field.len().min(reference.len()));
        panic!(
            "the mpi field disagrees with the committed curv-axi-twin record: \
             first differing byte at offset {first} (mpi {} bytes, record {} \
             bytes). cases/curv-axi-twin/receipts/reference.vtk is the serial \
             twin's record and the validation baseline this lane must hit.",
            field.len(),
            reference.len()
        );
    }
    let _ = std::fs::remove_dir_all(&dir);
}
