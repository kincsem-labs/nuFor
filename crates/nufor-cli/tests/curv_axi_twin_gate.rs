//! the serial-twin byte gate for the curvilinear axisymmetric runner.
//!
//! the curvilinear o-grid lane (`run_case_axi_curv`, selected by
//! `[mesh] source = "sphere-cone-o-grid"`) is the one axisymmetric
//! class with no parity infrastructure of its own: the engine-cut MPI
//! diagnosis lists it as uncovered, and the engine-roadmap gap study
//! defers any MPI work on it behind the rule "ship the serial twin
//! FIRST". this gate is that serial twin's yardstick: it re-runs the
//! committed fixture march and asserts the field comes back byte for
//! byte identical to the committed record.
//!
//! the contract checked here:
//!
//! - the march the committed `cases/curv-axi-twin/case.toml` defines
//!   runs to its fixed step cap and exits clean;
//! - the schedule is the committed one (the step cap is reached, not a
//!   shorter stop);
//! - the marched field moved (a uniform seed would mean the march did
//!   nothing, and a trivial comparison would pass on it);
//! - the final field is BITWISE equal to `receipts/reference.vtk`, the
//!   record committed alongside the case (md5 in `SOURCES.md5`).
//!
//! the record format is the runner's own final VTK snapshot: the
//! curvilinear runner's only field output (it writes no restart), and
//! the format the engine-cut lane's determinism receipts use for this
//! family ("byte-identical VTK"). the kernel is single-threaded scalar
//! f64 arithmetic over a fixed grid with a uniform seed, so the record
//! is deterministic: verified byte-identical across repeated runs and
//! across two rustc versions on the generating host (PROVENANCE.md).
//!
//! the defect this gate guards against is silent arithmetic drift in
//! the mapped-grid lane: a change to the curvilinear kernel, the
//! closure, or the mapped-grid geometry that moves the field without
//! any other gate noticing. because this lane has no MPI gate yet,
//! this serial record is the parity baseline a future MPI commission
//! must validate its ranks against; if the serial twin's bytes move,
//! the baseline a future lane would be measured against moves with it.

use std::path::{Path, PathBuf};
use std::process::{Command, Output};

fn bin() -> &'static str {
    env!("CARGO_BIN_EXE_nufor")
}

/// the openmpi runtime directory, when the loader cannot find it on its
/// own. distro packaging splits the mpicc runtime out of the default
/// search path; the serial path does not launch mpi, but the binary
/// links it, so the runtime still has to resolve.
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

/// the committed case directory: cases/curv-axi-twin, resolved from the
/// crate manifest so the gate runs from any working directory.
fn case_dir() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("..")
        .join("..")
        .join("cases")
        .join("curv-axi-twin")
}

fn tmpdir(tag: &str) -> PathBuf {
    let d = std::env::temp_dir().join(format!("nufor_curv_twin_{tag}_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(&d).unwrap();
    d
}

/// run the committed case from a scratch copy and return the stdout and
/// the final field the runner wrote next to the case.
fn run_case(dir: &Path) -> (String, Vec<u8>) {
    let mut cmd = Command::new(bin());
    cmd.arg("run").arg("case.toml").current_dir(dir);
    with_mpi_env(&mut cmd);
    let out: Output = cmd.output().unwrap();
    let stdout = String::from_utf8_lossy(&out.stdout).into_owned();
    let stderr = String::from_utf8_lossy(&out.stderr).into_owned();
    assert!(
        out.status.success(),
        "the committed case failed to march: {:?}\n{stdout}\n{stderr}",
        out.status.code()
    );
    let field = std::fs::read(dir.join("curv-axi-twin.vtk")).expect("the runner wrote the field");
    (stdout, field)
}

/// the density plane of a curvilinear snapshot, for the liveness check.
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

/// report the first place two records differ, as an offset and the
/// surrounding field values, so a drift failure says where it landed.
fn assert_same_record(rerun: &[u8], reference: &[u8]) {
    if rerun == reference {
        return;
    }
    let first = rerun
        .iter()
        .zip(reference.iter())
        .position(|(x, y)| x != y)
        .unwrap_or(rerun.len().min(reference.len()));
    panic!(
        "the re-run field disagrees with the committed record: first differing \
         byte at offset {first} (re-run {} bytes, record {} bytes). the \
         curvilinear serial twin drifted off the committed march; the record \
         at cases/curv-axi-twin/receipts/reference.vtk is the parity baseline \
         and either the kernel, the closure, the grid, or the record moved.",
        rerun.len(),
        reference.len()
    );
}

#[test]
fn curv_axi_twin_reproduces_the_committed_record_bytes() {
    let committed = case_dir();
    let reference = std::fs::read(committed.join("receipts").join("reference.vtk"))
        .expect("the committed record");

    // run the committed case from a scratch copy so the march's run
    // products (field, progress heartbeat, report) never land in the
    // committed case directory.
    let dir = tmpdir("gate");
    std::fs::copy(committed.join("case.toml"), dir.join("case.toml")).unwrap();
    let (stdout, rerun) = run_case(&dir);

    // the schedule is the committed one: the step cap ends the march,
    // and the summary must report that cap reached.
    assert!(
        stdout.contains("steps: 400"),
        "the march did not reach the committed 400-step cap (stdout: {stdout})"
    );

    // liveness: the field must have structure. a uniform seed would
    // mean the march moved nothing, and the byte comparison below
    // would then be testing nothing.
    let rho = density_plane(&rerun);
    assert!(!rho.is_empty(), "the field carries no density samples");
    let (lo, hi) = rho
        .iter()
        .fold((f64::MAX, f64::MIN), |(lo, hi), v| (lo.min(*v), hi.max(*v)));
    assert!(
        hi > lo,
        "the field is uniform (rho = {lo}); the march moved nothing"
    );

    // the contract: bitwise equality with the committed record.
    assert_same_record(&rerun, &reference);
    let _ = std::fs::remove_dir_all(&dir);
}
