//! the stand-down report race gate: under `mpirun -np 2`, a case on a
//! stand-down lane must produce exactly ONE report html, rank 0's.
//!
//! why this file exists
//! ====================
//! pr #101 collapsed eleven hand-rolled non-root stand-down exits into
//! one `stand_down()` that always sets ENGINE_WORKER_EXIT before
//! finalizing the mpi session. the one intentional behavior delta: at
//! the base, only 4 of the 11 sites set the flag, and the 7 flag-less
//! sites let their non-root ranks fall through to the report block in
//! `run_case` and race rank 0 onto the same `<name>-report.html` path.
//! the race was measured on the planar-combustion fall-through:
//! `report: 2` at np=2 pre-fix (cases/mpi-hardening/receipts/
//! comb20-nochem-np2.log, docs/research/mpi-hardening.md).
//!
//! the dispatch characterization fence (mpi_dispatch_characterization.rs)
//! pins the served/refused matrix but NOT the report count, so the
//! report-race half of the #101 delta was unpinned on the park5, park2t,
//! cut and generic lanes. this file pins it on the generic perfect-gas
//! planar lane, the simplest of the four: an inviscid body-free
//! `euler_2d` perfect case, no body block, no species, no chemistry.
//! its non-root exit is the post-march stand-down in run_case_2d's
//! generic fortran euler branch (the bare `[mpi]` marker lane), one of
//! the 7 flag-less sites at the base.
//!
//! the observable is the run's stdout: every rank that reaches the
//! report block prints its own `report: <name>-report.html` line. the
//! count is deterministic, not timing-dependent: pre-fix, both ranks
//! march, both take rc 0, neither sets the flag, and both print; the
//! same case post-fix has rank 1 leaving through stand_down() with the
//! flag set, so only rank 0 prints. the measured pair on this exact
//! case: `report: 2` with the flag removed from the site (the base
//! form), `report: 1` with stand_down() in place.
//!
//! the non-vacuity legs:
//! - the `[mpi]` marker must be present, or a silent serial fallback
//!   would produce one report and pass the count while proving nothing
//!   about the mpi stand-down path (the same discriminator the parity
//!   gates carry);
//! - the march summary must appear exactly once and report steps > 0,
//!   so the gate cannot pass on a run that never marched: the race only
//!   manifests on the post-march stand-down path;
//! - the report html must exist and carry the standalone payload, so a
//!   run that wrote no report at all cannot pass the count assertion by
//!   absence.
//!
//! the case is tiny (32x24, 20 steps) so the gate stays fast; the whole
//! np=2 launch marches in well under a second.

use std::path::{Path, PathBuf};
use std::process::{Command, Output};

fn bin() -> &'static str {
    env!("CARGO_BIN_EXE_nufor")
}

/// the openmpi runtime directory, when the loader cannot find it on its
/// own. distro packaging splits the mpicc runtime out of the default
/// search path, so the binary fails to start without this.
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
    let d = std::env::temp_dir().join(format!(
        "nufor_mpi_report_race_{tag}_{}",
        std::process::id()
    ));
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

/// the case: the generic perfect-gas planar lane's shape, shrunk to the
/// smallest grid that still marches a capped step count. inviscid,
/// body-free, perfect eos: no dispatch arm claims it before the generic
/// fortran euler branch, which is the stand-down lane under test.
fn race_case() -> String {
    r#"schema_version = 1

[metadata]
name = "report-race"

[physics]
equations = "euler_2d"
gamma = 1.4
gas_constant = 287.05
eos = "perfect"

[mesh]
nx = 32
ny = 24
x0 = 0.0
x1 = 1.0
y0 = 0.0
y1 = 1.0
source = "uniform"

[initial_condition]
type = "uniform"
rho = 1.2
u = 400.0
p = 101325.0

[boundaries]
left = "supersonic_inflow"
right = "supersonic_outflow"
bottom = "slip_wall"
top = "supersonic_outflow"

[boundaries.inflow_state]
rho = 1.2
u = 400.0
p = 101325.0

[numerics]
flux = "hllc"
reconstruction = "muscl"
cfl = 0.4

[time]
final_time = 0.002
max_steps = 20
restart_out = "restart.nuf2"

[output]
interval_steps = 1000
formats = ["vtk"]
fields = ["rho", "u", "v", "p", "t"]
"#
    .to_string()
}

/// march the case under mpirun -np 2 and return the launcher's output.
fn run_np2(dir: &Path) -> Output {
    let mpirun = mpirun().expect("mpirun not found");
    let mut cmd = Command::new(mpirun);
    cmd.current_dir(dir)
        .args(["--allow-run-as-root", "--oversubscribe"])
        .args(["-np", "2"])
        .arg(bin())
        .args(["run", "case.toml"]);
    with_mpi_env(&mut cmd);
    cmd.output().unwrap()
}

/// parse the `steps: N` line out of the march summary.
fn summary_steps(stdout: &str) -> Option<usize> {
    stdout.lines().find_map(|ln| {
        ln.strip_prefix("steps: ")
            .and_then(|v| v.trim().parse::<usize>().ok())
    })
}

/// under mpirun -np 2 the generic mpi lane writes exactly one report:
/// rank 0's. the non-root ranks stand down after the march with
/// ENGINE_WORKER_EXIT set and never reach the report block. if the
/// stand-down stops setting the flag (the pre-#101 shape of this site),
/// the non-root rank falls through, marches the same case, and prints a
/// second `report:` line racing rank 0 onto the same html path. this
/// gate fails on the second line.
#[test]
fn stand_down_lane_writes_exactly_one_report_at_np2() {
    let dir = tmpdir("np2");
    std::fs::write(dir.join("case.toml"), race_case()).unwrap();

    let out = run_np2(&dir);
    let stdout = String::from_utf8_lossy(&out.stdout);
    let stderr = String::from_utf8_lossy(&out.stderr);
    assert!(
        out.status.success(),
        "np=2 run failed with {:?}\n{stdout}\n{stderr}",
        out.status.code()
    );

    // the run took the mpi lane: without the marker a serial fallback
    // would also produce one report, and the count below would pass
    // while the stand-down path never ran.
    assert!(
        stdout.contains("[mpi]"),
        "np=2 did not take the mpi lane (stdout: {stdout})"
    );

    // the march actually ran and finished: the report race lives on the
    // post-march stand-down path, so a run that never marched says
    // nothing about it.
    let steps =
        summary_steps(&stdout).unwrap_or_else(|| panic!("no march summary in stdout: {stdout}"));
    assert!(steps > 0, "the march ran zero steps (stdout: {stdout})");

    // one writer: the march summary and the report each appear once.
    assert_eq!(
        stdout.matches("think: 2d").count(),
        1,
        "np=2: the march summary must appear once, from the writer alone (stdout: {stdout})"
    );
    let reports = stdout.matches("report:").count();
    assert_eq!(
        reports, 1,
        "np=2: the report must appear exactly once, from rank 0 alone; \
         {reports} report lines mean a stand-down rank fell through to \
         the report block and raced the writer (stdout: {stdout})"
    );

    // the one report is real: rank 0 wrote the standalone html, and no
    // second html artifact piled up beside it.
    let html: Vec<_> = std::fs::read_dir(&dir)
        .unwrap()
        .flatten()
        .map(|e| e.path())
        .filter(|p| p.extension().is_some_and(|x| x == "html"))
        .collect();
    assert_eq!(html.len(), 1, "expected exactly one report html in {dir:?}");
    let body = std::fs::read_to_string(&html[0]).unwrap();
    assert!(
        body.contains("STANDALONE"),
        "the report html lacks the standalone payload: {:?}",
        html[0]
    );

    let _ = std::fs::remove_dir_all(&dir);
}
