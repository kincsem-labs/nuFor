//! cli-level mpi gate for the body-bearing planar cut-cell lane.
//!
//! the embedded-boundary scheme IS the wall: each face carries the exact
//! fluid aperture and each cell divides by its own fluid area, with the
//! reflected ghost pair solving the wall riemann problem. a diamond body
//! straddling a rank seam therefore puts cut cells — live fluid with a
//! polygon edge inside them — exactly on the decomposition boundary,
//! where a per-rank shortcut would leave two ranks marching different
//! schemes.
//!
//! the contract checked here:
//!
//! - the inviscid perfect-gas cut case takes the windowed lane (stdout
//!   carries the `[mpi cut]` marker) and reproduces the plain serial
//!   march's restart bytes BIT FOR BIT at np=2..5. the lane merges owned
//!   column windows through collectives that move bytes, never arithmetic,
//!   so the parity is structural, not a tolerance.
//! - the viscous form is not windowable yet (the interior viscous stencil
//!   skips solid runs of unbounded length). the run says so loudly and
//!   rides the serial rank-0 march instead of drifting quietly: the result
//!   stays rank-invariant and the notice appears at every rank count.
//!
//! a run that silently fell back to the staircase-masked fortran kernel —
//! the defect this gate guards against — would write a restart file that
//! differs from the serial one, failing the comparison below instead of
//! passing it.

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
    let d = std::env::temp_dir().join(format!("nufor_mpi_cut_{tag}_{}", std::process::id()));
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

/// the restart layout: the "NUF2" magic, then u64 cell count, nx, ny,
/// gamma, time and step, then the conserved planes as little-endian f64.
const RESTART_HEADER: usize = 52;
const NX: usize = 64;
const NY: usize = 32;

/// the density plane of a restart file, for the liveness check.
fn density_plane(bytes: &[u8]) -> Option<Vec<f64>> {
    if bytes.len() < RESTART_HEADER || &bytes[0..4] != b"NUF2" {
        return None;
    }
    let n = u64::from_le_bytes(bytes[4..12].try_into().ok()?) as usize;
    if n != NX * NY {
        return None;
    }
    let mut plane = Vec::with_capacity(n);
    for i in 0..n {
        let s = RESTART_HEADER + i * 8;
        plane.push(f64::from_le_bytes(bytes[s..s + 8].try_into().ok()?));
    }
    Some(plane)
}

/// a perfect-gas euler case whose diamond body straddles the rank seam of
/// the two-rank split. the mesh is 64 columns over x in [0,2], so the seam
/// of np=2 falls at x=1.0, and the diamond's vertical diagonal sits exactly
/// there: the widest part of the body lands on the decomposition boundary,
/// with cut cells holding live fluid and a polygon edge inside them on both
/// sides of the seam.
fn cut_case(mu: Option<f64>) -> String {
    let mut s = String::new();
    s.push_str("schema_version = 1\n\n");
    s.push_str("[metadata]\nname = \"cut-seam-parity\"\n\n");
    s.push_str("[physics]\nequations = \"euler_2d\"\ngamma = 1.4\ngas_constant = 287.0\nwall_representation = \"cut\"\npr = 0.72\n");
    if let Some(mu) = mu {
        s.push_str(&format!("mu = {mu:e}\n"));
    }
    s.push_str("\n[mesh]\nnx = 64\nny = 32\nx0 = 0.0\nx1 = 2.0\ny0 = -0.5\ny1 = 0.5\nsource = \"uniform\"\n\n");
    s.push_str(
        "[initial_condition]\ntype = \"uniform\"\nrho = 1.0\nu = 748.4\nv = 0.0\np = 100000.0\n\n",
    );
    s.push_str(
        "[boundaries]\nleft = \"supersonic_inflow\"\nright = \"supersonic_outflow\"\nbottom = \"slip_wall\"\ntop = \"slip_wall\"\n\n",
    );
    s.push_str("[boundaries.inflow_state]\nrho = 1.0\nu = 748.4\nv = 0.0\np = 100000.0\n\n");
    s.push_str(
        "[numerics]\nflux = \"hllc\"\nreconstruction = \"muscl\"\ncfl = 0.4\nthreads = 1\n\n",
    );
    s.push_str("[output]\ninterval_steps = 100000\nformats = [\"vtk\"]\nfields = [\"rho\"]\n\n");
    s.push_str("[time]\nfinal_time = 1.0e30\nmax_steps = 25\nrestart_out = \"restart.nuf2\"\n\n");
    s.push_str(
        "[body]\ntype = \"polygon\"\nverts = [\n  [0.75, 0.0],\n  [1.0, 0.25],\n  [1.25, 0.0],\n  [1.0, -0.25]\n]\n",
    );
    s
}

struct Run {
    stdout: String,
    stderr: String,
    restart: Vec<u8>,
}

/// run the case once, serial or under mpirun, and read the restart bytes.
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
    let restart = std::fs::read(dir.join("restart.nuf2")).expect("restart read");
    Run {
        stdout,
        stderr,
        restart,
    }
}

/// compare two restarts and report the first place they differ.
fn assert_same(a: &[u8], b: &[u8], np: usize) {
    if a == b {
        return;
    }
    let first = a
        .iter()
        .zip(b.iter())
        .position(|(x, y)| x != y)
        .unwrap_or(a.len().min(b.len()));
    let cell = first.saturating_sub(RESTART_HEADER) / 8;
    let plane = cell / (NX * NY);
    let names = ["rho", "mx", "my", "e"];
    let plane_name = names.get(plane).copied().unwrap_or("?");
    let within = cell % (NX * NY);
    let va = f64::from_le_bytes(a[first..first + 8].try_into().unwrap());
    let vb = f64::from_le_bytes(b[first..first + 8].try_into().unwrap());
    panic!(
        "serial and np={np} disagree: first differing byte at offset {first}, \
         plane {plane_name} cell i={} j={}, value {va:e} vs {vb:e}. the body \
         on the seam changed the answer with the rank split.",
        within % NX,
        within / NX,
    );
}

/// the inviscid cut lane is windowable: the mpi run must carry the lane's
/// own marker and reproduce the serial march bit for bit at every rank
/// count. the merge moves bytes, never arithmetic, so the parity is exact.
#[test]
fn cut_cell_on_a_rank_seam_matches_serial_bit_for_bit() {
    let case = cut_case(None);
    let dir = tmpdir("inviscid");
    std::fs::write(dir.join("case.toml"), &case).unwrap();

    let serial = run_once(&dir, None);
    // liveness: the serial reference must have marched, or an empty field
    // would pass the parity below trivially.
    let rho = density_plane(&serial.restart).expect("restart layout");
    let seed = 1.0f64;
    let moved = rho.iter().filter(|v| (**v - seed).abs() > 1.0e-9).count();
    assert!(moved > 0, "the serial reference did not march");

    for np in 2..=5usize {
        let r = run_once(&dir, Some(np));
        assert!(
            r.stdout.contains("[mpi cut]"),
            "np={np} did not take the windowed cut lane (stdout: {})",
            r.stdout
        );
        assert_same(&serial.restart, &r.restart, np);
    }
    let _ = std::fs::remove_dir_all(&dir);
}

/// the viscous cut term is not windowable yet. the run must say so loudly
/// instead of drifting quietly, and its answer must stay rank-invariant
/// because every rank count rides the same serial rank-0 march.
#[test]
fn viscous_cut_falls_back_loudly_and_stays_rank_invariant() {
    let case = cut_case(Some(1.716e-5));
    let dir = tmpdir("viscous");
    std::fs::write(dir.join("case.toml"), &case).unwrap();

    let serial = run_once(&dir, None);
    let rho = density_plane(&serial.restart).expect("restart layout");
    let moved = rho.iter().filter(|v| v.abs() > 1.0e-12).count();
    assert!(moved > 0, "the serial reference did not march");

    for np in 2..=4usize {
        let r = run_once(&dir, Some(np));
        let log = format!("{}{}", r.stdout, r.stderr);
        assert!(
            !r.stdout.contains("[mpi cut]"),
            "np={np} took the windowed lane even though the viscous cut term \
             is not windowable (stdout: {})",
            r.stdout
        );
        assert!(
            log.contains("falling back to the"),
            "np={np} fell back silently; the run must announce the fallback \
             (stdout: {}\nstderr: {})",
            r.stdout,
            r.stderr
        );
        assert_same(&serial.restart, &r.restart, np);
    }
    let _ = std::fs::remove_dir_all(&dir);
}
