//! cli-level mpi gate for the curvilinear o-grid lane at UNEVEN x-slab
//! splits.
//!
//! the lane gate (`mpi_cli_ogrid_guard.rs`) proves byte parity at 32x16
//! (np=1..4) and the committed 96x48 record (np=2,3). of those rank
//! counts, only np=3 on 32 columns is uneven (11/11/10); every np=2
//! split in the suite is exact (32/2 = 16, 96/2 = 48). this gate closes
//! the gap with a grid whose column count is odd, so EVERY rank count
//! here leaves a nonzero remainder and the slab widths differ by one
//! column across ranks:
//!
//! - nx=35, np=2 -> slabs 18/17 (rem=1: the leading-rank shape)
//! - nx=35, np=3 -> slabs 12/12/11 (rem=2)
//! - nx=35, np=4 -> slabs 9/9/9/8 (rem=3)
//!
//! the decomposition (`make_decomp` in fortran/api/nufor_mpi.f90) gives
//! the first `rem` ranks one extra column; the gather mirror
//! (`nfor_mpi_gather` in fortran/api/nuforcollect.f90) must rebuild the
//! global layout from the SAME remainder arithmetic
//! (i0_r = (r-1)*base + min(r-1, rem) + 1). an off-by-one in either at
//! a non-divisible seam misplaces a whole column of the merged state,
//! and only an uneven geometry exercises that arithmetic: at exact
//! splits the remainder term is zero and the two formulas coincide.
//!
//! the contract checked here, at every rank count:
//!
//! - the run exits 0 and took the mpi lane (the `[mpi o-grid]` branch
//!   marker appears exactly once, from rank 0's summary);
//! - the march reached the 60-step cap (a lane that died early cannot
//!   pass on a coincidentally equal field);
//! - the field is BITWISE equal to the serial field: the merge is
//!   byte-moving and every rank's prepare folds the full replicated
//!   state, so a misplaced seam column shows up as a byte difference,
//!   not a tolerance;
//! - liveness: the serial field left the uniform seed (a field that
//!   never moved would make the byte comparison trivial).
//!
//! measured reference (serial and every np, this geometry, 60 steps):
//! the field md5 is 8b5807fe4d197c45eefbd5fcf0d85256 on all five runs;
//! the density plane spans 3.977936e-03 .. 6.895795e-03 over 560 cells
//! (seed rho = 4e-3, so the max is 1.72x the seed: the march moved the
//! field far past roundoff). the np=1 run is included for the marker
//! and step-cap consistency only; its split is exact, so the uneven
//! coverage is np=2..4.
//!
//! the fixture is the capsule geometry of the curvilinear unit tests
//! (`crates/nufor-core/tests/curvilinear.rs:11`) at 35x16, the M22
//! eqair freestream the lane's tests use, capped at 60 steps: small
//! enough for the gate, marched far enough that the density field
//! leaves the uniform seed (liveness).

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
    let d = std::env::temp_dir().join(format!(
        "nufor_mpi_ogrid_uneven_{tag}_{}",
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

/// the case name; every output the runner leaves keys off it.
const CASE_NAME: &str = "ogrid-mpi-uneven";

/// the mpi branch marker the runner prints in its summary.
const LANE_MARKER: &str = "[mpi o-grid]";

/// the odd-column-count o-grid fixture: the capsule of the curvilinear
/// unit tests (sphere-cone rn 1.9, delta 9.5663 deg, rb 2.365, xc 3.9),
/// 35 columns so no rank count up to 4 divides it, 16 rows, 60 steps.
/// the far-off final time keeps the stop decision on the step cap
/// alone, the schedule convention the guard fixture uses.
fn ogrid_case() -> String {
    let mut s = String::new();
    s.push_str("schema_version = 1\n\n[metadata]\nname = \"ogrid-mpi-uneven\"\n\n");
    s.push_str("[physics]\nequations = \"euler_axi\"\neos = \"eqair\"\ngamma = 1.4\ngas_constant = 287\n\n");
    s.push_str("[mesh]\nnx = 35\nny = 16\nx0 = 0\nx1 = 9.5\ny0 = 0\ny1 = 4\nsource = \"sphere-cone-o-grid\"\n\n");
    s.push_str("[initial_condition]\ntype = \"uniform\"\nrho = 0.004\nu = 6960.0\np = 287.0\n\n");
    s.push_str("[boundaries]\nleft = \"supersonic_inflow\"\nright = \"supersonic_outflow\"\nbottom = \"slip_wall\"\ntop = \"slip_wall\"\n\n");
    s.push_str(
        "[body]\ntype = \"sphere_cone\"\nrn = 1.9\ndelta_deg = 9.5663\nrb = 2.365\nxc = 3.9\n\n",
    );
    s.push_str("[numerics]\nflux = \"hllc\"\nreconstruction = \"first_order\"\ncfl = 0.4\n\n");
    s.push_str("[time]\nfinal_time = 1.0e30\nmax_steps = 60\n\n");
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
         (serial {} bytes). at an uneven x-slab split a misplaced seam column lands \
         here as a byte difference: the gather must rebuild the global layout from \
         the same remainder arithmetic as the decomposition, so the np field is \
         the serial field bit for bit.",
        a.len(),
    );
}

#[test]
fn ogrid_mpi_lane_matches_the_serial_field_at_uneven_slab_splits() {
    let case = ogrid_case();
    let dir = tmpdir("lane");
    std::fs::write(dir.join("case.toml"), &case).unwrap();

    // the serial reference: the mpi branch must be a no-op here, and the
    // march must have left the uniform seed (liveness: a field that never
    // moved would make the byte comparison below trivial). measured on
    // this fixture: the density plane spans 3.977936e-03 .. 6.895795e-03
    // over 560 cells, so the max is 1.72x the 4e-3 seed — far past
    // roundoff, and the bound below (1.1x) clears it by a wide margin.
    let serial = run_once(&dir, None);
    assert!(
        !serial.stdout.contains(LANE_MARKER) && !serial.stderr.contains(LANE_MARKER),
        "the serial run printed the mpi branch marker; the mpi branch must be \
         a no-op outside mpirun (stdout: {} stderr: {})",
        serial.stdout,
        serial.stderr
    );
    let rho = density_plane(&serial.field);
    assert_eq!(
        rho.len(),
        35 * 16,
        "the field carries {} samples",
        rho.len()
    );
    let hi = rho.iter().fold(f64::MIN, |hi, v| hi.max(*v));
    assert!(
        hi > 1.1 * 4e-3,
        "the serial field never left the uniform seed (rho max {hi} vs seed 4e-3); \
         the march moved nothing and the parity check below would be vacuous"
    );

    // np=1 for the marker and step-cap consistency (its split is exact,
    // 35/1); np=2..4 are the uneven coverage: 18/17, 12/12/11, 9/9/9/8.
    for np in 1..=4usize {
        let r = run_once(&dir, Some(np));

        // the run took the mpi lane: rank 0's summary carries the branch
        // marker exactly once. a silent fall-back to the serial march (or
        // any other path) fails here instead of passing on a
        // coincidentally equal field.
        assert_eq!(
            r.stdout.matches(LANE_MARKER).count(),
            1,
            "np={np}: the mpi branch marker must appear exactly once, from \
             rank 0's summary (stdout: {} stderr: {})",
            r.stdout,
            r.stderr
        );

        // the march reached the step cap: an early exit cannot pass on a
        // stale or coincidentally equal field.
        assert!(
            r.stdout.contains("steps: 60"),
            "np={np}: the march did not reach the 60-step cap (stdout: {})",
            r.stdout
        );

        // rank invariance at the uneven seam: the merge moves bytes and
        // every rank's prepare folds the full replicated state, so the np
        // field is the serial field bit for bit. measured on this
        // fixture: all five runs (serial + np=1..4) carry the identical
        // field md5 8b5807fe4d197c45eefbd5fcf0d85256.
        assert_same_field(&serial.field, &r.field, np);
    }
    let _ = std::fs::remove_dir_all(&dir);
}
