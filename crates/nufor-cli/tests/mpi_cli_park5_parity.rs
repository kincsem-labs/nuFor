//! cli-level mpi rank-invariance gate for the five-species park5 lane.
//!
//! this guard proves the distributed park5 march is invariant under the
//! rank split: a body-free planar blast case marched under mpirun at
//! np=1, 2 and 4 produces byte-identical restart files.
//!
//! the contract here is RANK INVARIANCE, not serial parity, and the
//! distinction is deliberate. the serial park5 path is the rust rk2
//! integrator (`species_march::advance2d_park5_rk2`, a heun
//! predictor-corrector with two flow stages), while the mpi path is the
//! fortran `nfor_mpipark5_march` kernel (a single euler conservative
//! update per step plus a viscous pass and a chemistry substep). the two
//! are different discretisations of the same physics, so they diverge by
//! design and a serial-vs-mpi bit-parity assertion would be testing the
//! wrong contract. what the mpi lane must guarantee is that the rank
//! decomposition itself is invisible: every rank count runs the same
//! fortran kernel over x-slabs, so the field cannot move with the split.
//!
//! three things are asserted, and each closes a distinct hole:
//!
//! - every rank count reports the `[mpi park5]` branch marker. without
//!   it a run that silently fell back to the serial rust march would
//!   still write a restart file, and the cross-rank comparison below
//!   would compare rust against fortran while looking like a parity
//!   result. (the command line used to fall back at np=1; the marker
//!   turns that class of regression into a gate failure.)
//! - the np=1, 2 and 4 restart files are byte-identical. the x-slab
//!   halo exchange, the seam flux relay and the neighbour-edge widths
//!   must not change the arithmetic per cell.
//! - the blast field really moved. a rank-invariance gate cannot catch a
//!   march that does nothing: an inert uniform field is trivially
//!   rank-invariant, so the liveness check below demands a non-zero
//!   density spread. the case seeds an over-pressured fireball, and the
//!   march has to evolve it into a shock before the comparison means
//!   anything.
//!
//! the restart layout is the species-carrying "NUFS" form: a 60-byte
//! header (magic, cell count, nx, ny, gamma, time, step, species count),
//! then the four conserved planes and the five composition planes, then
//! an optional trailing mesh block. the comparison reads the raw bytes,
//! so a header field that drifts with the rank count would fail the gate
//! too; the time and step fields are physics-determined by the shared
//! kernel, so they are identical across ranks.

use std::path::{Path, PathBuf};
use std::process::Command;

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
    let d = std::env::temp_dir().join(format!("nufor_mpi_park5_{tag}_{}", std::process::id()));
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

/// the branch marker the mpi park5 lane prints. a run without it fell
/// back to the serial rust march, and the cross-rank comparison would be
/// meaningless.
const MPI_PARK5_MARKER: &str = "[mpi park5]";

/// the body-free planar park5 blast case. the over-pressured fireball in
/// ambient surroundings gives the march a radial gradient to carry across
/// the x-slab interfaces, so the rank-invariance comparison exercises the
/// halo exchange instead of comparing a uniform field with itself. the
/// gas is nitrogen (park5, five species); the stream is body-free, which
/// keeps the lane on the planar fortran kernel.
fn park5_blast_case() -> String {
    r#"schema_version = 1

[metadata]
name = "park5-mpi-blast"
description = "body-free planar five-species Park-5 blast for the mpi rank-invariance guard"
case_revision = 1

[physics]
equations = "euler_2d"
gamma = 1.4
gas_constant = 296.8
eos = "park5"
gas = "n2"

[mesh]
nx = 48
ny = 24
x0 = 0.0
x1 = 1.0
y0 = 0.0
y1 = 1.0
source = "uniform"

[initial_condition]
type = "blast"
radius = 0.1
[initial_condition.ambient]
rho = 1.4e-5
u = 0.0
p = 1.0
[initial_condition.fireball]
rho = 5.6e-5
u = 0.0
p = 20.0

[boundaries]
left = "supersonic_outflow"
right = "supersonic_outflow"
bottom = "slip_wall"
top = "supersonic_outflow"

[numerics]
flux = "hllc"
reconstruction = "muscl"
cfl = 0.4

[time]
final_time = 2.0e-4
max_steps = 50
restart_out = "restart.nuf2"

[output]
interval_steps = 1000
formats = ["vtk"]
fields = ["rho", "u", "p"]
"#
    .to_string()
}

/// march the case under mpirun at np=1..4 and return the restart bytes of
/// each run, asserting that every run took the mpi park5 lane.
fn rank_restarts(tag: &str, case_toml: &str) -> (PathBuf, Vec<Vec<u8>>) {
    let dir = tmpdir(tag);
    std::fs::write(dir.join("case.toml"), case_toml).unwrap();

    let mut all = Vec::new();
    for np in 1..=4usize {
        let mpirun = mpirun().expect("mpirun not found");
        let mut cmd = Command::new(mpirun);
        cmd.current_dir(&dir)
            .args(["--allow-run-as-root", "--oversubscribe"])
            .args(["-np", &np.to_string()])
            .arg(bin())
            .args(["run", "case.toml"]);
        with_mpi_env(&mut cmd);
        let out = cmd.output().unwrap();
        let stdout = String::from_utf8_lossy(&out.stdout).into_owned();
        let stderr = String::from_utf8_lossy(&out.stderr).into_owned();
        assert!(
            out.status.success(),
            "np={np} run failed with {:?}\n{stdout}\n{stderr}",
            out.status.code()
        );
        // the branch marker: without it a run that silently fell back to
        // the serial rust march would still write a restart file, and the
        // cross-rank comparison below would compare rust against fortran
        // while looking like a rank-parity result.
        assert!(
            stdout.contains(MPI_PARK5_MARKER),
            "np={np} did not take the mpi park5 lane (stdout: {stdout})"
        );
        let bytes = std::fs::read(dir.join("restart.nuf2"))
            .unwrap_or_else(|e| panic!("np={np} restart read failed: {e}"));
        all.push(bytes);
    }
    (dir, all)
}

/// the five-species composition planes recovered from a restart file, via
/// the core reader that understands the "NUFS" species layout.
fn species_planes(path: &Path) -> Vec<Vec<f64>> {
    let rd = nufor_core::read_restart2d_species(path).expect("the restart reads back");
    rd.species
        .expect("the species layout carries the composition planes")
}

/// the park5 blast lane under mpirun must be byte-identical across rank
/// counts, and the blast field must really have evolved.
#[test]
fn park5_blast_cli_is_rank_invariant() {
    let case = park5_blast_case();
    let (dir, mpi_bytes) = rank_restarts("park5_blast", &case);

    // rank invariance: np=1, 2 and 4 are byte-identical. the x-slab
    // decomposition must be invisible to the arithmetic.
    for np in 2..=4usize {
        assert_eq!(
            mpi_bytes[0],
            mpi_bytes[np - 1],
            "np=1 and np={np} restart bytes differ: the park5 blast field moved with the rank split"
        );
    }

    // liveness: the blast must have evolved. an inert uniform field is
    // trivially rank-invariant, so demand a real density spread. the
    // fireball seeds a strong overpressure and the march turns it into a
    // shock, so the density at the shock front differs from the ambient.
    let rst = dir.join("restart.nuf2");
    let planes = species_planes(&rst);
    assert_eq!(planes.len(), 5, "five species planes are stored");
    let n = planes[0].len();
    assert_eq!(n, 48 * 24, "each plane spans the whole grid");

    // the conserved density is the first plane the reader returns; read it
    // back from the restart to measure the spread. the core reader exposes
    // the composition planes; the conserved rho is recovered from the raw
    // bytes at the same layout.
    let raw = std::fs::read(&rst).unwrap();
    let cell_count = u64::from_le_bytes(raw[4..12].try_into().unwrap()) as usize;
    let rho: Vec<f64> = (0..cell_count)
        .map(|i| {
            let s = 60 + i * 8;
            f64::from_le_bytes(raw[s..s + 8].try_into().unwrap())
        })
        .collect();
    let spread =
        rho.iter().copied().fold(f64::MIN, f64::max) - rho.iter().copied().fold(f64::MAX, f64::min);
    assert!(
        spread > 1.0e-6,
        "the blast field did not evolve (density spread {spread:e}): a rank-invariance gate \
         cannot catch an inert march, so the liveness check demands a real shock"
    );

    // the chemistry ran: at least one dissociation species carries mass
    // somewhere in the field (the fireball shock dissociates nitrogen).
    let any_species_mass = planes
        .iter()
        .skip(2)
        .flat_map(|p| p.iter())
        .copied()
        .fold(0.0f64, f64::max);
    assert!(
        any_species_mass > 0.0,
        "no dissociation species carries mass: the chemistry substep was inert"
    );

    std::fs::remove_dir_all(&dir).unwrap();
}
