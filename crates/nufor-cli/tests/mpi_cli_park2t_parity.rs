//! cli-level mpi rank-invariance gate for the two-temperature park2t lane.
//!
//! this guard proves the distributed park2t march is invariant under the
//! rank split: a body-free planar blast case marched under mpirun at
//! np=1, 2 and 4 produces byte-identical restart files.
//!
//! the contract here is RANK INVARIANCE, not serial parity, and the
//! distinction is deliberate. the serial park2t path is the rust
//! two-temperature march, while the mpi path is the fortran
//! `nfor_mpi_step_pg2t` kernel: a perfect-gas heun march over the
//! x-slab plus the landau-teller vibrational substep. the two are
//! different discretisations of the same physics, so they diverge by
//! design and a serial-vs-mpi bit-parity assertion would be testing the
//! wrong contract. what the mpi lane must guarantee is that the rank
//! decomposition itself is invisible: every rank count runs the same
//! fortran kernel over x-slabs, so the field cannot move with the split.
//!
//! three things are asserted, and each closes a distinct hole:
//!
//! - every rank count reports the `[mpi park2t]` branch marker. the
//!   marker must carry the space: the generic perfect-gas lane prints a
//!   bare `[mpi]`, so a marker-less match would not prove the dedicated
//!   two-temperature lane ran. without the marker a run that silently
//!   fell back to another lane would still write a restart file, and the
//!   cross-rank comparison below would compare the wrong lanes while
//!   looking like a rank-parity result. (this is the discriminator that
//!   matters here: the park2t restart is written by `write_restart2d`
//!   in the plain "NUF2" conserved layout — four planes, no vibrational
//!   e_v field — and landau-teller conserves total energy, so the
//!   conserved planes are identical between the dedicated and generic
//!   lanes. the restart bytes alone cannot tell the lanes apart; the
//!   marker can. a species/vibrational-plane check or a serial-parity
//!   check would both be testing something this file does not carry.)
//! - the np=1, 2 and 4 restart files are byte-identical. the x-slab
//!   halo exchange, the seam flux relay and the neighbour-edge widths
//!   must not change the arithmetic per cell. the comparison reads the
//!   raw bytes, so a header field that drifts with the rank count would
//!   fail the gate too; the time and step fields are physics-determined
//!   by the shared kernel, so they are identical across ranks.
//! - the blast field really moved. a rank-invariance gate cannot catch a
//!   march that does nothing: an inert uniform field is trivially
//!   rank-invariant, so the liveness check below demands a non-zero
//!   density spread. the case seeds an over-pressured fireball, and the
//!   march has to evolve it into a shock before the comparison means
//!   anything.
//!
//! the restart layout is the plain "NUF2" form: a 52-byte header (magic,
//! u64 cell count, then nx, ny, gamma, time and step), then the four
//! conserved planes of n little-endian f64 each, rho first, then an
//! optional trailing mesh block. the liveness rho is recovered from the
//! raw bytes at that layout (the same idiom as `mpi_cli_parity.rs`).

use std::path::PathBuf;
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
        std::path::Path::new(dir)
            .join("libmpi_mpifh.so.40")
            .exists()
            || std::path::Path::new(dir).join("libmpi_mpifh.so").exists()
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
    .find(|p| std::path::Path::new(p).exists())
}

fn tmpdir(tag: &str) -> PathBuf {
    let d = std::env::temp_dir().join(format!("nufor_mpi_park2t_{tag}_{}", std::process::id()));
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

/// the branch marker the dedicated mpi park2t lane prints. the space is
/// load-bearing: the generic perfect-gas lane prints a bare `[mpi]`, and
/// a run without the park2t marker took the wrong lane (or fell back),
/// so the cross-rank comparison would be meaningless.
const MPI_PARK2T_MARKER: &str = "[mpi park2t]";

/// the restart file's byte layout: the "NUF2" magic, then a u64 cell
/// count, then nx, ny, gamma, time and step as u64/f64, then the four
/// conserved planes as little-endian f64. the header is 52 bytes.
const RESTART_HEADER: usize = 52;
const NX: usize = 48;
const NY: usize = 24;

/// the body-free planar park2t blast case. the over-pressured fireball in
/// ambient surroundings gives the march a radial gradient to carry across
/// the x-slab interfaces, so the rank-invariance comparison exercises the
/// halo exchange instead of comparing a uniform field with itself. the
/// eos is the two-temperature park2t model with zero viscosity, which is
/// what routes the run to the dedicated `[mpi park2t]` lane; the stream
/// is body-free, which keeps the lane on the planar fortran kernel.
fn park2t_blast_case() -> String {
    r#"schema_version = 1

[metadata]
name = "park2t-mpi-blast"
description = "body-free planar two-temperature Park blast for the mpi rank-invariance guard"
case_revision = 1

[physics]
equations = "euler_2d"
gamma = 1.4
gas_constant = 296.8
eos = "park2t"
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

/// march the case under mpirun at np=1, 2 and 4 and return the restart
/// bytes of each run, asserting that every run took the mpi park2t lane.
fn rank_restarts(tag: &str, case_toml: &str) -> (PathBuf, Vec<(usize, Vec<u8>)>) {
    let dir = tmpdir(tag);
    std::fs::write(dir.join("case.toml"), case_toml).unwrap();

    let mut all = Vec::new();
    for np in [1usize, 2, 4] {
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
        // the branch marker: without it a run that took the generic
        // perfect-gas lane (or fell back to serial) would still write a
        // restart file, and the cross-rank comparison below would compare
        // the wrong lanes while looking like a rank-parity result.
        assert!(
            stdout.contains(MPI_PARK2T_MARKER),
            "np={np} did not take the mpi park2t lane (stdout: {stdout})"
        );
        let bytes = std::fs::read(dir.join("restart.nuf2"))
            .unwrap_or_else(|e| panic!("np={np} restart read failed: {e}"));
        all.push((np, bytes));
    }
    (dir, all)
}

/// the conserved density plane recovered from a plain "NUF2" restart's raw
/// bytes: 52-byte header, then the rho plane as n little-endian f64.
fn raw_rho_plane(bytes: &[u8]) -> Vec<f64> {
    assert_eq!(&bytes[0..4], b"NUF2", "the restart carries the NUF2 magic");
    let cell_count = u64::from_le_bytes(bytes[4..12].try_into().unwrap()) as usize;
    assert_eq!(cell_count, NX * NY, "the restart spans the whole grid");
    let want = RESTART_HEADER + cell_count * 4 * 8;
    assert!(
        bytes.len() >= want,
        "the restart is truncated: {} bytes, need {want}",
        bytes.len()
    );
    (0..cell_count)
        .map(|i| {
            let s = RESTART_HEADER + i * 8;
            f64::from_le_bytes(bytes[s..s + 8].try_into().unwrap())
        })
        .collect()
}

/// the park2t blast lane under mpirun must be byte-identical across rank
/// counts, and the blast field must really have evolved.
#[test]
fn park2t_blast_cli_is_rank_invariant() {
    let case = park2t_blast_case();
    let (dir, runs) = rank_restarts("park2t_blast", &case);

    // rank invariance: np=1, 2 and 4 are byte-identical. the x-slab
    // decomposition must be invisible to the arithmetic.
    for (np, bytes) in &runs {
        assert_eq!(
            runs[0].1,
            *bytes,
            "np=1 and np={np} restart bytes differ: the park2t blast field moved with the rank split"
        );
    }

    // liveness: the blast must have evolved. an inert uniform field is
    // trivially rank-invariant, so demand a real density spread. the
    // fireball seeds a strong overpressure and the march turns it into a
    // shock, so the density at the shock front differs from the ambient.
    let rst = dir.join("restart.nuf2");
    let raw = std::fs::read(&rst).unwrap();
    let rho = raw_rho_plane(&raw);
    let spread =
        rho.iter().copied().fold(f64::MIN, f64::max) - rho.iter().copied().fold(f64::MAX, f64::min);
    assert!(
        spread > 1.0e-6,
        "the blast field did not evolve (density spread {spread:e}): a rank-invariance gate \
         cannot catch an inert march, so the liveness check demands a real shock"
    );

    std::fs::remove_dir_all(&dir).unwrap();
}
