//! the combustion-stability forcing gate: zero-amplitude bit-identity.
//!
//! the stability experiment drives the chamber by oscillating the
//! reservoir-inflow face's stagnation pressure, pt(t) = pt * (1 +
//! a*sin(2*pi*f*t)). the experiment's anchor negative control is the
//! zero-amplitude setting: with a = 0 the drive must reduce to the
//! unforced reservoir and the march must be bit-identical to a case
//! that declares no modulation at all. that identity is what makes the
//! driven readings comparable to the settled baseline, so this gate
//! holds it on the committed chamber geometry.
//!
//! the gate reads the committed baseline case
//! (cases/combustion-stability/case-baseline.toml, the wall-adiabatic
//! reference leg) and marches it three ways over a short budget:
//!
//! - unforced: the committed case as it stands, no modulation block.
//! - a = 0: the same case with a [boundaries.modulation] block whose
//!   amplitude is zero. the block is present on purpose; the gate tests
//!   that the parser and the march treat a zero-amplitude drive as no
//!   drive, not that the block is absent.
//! - a = 0.01: the same case driven. this is the anti-vacuity guard.
//!   if the wiring silently ignored the modulation entirely, the a = 0
//!   identity above would still pass (unforced against unforced), so
//!   the driven march must produce DIFFERENT bytes or the gate is not
//!   proving anything.
//!
//! the contract: the a = 0 restart bytes are BITWISE equal to the
//! unforced restart bytes, the driven restart bytes differ from the
//! unforced ones, and the unforced march actually moved the field off
//! its seed (liveness, so an unchanged field cannot pass the identity
//! trivially).
//!
//! the march is the committed staircase axisymmetric lane, run serially:
//! the modulation rides the loop top of the axisymmetric runner, ahead
//! of the lane split, so it serves the lane the committed case marches.
//! the budget is short on purpose; this is a parity gate, not a settled
//! physics validation (those are ignore-marked elsewhere). it runs in
//! continuous integration with the rest of `cargo test --workspace`.

use std::path::{Path, PathBuf};
use std::process::{Command, Output};

/// the step budget for each of the three marches. short, but long enough
/// that the field has left its seed and the drive has bitten: measured
/// 4399 of 4400 cells moved off the seed by step 20, and the a = 0.01
/// drive (on from step 1) separates from the unforced march well before
/// this. the budget is a gate knob, not a physics result.
const GATE_STEPS: usize = 20;

/// the restart layout: the "NUF2" magic, then u64 cell count, nx, ny,
/// gamma, time and step, then the conserved planes as little-endian f64.
const RESTART_HEADER: usize = 52;

fn bin() -> &'static str {
    env!("CARGO_BIN_EXE_nufor")
}

/// the openmpi runtime directory, when the loader cannot find it on its
/// own. the cli links libmpi, and distro packaging splits the runtime
/// out of the default search path.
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

/// the committed case directory, from the manifest so the gate runs from
/// any cwd: crates/nufor-cli -> repo root -> cases/combustion-stability.
fn case_dir() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("..")
        .join("..")
        .join("cases")
        .join("combustion-stability")
}

fn tmpdir(tag: &str) -> PathBuf {
    let d = std::env::temp_dir().join(format!("nufor_stab_gate_{tag}_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(&d).unwrap();
    d
}

/// the committed baseline case, verbatim. the gate reads it rather than
/// embedding a copy, so the gate gates the case that ships and notices
/// if the case's shape changes.
fn baseline_text() -> String {
    let path = case_dir().join("case-baseline.toml");
    std::fs::read_to_string(&path)
        .unwrap_or_else(|e| panic!("the committed baseline case is missing: {path:?}: {e}"))
}

/// the baseline patched for a gate march: a short step budget, a restart
/// file to compare, and (optionally) a [boundaries.modulation] block
/// spliced in ahead of the outflow state. the anchors are the committed
/// case's own lines; if the case is restructured so an anchor is gone,
/// the gate fails loudly instead of silently testing a patched copy of
/// something else.
fn gate_case_text(modulation: Option<&str>) -> String {
    let t = baseline_text();
    assert!(
        t.contains("final_time = 0.00189"),
        "the baseline case no longer carries the expected final_time anchor"
    );
    assert!(
        t.contains("max_steps = 18000"),
        "the baseline case no longer carries the expected max_steps anchor"
    );
    let mut t = t.replace("final_time = 0.00189", "final_time = 1.0e30");
    t = t.replace(
        "max_steps = 18000",
        &format!("max_steps = {GATE_STEPS}\nrestart_out = \"restart.nuf2\""),
    );
    if let Some(block) = modulation {
        assert!(
            t.contains("[boundaries.outflow_state]"),
            "the baseline case no longer carries the outflow-state anchor the \
             modulation block splices against"
        );
        t = t.replace(
            "[boundaries.outflow_state]",
            &format!("{block}\n[boundaries.outflow_state]"),
        );
    }
    t
}

/// the zero-amplitude modulation block: present, with amplitude zero.
/// the gate's point is that a present-but-zero drive is no drive.
const ZERO_AMPLITUDE_BLOCK: &str =
    "[boundaries.modulation]\namplitude = 0.0\nfrequency_hz = 1200.0\nstart_time = 0.0";

/// the driven modulation block: one percent of the stagnation pressure
/// at the chamber's own ring frequency, on from the first step so the
/// drive has bitten by the end of the short budget.
const DRIVEN_BLOCK: &str =
    "[boundaries.modulation]\namplitude = 0.01\nfrequency_hz = 1200.0\nstart_time = 0.0";

/// march the case in a directory serially and return stdout plus the
/// restart bytes the runner wrote.
fn run_serial(dir: &Path) -> (String, Vec<u8>) {
    let mut cmd = Command::new(bin());
    cmd.arg("run").arg("case.toml").current_dir(dir);
    with_mpi_env(&mut cmd);
    let out: Output = cmd.output().unwrap();
    let stdout = String::from_utf8_lossy(&out.stdout).into_owned();
    let stderr = String::from_utf8_lossy(&out.stderr).into_owned();
    assert!(
        out.status.success(),
        "the gate march failed: {:?}\n{stdout}\n{stderr}",
        out.status.code()
    );
    let restart = std::fs::read(dir.join("restart.nuf2")).expect("the runner wrote the restart");
    (stdout, restart)
}

/// write a patched case into a directory, march it, and hand back the
/// restart bytes.
fn march_variant(tag: &str, modulation: Option<&str>) -> Vec<u8> {
    let dir = tmpdir(tag);
    std::fs::write(dir.join("case.toml"), gate_case_text(modulation)).unwrap();
    let (_stdout, restart) = run_serial(&dir);
    let _ = std::fs::remove_dir_all(&dir);
    restart
}

/// the density plane of a restart file, for the liveness check.
fn density_plane(bytes: &[u8]) -> Option<Vec<f64>> {
    if bytes.len() < RESTART_HEADER || &bytes[0..4] != b"NUF2" {
        return None;
    }
    let n = u64::from_le_bytes(bytes[4..12].try_into().ok()?) as usize;
    if bytes.len() < RESTART_HEADER + n * 8 {
        return None;
    }
    let mut plane = Vec::with_capacity(n);
    for i in 0..n {
        let s = RESTART_HEADER + i * 8;
        plane.push(f64::from_le_bytes(bytes[s..s + 8].try_into().ok()?));
    }
    Some(plane)
}

/// report the first place two restarts differ, so a failure names the
/// byte instead of just saying "not equal".
fn first_diff(a: &[u8], b: &[u8]) -> Option<usize> {
    a.iter()
        .zip(b.iter())
        .position(|(x, y)| x != y)
        .or_else(|| (a.len() != b.len()).then_some(a.len().min(b.len())))
}

#[test]
fn zero_amplitude_forcing_is_bit_identical_to_the_unforced_march() {
    // the unforced reference. liveness first: the field must have moved
    // off its seed, or an unchanged field would satisfy the identity
    // below without the march ever having run.
    let unforced = march_variant("unforced", None);
    let rho = density_plane(&unforced).expect("the restart layout");
    let seed = rho[0];
    let moved = rho.iter().filter(|v| (**v - seed).abs() > 1.0e-9).count();
    assert!(
        moved > 0,
        "the unforced march did not move the field off its seed; the identity \
         below would pass trivially"
    );

    // the zero-amplitude drive: a present [boundaries.modulation] block
    // with amplitude zero. its restart bytes must be bitwise equal to the
    // unforced march's. this is the experiment's anchor negative control.
    let zeroed = march_variant("zeroed", Some(ZERO_AMPLITUDE_BLOCK));
    if let Some(off) = first_diff(&unforced, &zeroed) {
        panic!(
            "the zero-amplitude drive is NOT bit-identical to the unforced march: \
             first differing byte at offset {off} (unforced {} bytes, a=0 {} bytes). \
             a = 0 must reduce to the unforced reservoir exactly.",
            unforced.len(),
            zeroed.len()
        );
    }
    assert_eq!(
        unforced, zeroed,
        "the zero-amplitude drive moved a marched byte"
    );

    // the anti-vacuity guard: a one-percent drive must produce different
    // bytes. without this, a wiring that ignored the modulation entirely
    // would still pass the identity above (unforced against unforced), and
    // the gate would prove nothing about the drive.
    let driven = march_variant("driven", Some(DRIVEN_BLOCK));
    assert_ne!(
        driven, unforced,
        "the a=0.01 drive produced the same bytes as the unforced march; the \
         modulation is not biting, so the zero-amplitude identity above would \
         hold even if the drive were ignored. the gate would be vacuous."
    );
}
