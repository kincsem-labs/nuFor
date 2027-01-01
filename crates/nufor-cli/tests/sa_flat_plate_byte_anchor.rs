//! the independent byte anchor for the Spalart-Allmaras march lane.
//!
//! the sa lane (`run_case_2d_sa`, selected by `[physics] equations =
//! "rans_2d_sa"`) is decomposition brick 6: its march loop comes out of
//! main.rs next. its existing guards (the mpi rans parity rows, the sa
//! body seam, the gas-sa rank-invariance rows) all compare two branches
//! or reruns of the SAME loop under a tolerance, so a uniform change to
//! the march skeleton moves both sides and passes: they pin parity, not
//! identity. this gate is the independent one: it re-marches the
//! committed flat-plate case and asserts the output bytes equal the
//! record frozen in `cases/flat-plate/bit-identity.json`, hash for
//! hash, no tolerance. an extraction that moves a single arithmetic
//! step fails here even if it moves every same-loop comparison
//! consistently.
//!
//! the contract checked here:
//!
//! - the committed case, re-marched for 500 steps at one thread, exits
//!   clean and reaches the step cap;
//! - the march moved, on two observables (a liveness check: the wall
//!   cf(x) profile must span a range, and the final density plane must
//!   carry structure, or a uniform seed would pass a byte compare for
//!   free);
//! - both recorded outputs match the frozen sha256s exactly:
//!   `sa-flat-plate.vtk` and the wall `cf profile (bottom)` block from
//!   stdout.
//!
//! the case the record froze is the committed `case.toml` re-marched at
//! the record's own cadence: `threads = 1` and `max_steps = 500`
//! rewritten in-test (each rewrite asserted to have landed), every
//! other line the committed case's own, so the gate cannot drift from
//! the case the record froze by editing a copy of the toml here.
//! `interval_steps` is NOT rewritten: `run_case_2d_sa` writes no
//! numbered interval snapshots (the interval/keep_interval_fields
//! writers live in the `run_case_2d` and park5 lanes only), so the knob
//! is inert for this lane and the record does not depend on it. the
//! committed case's own 60000-step horizon is an hour-scale march and
//! is not what the record froze.
//!
//! the record is a fresh freeze: there was no committed sa record
//! before this gate. it is a regression anchor for the decomposition,
//! byte identity before vs after the loop extraction, NOT a claim about
//! historical correctness of the sa numerics.
//!
//! the cf block is extracted from stdout because the lane prints the
//! wall skin friction there (the case's named observable, per the
//! case.toml header) instead of writing it to a file; raw stdout is not
//! anchored because it carries the wall-clock seconds and the viewer
//! port, which vary run to run. progress.json and the html report are
//! likewise not anchored: both carry wall-clock.
//!
//! determinism: four release-build runs and one debug-build run at this
//! cadence on one thread reproduced both hashes byte for byte; debug
//! and release agree with each other and with the record, which is why
//! this gate runs in the normal `cargo test` (debug) lane and is not
//! ignore-marked.
//!
//! the hashes come from the record file, not from literals here: if
//! someone edits the frozen record, this gate fails against whatever
//! the march produces, and the record's own git history is the audit
//! trail. the sha256 below is implemented in the test on purpose: the
//! workspace carries no hashing crate and adding one is a dependency
//! change this lane does not make. it self-checks against the FIPS
//! 180-4 vectors, so a botched digest fails the gate too.

use std::path::{Path, PathBuf};
use std::process::{Command, Output};

fn bin() -> &'static str {
    env!("CARGO_BIN_EXE_nufor")
}

/// the march's step cap for the record, and the cf block's row count at
/// the committed nx = 160.
const RECORD_STEPS: usize = 500;
const CF_ROWS: usize = 160;

/// the openmpi runtime directory, when the loader cannot find it on
/// its own. the binary links mpi even on the serial path, so the
/// runtime still has to resolve.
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

/// the committed case directory: cases/flat-plate, resolved from
/// the crate manifest so the gate runs from any working directory.
fn case_dir() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("..")
        .join("..")
        .join("cases")
        .join("flat-plate")
}

fn tmpdir(tag: &str) -> PathBuf {
    let nanos = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .map(|d| d.as_nanos())
        .unwrap_or(0);
    let d = std::env::temp_dir().join(format!(
        "nufor_sa_anchor_{tag}_{}_{nanos}",
        std::process::id()
    ));
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(&d).unwrap();
    d
}

/// the record's serial configuration of the committed case, written
/// into a scratch dir: one thread and the record's 500-step cap. every
/// other line is the committed case's own. interval_steps is left at
/// the committed value on purpose: the sa lane ignores it, and the
/// record's outputs do not depend on it.
fn write_record_case(dir: &Path) {
    let committed =
        std::fs::read_to_string(case_dir().join("case.toml")).expect("the committed case.toml");
    let mut text = String::with_capacity(committed.len() + 64);
    let mut seen_threads = false;
    let mut seen_steps = false;
    for line in committed.lines() {
        let trimmed = line.trim();
        if trimmed.starts_with("threads") {
            text.push_str("threads = 1\n");
            seen_threads = true;
        } else if trimmed.starts_with("max_steps") {
            text.push_str(&format!("max_steps = {RECORD_STEPS}\n"));
            seen_steps = true;
        } else {
            text.push_str(line);
            text.push('\n');
        }
    }
    assert!(
        seen_threads && seen_steps,
        "the committed case.toml no longer carries the threads or max_steps \
         lines the record was frozen against; the record's configuration must \
         be re-derived before this gate can run"
    );
    std::fs::write(dir.join("case.toml"), text).unwrap();
}

/// the sha256 of a byte slice, FIPS 180-4, implemented here because
/// the workspace carries no hashing crate and this lane adds no
/// dependency. self-checked against the standard vectors in the test.
fn sha256(data: &[u8]) -> [u8; 32] {
    const K: [u32; 64] = [
        0x428a2f98, 0x71374491, 0xb5c0fbcf, 0xe9b5dba5, 0x3956c25b, 0x59f111f1, 0x923f82a4,
        0xab1c5ed5, 0xd807aa98, 0x12835b01, 0x243185be, 0x550c7dc3, 0x72be5d74, 0x80deb1fe,
        0x9bdc06a7, 0xc19bf174, 0xe49b69c1, 0xefbe4786, 0x0fc19dc6, 0x240ca1cc, 0x2de92c6f,
        0x4a7484aa, 0x5cb0a9dc, 0x76f988da, 0x983e5152, 0xa831c66d, 0xb00327c8, 0xbf597fc7,
        0xc6e00bf3, 0xd5a79147, 0x06ca6351, 0x14292967, 0x27b70a85, 0x2e1b2138, 0x4d2c6dfc,
        0x53380d13, 0x650a7354, 0x766a0abb, 0x81c2c92e, 0x92722c85, 0xa2bfe8a1, 0xa81a664b,
        0xc24b8b70, 0xc76c51a3, 0xd192e819, 0xd6990624, 0xf40e3585, 0x106aa070, 0x19a4c116,
        0x1e376c08, 0x2748774c, 0x34b0bcb5, 0x391c0cb3, 0x4ed8aa4a, 0x5b9cca4f, 0x682e6ff3,
        0x748f82ee, 0x78a5636f, 0x84c87814, 0x8cc70208, 0x90befffa, 0xa4506ceb, 0xbef9a3f7,
        0xc67178f2,
    ];
    let mut h: [u32; 8] = [
        0x6a09e667, 0xbb67ae85, 0x3c6ef372, 0xa54ff53a, 0x510e527f, 0x9b05688c, 0x1f83d9ab,
        0x5be0cd19,
    ];
    let bit_len = (data.len() as u64).wrapping_mul(8);
    let mut msg = data.to_vec();
    msg.push(0x80);
    while msg.len() % 64 != 56 {
        msg.push(0);
    }
    msg.extend_from_slice(&bit_len.to_be_bytes());
    for chunk in msg.chunks(64) {
        let mut w = [0u32; 64];
        for (i, word) in w.iter_mut().take(16).enumerate() {
            *word = u32::from_be_bytes([
                chunk[i * 4],
                chunk[i * 4 + 1],
                chunk[i * 4 + 2],
                chunk[i * 4 + 3],
            ]);
        }
        for i in 16..64 {
            let s0 = w[i - 15].rotate_right(7) ^ w[i - 15].rotate_right(18) ^ (w[i - 15] >> 3);
            let s1 = w[i - 2].rotate_right(17) ^ w[i - 2].rotate_right(19) ^ (w[i - 2] >> 10);
            w[i] = w[i - 16]
                .wrapping_add(s0)
                .wrapping_add(w[i - 7])
                .wrapping_add(s1);
        }
        let [mut a, mut b, mut c, mut d, mut e, mut f, mut g, mut hh] = h;
        for i in 0..64 {
            let s1 = e.rotate_right(6) ^ e.rotate_right(11) ^ e.rotate_right(25);
            let ch = (e & f) ^ ((!e) & g);
            let t1 = hh
                .wrapping_add(s1)
                .wrapping_add(ch)
                .wrapping_add(K[i])
                .wrapping_add(w[i]);
            let s0 = a.rotate_right(2) ^ a.rotate_right(13) ^ a.rotate_right(22);
            let maj = (a & b) ^ (a & c) ^ (b & c);
            let t2 = s0.wrapping_add(maj);
            hh = g;
            g = f;
            f = e;
            e = d.wrapping_add(t1);
            d = c;
            c = b;
            b = a;
            a = t1.wrapping_add(t2);
        }
        h[0] = h[0].wrapping_add(a);
        h[1] = h[1].wrapping_add(b);
        h[2] = h[2].wrapping_add(c);
        h[3] = h[3].wrapping_add(d);
        h[4] = h[4].wrapping_add(e);
        h[5] = h[5].wrapping_add(f);
        h[6] = h[6].wrapping_add(g);
        h[7] = h[7].wrapping_add(hh);
    }
    let mut out = [0u8; 32];
    for (i, word) in h.iter().enumerate() {
        out[i * 4..i * 4 + 4].copy_from_slice(&word.to_be_bytes());
    }
    out
}

fn hex32(digest: &[u8; 32]) -> String {
    let mut s = String::with_capacity(64);
    for b in digest {
        use std::fmt::Write;
        let _ = write!(s, "{b:02x}");
    }
    s
}

/// the frozen record's anchored outputs: {output: sha256}, read from
/// the "outputs" object of `cases/flat-plate/bit-identity.json`. the
/// test parses the json by hand: the workspace's cli crate carries no
/// json dependency and this lane adds none, and the block's shape is
/// small and fixed.
fn frozen_record() -> Vec<(String, String)> {
    let text = std::fs::read_to_string(case_dir().join("bit-identity.json"))
        .expect("the frozen bit-identity record");
    let mut pairs = Vec::new();
    let mut in_outputs = false;
    for line in text.lines() {
        let trimmed = line.trim();
        if !in_outputs {
            if trimmed.starts_with("\"outputs\"") {
                in_outputs = true;
            }
            continue;
        }
        // the outputs block's closing brace ends the row: every hash
        // line sits above it.
        if trimmed.starts_with('}') {
            break;
        }
        // a hash line is "output": "hex", -- exactly two quoted
        // strings.
        let mut quotes = trimmed.match_indices('"');
        let (Some((q1, _)), Some((q2, _))) = (quotes.next(), quotes.next()) else {
            continue;
        };
        let (Some((q3, _)), Some((q4, _))) = (quotes.next(), quotes.next()) else {
            continue;
        };
        let key = &trimmed[q1 + 1..q2];
        let value = &trimmed[q3 + 1..q4];
        pairs.push((key.to_string(), value.to_string()));
    }
    assert!(
        !pairs.is_empty(),
        "the record's outputs block parsed to no hashes; the record's shape \
         must stay the small fixed block this parser reads"
    );
    pairs
}

/// the wall cf block the lane prints to stdout: the rows following the
/// "cf profile (bottom): x, cf" header, each trimmed. the block ends at
/// the first line that is not exactly two float tokens (the runner's
/// "wrote: ..." line). this is byte-for-byte the rule the record's
/// cf_block_extraction field documents.
fn cf_block(stdout: &str) -> Vec<String> {
    let mut rows = Vec::new();
    let mut in_block = false;
    for line in stdout.lines() {
        if !in_block {
            if line == "cf profile (bottom): x, cf" {
                in_block = true;
            }
            continue;
        }
        let toks: Vec<&str> = line.split_whitespace().collect();
        if toks.len() == 2 && toks[0].parse::<f64>().is_ok() && toks[1].parse::<f64>().is_ok() {
            rows.push(line.trim().to_string());
        } else {
            break;
        }
    }
    rows
}

/// the density plane of a vtk snapshot, for the liveness check.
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
        .filter_map(|v| v.parse().ok())
        .collect()
}

#[test]
fn sa_sha256_matches_the_fips_vectors() {
    // the digest the whole gate rests on is checked against the
    // standard vectors first: a botched sha256 would otherwise fail
    // every comparison for the wrong reason, or worse, pass against a
    // moved record.
    let cases: &[(&[u8], &str)] = &[
        (
            b"",
            "e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855",
        ),
        (
            b"abc",
            "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad",
        ),
        (
            b"abcdbcdecdefdefgefghfghighijhijkijkljklmklmnlmnomnopnopq",
            "248d6a61d20638b8e5c026930c3e6039a33ce45964ff2167f6ecedd419db06c1",
        ),
    ];
    for (input, want) in cases {
        assert_eq!(
            hex32(&sha256(input)),
            *want,
            "the test's sha256 disagrees with the FIPS vector for {} bytes",
            input.len()
        );
    }
}

#[test]
fn sa_flat_plate_reproduces_the_frozen_record_bytes() {
    let record = frozen_record();
    assert_eq!(
        record.len(),
        2,
        "the record's outputs block parsed to {} entries; this gate knows \
         exactly two (the final vtk and the stdout cf block). a new recorded \
         output must be wired into this gate, not just dropped into the \
         record",
        record.len()
    );
    let dir = tmpdir("gate");
    write_record_case(&dir);

    let mut cmd = Command::new(bin());
    cmd.arg("run").arg("case.toml").current_dir(&dir);
    with_mpi_env(&mut cmd);
    let out: Output = cmd.output().unwrap();
    let stdout = String::from_utf8_lossy(&out.stdout).into_owned();
    let stderr = String::from_utf8_lossy(&out.stderr).into_owned();
    assert!(
        out.status.success(),
        "the committed case failed to march: {:?}\n{stdout}\n{stderr}",
        out.status.code()
    );

    // the schedule is the record's: the 500-step cap ends the march.
    assert!(
        stdout.contains(&format!("steps: {RECORD_STEPS}")),
        "the march did not reach the record's {RECORD_STEPS}-step cap \
         (stdout: {stdout})"
    );

    // the cf block: the case's named observable, extracted from stdout.
    let rows = cf_block(&stdout);
    assert_eq!(
        rows.len(),
        CF_ROWS,
        "the cf block carried {} rows, expected the committed nx = {CF_ROWS} \
         (stdout: {stdout})",
        rows.len()
    );
    let cf: Vec<f64> = rows
        .iter()
        .filter_map(|r| r.split_whitespace().nth(1).and_then(|v| v.parse().ok()))
        .collect();
    assert_eq!(cf.len(), CF_ROWS, "a cf row lost its value token");
    let (cf_lo, cf_hi) = cf
        .iter()
        .fold((f64::MAX, f64::MIN), |(lo, hi), v| (lo.min(*v), hi.max(*v)));
    assert!(
        cf_hi > cf_lo,
        "the wall cf profile is uniform (cf = {cf_lo} at every station); the \
         march moved nothing along the wall"
    );

    // liveness on the field as well: a uniform seed would mean the byte
    // comparison below is testing nothing.
    let rerun =
        std::fs::read(dir.join("sa-flat-plate.vtk")).expect("the runner wrote the final field");
    let rho = density_plane(&rerun);
    assert!(!rho.is_empty(), "the field carries no density samples");
    let (lo, hi) = rho
        .iter()
        .fold((f64::MAX, f64::MIN), |(lo, hi), v| (lo.min(*v), hi.max(*v)));
    assert!(
        hi > lo,
        "the field is uniform (rho = {lo}); the march moved nothing"
    );

    // the contract: every recorded output matches the frozen sha256,
    // exact, no tolerance.
    let mut blob = rows.join("\n");
    blob.push('\n');
    for (name, want) in &record {
        let got = if name == "cf_profile_bottom" {
            hex32(&sha256(blob.as_bytes()))
        } else if name == "sa-flat-plate.vtk" {
            hex32(&sha256(&rerun))
        } else {
            panic!(
                "the record carries the output {name}, which this gate does \
                 not know how to re-march; wire it in here or drop it from \
                 the record"
            );
        };
        assert_eq!(
            &got, want,
            "the re-marched {name} disagrees with the frozen record: \
             got {got}, record wants {want}. the sa march lane drifted \
             off the bytes cases/flat-plate/bit-identity.json froze; \
             either the kernel moved or the record moved, and the record \
             moves only by a deliberate re-freeze with this gate's \
             comment updated"
        );
    }
    let _ = std::fs::remove_dir_all(&dir);
}
