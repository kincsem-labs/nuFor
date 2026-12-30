//! Drift guard for the march-summary marker in the CLI source.
//!
//! The `thin:` vs `think:` marker split persisted for months because
//! nothing enforced marker consistency: four MPI-lane summary format
//! strings drifted to `thin:` while the serial lanes and the guard
//! parsers stayed on `think:`. PR #90 (lead commit 711cfdc6) unified
//! the four sites; this file makes the drift class fail closed at
//! `cargo test` time by scanning the CLI source itself.
//!
//! Scan scope: crates/nufor-cli/src/main.rs only. Measured blast radius
//! at the time this guard was written (head 711cfdc6):
//!   - `thin:` in crates/*/src: 1 hit, a prose comment in
//!     crates/nufor-core/src/cutcell_axi_geom.rs:137 ("the band is
//!     deliberately thin: ..."), not a march-summary marker. A
//!     whole-src scan would false-positive on that comment.
//!   - `thin:` in crates/*/tests: 0 hits.
//!   - `thin:` in main.rs: 0 hits at this head. The four drifted format
//!     strings (mpi comb li2004, mpi park5, mpi cut, mpi park2t) are
//!     the ones 711cfdc6 unified; before that commit main.rs carried 4.
//!
//! Historical receipts (cases/mpi-hardening/receipts/*.log) and the
//! research notes under docs/ legitimately quote the old `thin: 2d`
//! form, so those trees are out of scan scope.

use std::fs;
use std::path::Path;

/// Read the CLI source at test time. CARGO_MANIFEST_DIR is baked in at
/// build time, so the test reads the same main.rs that was compiled.
fn cli_main_source() -> String {
    let path = Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("src")
        .join("main.rs");
    fs::read_to_string(&path).unwrap_or_else(|e| panic!("could not read {}: {e}", path.display()))
}

/// Drift guard: the retired march-summary marker must not reappear in
/// the CLI source. Reintroducing any `thin:` summary format string (the
/// drift class PR #90 closed) fails this test.
#[test]
fn march_summary_marker_never_reverts_to_thin() {
    let src = cli_main_source();
    let hits: Vec<(usize, &str)> = src
        .lines()
        .enumerate()
        .filter(|(_, line)| line.contains("thin:"))
        .map(|(i, line)| (i + 1, line.trim()))
        .collect();
    assert!(
        hits.is_empty(),
        "march-summary marker drift: found {} line(s) carrying the retired \
         `thin:` marker in crates/nufor-cli/src/main.rs (line: text): {:#?}\n\
         look at the march-summary format strings in main.rs; the marker was \
         unified to `think:` (PR #90, lead commit 711cfdc6). A historical \
         receipt or prose comment does not belong in main.rs either: if this \
         hit is not a march-summary format string, rework it so the marker \
         string itself never appears.",
        hits.len(),
        hits
    );
}

/// Anti-vacuity anchor: the scan must have read a populated file. The
/// post-unification count of `think:` in main.rs is exactly 13 (9
/// pre-existing sites plus the 4 MPI lanes unified by 711cfdc6;
/// measured with `grep -o 'think:' | wc -l` at head 711cfdc6). If this
/// assertion fires while the drift guard above passes, main.rs went
/// empty or moved, and the drift guard would be passing vacuously.
#[test]
fn march_summary_marker_think_anchor_present() {
    let src = cli_main_source();
    let count = src.matches("think:").count();
    assert!(
        count >= 13,
        "anti-vacuity anchor failed: expected at least 13 `think:` \
         march-summary markers in crates/nufor-cli/src/main.rs (the \
         post-unification count at 711cfdc6 is 13: 9 serial sites plus 4 \
         MPI lanes), found {count}. The drift guard is only meaningful if \
         it scanned a populated main.rs."
    );
}
