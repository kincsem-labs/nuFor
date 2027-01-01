//! Drift guard for the march-summary marker in the CLI source.
//!
//! The `thin:` vs `think:` marker split persisted for months because
//! nothing enforced marker consistency: four MPI-lane summary format
//! strings drifted to `thin:` while the serial lanes and the guard
//! parsers stayed on `think:`. PR #90 (lead commit 711cfdc6) unified
//! the four sites; this file makes the drift class fail closed at
//! `cargo test` time by scanning the CLI source itself.
//!
//! Scan scope: crates/nufor-cli/src/main.rs, lane_planar.rs,
//! lane_axi.rs, and lane_serial_planar.rs. The scope grew when the
//! generic planar march loop was extracted out of main.rs into
//! lane_planar.rs (the main.rs decomposition, blueprint full-tier step
//! 4), again when the axisymmetric march loop was extracted into
//! lane_axi.rs (brick 2), and again when the serial planar march loop
//! was extracted into lane_serial_planar.rs (brick 3). A guard that
//! only read main.rs would pass vacuously (0 hits) the moment a
//! march-summary marker string lived in an extracted module, so all
//! four files are scanned together.
//!
//! Measured blast radius at the head this guard was first written
//! (711cfdc6):
//!   - `thin:` in crates/*/src: 1 hit, a prose comment in
//!     crates/nufor-core/src/cutcell_axi_geom.rs:137 ("the band is
//!     deliberately thin: ..."), not a march-summary marker. A
//!     whole-src scan would false-positive on that comment.
//!   - `thin:` in crates/*/tests: 0 hits.
//!   - `thin:` in main.rs: 0 hits at this head. The four drifted format
//!     strings (mpi comb li2004, mpi park5, mpi cut, mpi park2t) are
//!     the ones 711cfdc6 unified; before that commit main.rs carried 4.
//!   - `thin:` in lane_planar.rs: 0 hits at the extraction head. The
//!     moved planar march loop carried no marker string, so the scan
//!     starts empty there and stays a fail-closed tripwire for it.
//!   - `thin:` in lane_axi.rs: 0 hits at the extraction head, same as
//!     lane_planar.rs: the moved axi march loop carried no marker
//!     string (measured: 0 `think:` and 0 `thin:` inside the moved
//!     span), so the scan starts empty there too and stays a
//!     fail-closed tripwire for it.
//!   - `thin:` in lane_serial_planar.rs: 0 hits at the extraction
//!     head (brick 3), same as the other two modules: the moved serial
//!     planar march loop carried no marker string (measured: 0
//!     `think:` and 0 `thin:` inside the moved 368-line span), so the
//!     scan starts empty there too and stays a fail-closed tripwire
//!     for it. main.rs keeps its 13 `think:` markers: the extraction
//!     moved none of them.
//!
//! Historical receipts (cases/mpi-hardening/receipts/*.log) and the
//! research notes under docs/ legitimately quote the old `thin: 2d`
//! form, so those trees are out of scan scope.

use std::fs;
use std::path::Path;

/// Read one CLI source file at test time. CARGO_MANIFEST_DIR is baked in
/// at build time, so the test reads the same source that was compiled.
fn read_cli_src(name: &str) -> String {
    let path = Path::new(env!("CARGO_MANIFEST_DIR")).join("src").join(name);
    fs::read_to_string(&path).unwrap_or_else(|e| panic!("could not read {}: {e}", path.display()))
}

/// The CLI driver source (main.rs).
fn cli_main_source() -> String {
    read_cli_src("main.rs")
}

/// The extracted planar-lane source (lane_planar.rs).
fn lane_planar_source() -> String {
    read_cli_src("lane_planar.rs")
}

/// The extracted axi-lane source (lane_axi.rs).
fn lane_axi_source() -> String {
    read_cli_src("lane_axi.rs")
}

/// The extracted serial planar-lane source (lane_serial_planar.rs).
fn lane_serial_planar_source() -> String {
    read_cli_src("lane_serial_planar.rs")
}

/// Drift guard: the retired march-summary marker must not reappear in
/// the CLI source. Reintroducing any `thin:` summary format string (the
/// drift class PR #90 closed) fails this test. The scan covers main.rs,
/// lane_planar.rs, lane_axi.rs, and lane_serial_planar.rs together so
/// the guard cannot pass vacuously once a march-summary marker string
/// lives in an extracted module.
#[test]
fn march_summary_marker_never_reverts_to_thin() {
    let main_src = cli_main_source();
    let planar_src = lane_planar_source();
    let axi_src = lane_axi_source();
    let serial_src = lane_serial_planar_source();
    let sources = [
        ("main.rs", main_src.as_str()),
        ("lane_planar.rs", planar_src.as_str()),
        ("lane_axi.rs", axi_src.as_str()),
        ("lane_serial_planar.rs", serial_src.as_str()),
    ];
    let mut hits: Vec<(&'static str, usize, String)> = Vec::new();
    for (name, src) in sources {
        for (i, line) in src.lines().enumerate() {
            if line.contains("thin:") {
                hits.push((name, i + 1, line.trim().to_string()));
            }
        }
    }
    assert!(
        hits.is_empty(),
        "march-summary marker drift: found {} line(s) carrying the retired \
         `thin:` marker in the CLI march source (file:line: text): {:#?}\n\
         look at the march-summary format strings in main.rs / \
         lane_planar.rs / lane_axi.rs / lane_serial_planar.rs; the marker \
         was unified to `think:` (PR #90, lead commit 711cfdc6). A \
         historical receipt or prose comment does not belong in any of \
         those files either: if this hit is not a march-summary format \
         string, rework it so the marker string itself never appears.",
        hits.len(),
        hits
    );
}

/// Anti-vacuity anchor: the scan must have read a populated main.rs. The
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

/// Anti-vacuity anchor for the extracted module: lane_planar.rs must be
/// a populated file carrying the extracted march fn. If this fires while
/// the drift guard above passes, lane_planar.rs went empty or the march
/// loop moved again, and the lane_planar.rs half of the drift scan would
/// be passing vacuously.
#[test]
fn lane_planar_source_anchor_present() {
    let src = lane_planar_source();
    assert!(
        !src.trim().is_empty(),
        "anti-vacuity anchor failed: crates/nufor-cli/src/lane_planar.rs is \
         empty; the drift guard over it would pass vacuously."
    );
    assert!(
        src.contains("fn march"),
        "anti-vacuity anchor failed: crates/nufor-cli/src/lane_planar.rs no \
         longer carries the extracted `fn march`; the generic planar march \
         loop moved again and the drift guard over lane_planar.rs would be \
         meaningless. Re-scope this guard to the new home."
    );
}

/// Anti-vacuity anchor for the axi-lane module: lane_axi.rs must be a
/// populated file carrying the extracted axi march fn. If this fires
/// while the drift guard above passes, lane_axi.rs went empty or the
/// axi march loop moved again, and the lane_axi.rs half of the drift
/// scan would be passing vacuously.
#[test]
fn lane_axi_source_anchor_present() {
    let src = lane_axi_source();
    assert!(
        !src.trim().is_empty(),
        "anti-vacuity anchor failed: crates/nufor-cli/src/lane_axi.rs is \
         empty; the drift guard over it would pass vacuously."
    );
    assert!(
        src.contains("fn march"),
        "anti-vacuity anchor failed: crates/nufor-cli/src/lane_axi.rs no \
         longer carries the extracted `fn march`; the axisymmetric march \
         loop moved again and the drift guard over lane_axi.rs would be \
         meaningless. Re-scope this guard to the new home."
    );
    // the moved span's own marker census, measured at the extraction
    // head: the loop carried 0 `think:` and 0 `thin:` markers, so the
    // drift scan starts empty here by construction. this keeps the
    // empty-start fact pinned instead of assumed.
    assert!(
        src.matches("think:").count() == 0,
        "unexpected `think:` markers in lane_axi.rs: the extracted axi \
         march loop carried none; a marker here means the loop moved \
         again or the extraction picked up new code. Re-measure and \
         update this anchor."
    );
}

/// Anti-vacuity anchor for the serial planar-lane module:
/// lane_serial_planar.rs must be a populated file carrying the
/// extracted serial planar march fn. If this fires while the drift
/// guard above passes, lane_serial_planar.rs went empty or the serial
/// planar march loop moved again, and the lane_serial_planar.rs half
/// of the drift scan would be passing vacuously.
#[test]
fn lane_serial_planar_source_anchor_present() {
    let src = lane_serial_planar_source();
    assert!(
        !src.trim().is_empty(),
        "anti-vacuity anchor failed: crates/nufor-cli/src/lane_serial_planar.rs \
         is empty; the drift guard over it would pass vacuously."
    );
    assert!(
        src.contains("fn march"),
        "anti-vacuity anchor failed: crates/nufor-cli/src/lane_serial_planar.rs \
         no longer carries the extracted `fn march`; the serial planar march \
         loop moved again and the drift guard over lane_serial_planar.rs would \
         be meaningless. Re-scope this guard to the new home."
    );
    // the moved span's own marker census, measured at the extraction
    // head (brick 3): the 368-line serial planar march loop carried
    // 0 `think:` and 0 `thin:` markers, so the drift scan starts empty
    // here by construction. main.rs keeps its 13 `think:` markers:
    // the extraction moved none of them. this keeps the empty-start
    // fact pinned instead of assumed.
    assert!(
        src.matches("think:").count() == 0,
        "unexpected `think:` markers in lane_serial_planar.rs: the \
         extracted serial planar march loop carried none; a marker here \
         means the loop moved again or the extraction picked up new \
         code. Re-measure and update this anchor."
    );
}
