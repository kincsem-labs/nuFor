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
//! lane_axi.rs, lane_serial_planar.rs, lane_sa.rs, lane_mpi_cut.rs,
//! and lane_axi_curv.rs.
//! The scope grew when the generic planar march loop was extracted out
//! of main.rs into lane_planar.rs (the main.rs decomposition, blueprint
//! full-tier step 4), again when the axisymmetric march loop was
//! extracted into lane_axi.rs (brick 2), again when the serial planar
//! march loop was extracted into lane_serial_planar.rs (brick 3), again
//! when the serial sa march loop was extracted into lane_sa.rs (brick
//! 4), again when the windowed mpi cut march loop was extracted
//! into lane_mpi_cut.rs (brick 5), and again when the axi-curvilinear
//! mpi march loop was extracted into lane_axi_curv.rs (brick 6). A
//! guard that only read main.rs would pass vacuously (0 hits) the
//! moment a march-summary marker string lived in an extracted module,
//! so all seven files are scanned together.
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
//!     for it.
//!   - `thin:` in lane_sa.rs: 0 hits at the extraction head (brick 4),
//!     same as the other three modules: the moved serial sa march loop
//!     carried no marker string (measured: 0 `think:` and 0 `thin:`
//!     inside the moved 85-line span), so the scan starts empty there
//!     too and stays a fail-closed tripwire for it. main.rs keeps its
//!     13 `think:` markers: the extraction moved none of them.
//!   - `thin:` in lane_mpi_cut.rs: 0 hits at the extraction head
//!     (brick 5), same as the other four modules: the moved windowed
//!     mpi cut march loop carried no marker string (measured: 0
//!     `think:` and 0 `thin:` inside the moved 49-line span), so the
//!     scan starts empty there too and stays a fail-closed tripwire
//!     for it. main.rs keeps its 13 `think:` markers: the extraction
//!     moved none of them (the `[mpi cut]` summary stays in the
//!     caller's reporting tail).
//!   - `thin:` in lane_axi_curv.rs: 0 hits at the extraction head
//!     (brick 6), same as the other five modules: the moved
//!     axi-curvilinear mpi march loop carried no marker string
//!     (measured: 0 `think:` and 0 `thin:` inside the moved 48-line
//!     span), so the scan starts empty there too and stays a
//!     fail-closed tripwire for it. main.rs keeps its 13 `think:`
//!     markers: the extraction moved none of them (the
//!     `[mpi o-grid]` summary stays in the caller's reporting tail).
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

/// The extracted serial sa-lane source (lane_sa.rs).
fn lane_sa_source() -> String {
    read_cli_src("lane_sa.rs")
}

/// The extracted windowed mpi cut-lane source (lane_mpi_cut.rs).
fn lane_mpi_cut_source() -> String {
    read_cli_src("lane_mpi_cut.rs")
}

/// The extracted axi-curvilinear mpi-lane source (lane_axi_curv.rs).
fn lane_axi_curv_source() -> String {
    read_cli_src("lane_axi_curv.rs")
}

/// Drift guard: the retired march-summary marker must not reappear in
/// the CLI source. Reintroducing any `thin:` summary format string (the
/// drift class PR #90 closed) fails this test. The scan covers main.rs,
/// lane_planar.rs, lane_axi.rs, lane_serial_planar.rs, lane_sa.rs,
/// lane_mpi_cut.rs, and lane_axi_curv.rs together so the guard cannot
/// pass vacuously once a march-summary marker string lives in an
/// extracted module.
#[test]
fn march_summary_marker_never_reverts_to_thin() {
    let main_src = cli_main_source();
    let planar_src = lane_planar_source();
    let axi_src = lane_axi_source();
    let serial_src = lane_serial_planar_source();
    let sa_src = lane_sa_source();
    let mpi_cut_src = lane_mpi_cut_source();
    let axi_curv_src = lane_axi_curv_source();
    let sources = [
        ("main.rs", main_src.as_str()),
        ("lane_planar.rs", planar_src.as_str()),
        ("lane_axi.rs", axi_src.as_str()),
        ("lane_serial_planar.rs", serial_src.as_str()),
        ("lane_sa.rs", sa_src.as_str()),
        ("lane_mpi_cut.rs", mpi_cut_src.as_str()),
        ("lane_axi_curv.rs", axi_curv_src.as_str()),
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
         lane_planar.rs / lane_axi.rs / lane_serial_planar.rs / \
         lane_sa.rs / lane_mpi_cut.rs / lane_axi_curv.rs; the marker \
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

/// Anti-vacuity anchor for the serial sa-lane module: lane_sa.rs must
/// be a populated file carrying the extracted sa march fn, and the
/// march must actually have left main.rs. If this fires while the drift
/// guard above passes, lane_sa.rs went empty or the sa march loop moved
/// again, and the lane_sa.rs half of the drift scan would be passing
/// vacuously. This is the brick-4 extraction guard: it pins both the
/// kernel identity inside the module (the loop must carry both sa kernel
/// branches, the solid fill, the termination tracker, and the progress
/// tick) and their absence from `run_case_2d_sa` in main.rs (the loop
/// body no longer lives there).
#[test]
fn lane_sa_source_anchor_present() {
    let src = lane_sa_source();
    assert!(
        !src.trim().is_empty(),
        "anti-vacuity anchor failed: crates/nufor-cli/src/lane_sa.rs is \
         empty; the drift guard over it would pass vacuously."
    );
    assert!(
        src.contains("fn march"),
        "anti-vacuity anchor failed: crates/nufor-cli/src/lane_sa.rs no \
         longer carries the extracted `fn march`; the serial sa march \
         loop moved again and the drift guard over lane_sa.rs would be \
         meaningless. Re-scope this guard to the new home."
    );
    // the moved span's own marker census, measured at the extraction
    // head (brick 4): the 85-line serial sa march loop carried 0
    // `think:` and 0 `thin:` markers, so the drift scan starts empty
    // here by construction. main.rs keeps its 13 `think:` markers: the
    // extraction moved none of them. this keeps the empty-start fact
    // pinned instead of assumed.
    assert!(
        src.matches("think:").count() == 0,
        "unexpected `think:` markers in lane_sa.rs: the extracted \
         serial sa march loop carried none; a marker here means the \
         loop moved again or the extraction picked up new code. \
         Re-measure and update this anchor."
    );
    // kernel identity: the extracted loop MUST carry both sa kernel
    // branches, the solid band fill, the termination tracker, and the
    // progress heartbeat. if any of these is missing the module no
    // longer holds the whole march and the byte-identity claim is
    // broken.
    // call-form tokens (with the opening paren): the module doc comment
    // names the kernels in prose, so a bare-name scan would pass even
    // if the code lost a kernel. the paren form only matches the call
    // sites, which is what the byte-identity claim rests on.
    for kernel in [
        "advance2d_sa_lts(",
        "advance2d_sa_model_rk2(",
        "apply_solid_ref(",
        "apply_solid_fn(",
        "term.keep_going(",
        "term.snapshot(",
        "term.measure(",
        "p.tick(",
    ] {
        assert!(
            src.contains(kernel),
            "lane_sa.rs is missing the sa march kernel marker `{kernel}`: \
             the extracted loop no longer carries the full march, so the \
             byte-identity of the extraction is broken. Re-extract the \
             whole loop."
        );
    }
    // absence from main.rs: the sa march loop body no longer lives in
    // `run_case_2d_sa`. the local-time-stepping kernel and the
    // closure-aware rk2 kernel are reached only through lane_sa now,
    // and main.rs delegates via the single `lane_sa::march` call.
    let main_src = cli_main_source();
    assert!(
        !main_src.contains("advance2d_sa_lts"),
        "main.rs still references `advance2d_sa_lts` after the brick-4 \
         extraction: the sa march loop body did not fully leave \
         `run_case_2d_sa`. The loop belongs in lane_sa.rs now."
    );
    assert!(
        !main_src.contains("advance2d_sa_model_rk2"),
        "main.rs still references `advance2d_sa_model_rk2` after the \
         brick-4 extraction: the sa march loop body did not fully leave \
         `run_case_2d_sa`. The loop belongs in lane_sa.rs now."
    );
    assert_eq!(
        main_src.matches("lane_sa::march").count(),
        1,
        "main.rs carries {} `lane_sa::march` call sites; the brick-4 \
         extraction wires exactly one. A different count means the call \
         site drifted.",
        main_src.matches("lane_sa::march").count()
    );
}

/// Anti-vacuity anchor for the windowed mpi cut-lane module:
/// lane_mpi_cut.rs must be a populated file carrying the extracted mpi
/// cut march fn, and the march kernel must actually have left the
/// windowed_cut branch of `run_case_2d`. If this fires while the drift
/// guard above passes, lane_mpi_cut.rs went empty or the cut march loop
/// moved again, and the lane_mpi_cut.rs half of the drift scan would be
/// passing vacuously. This is the brick-5 extraction guard: it pins the
/// kernel identity inside the module (the loop must carry
/// `cut_step_merged`, the termination tracker, the sponge relax, and
/// the progress tick) and their absence from the windowed_cut branch
/// of `run_case_2d` in main.rs (the loop body no longer lives there).
#[test]
fn lane_mpi_cut_source_anchor_present() {
    let src = lane_mpi_cut_source();
    assert!(
        !src.trim().is_empty(),
        "anti-vacuity anchor failed: crates/nufor-cli/src/lane_mpi_cut.rs \
         is empty; the drift guard over it would pass vacuously."
    );
    assert!(
        src.contains("fn march"),
        "anti-vacuity anchor failed: crates/nufor-cli/src/lane_mpi_cut.rs no \
         longer carries the extracted `fn march`; the windowed mpi cut march \
         loop moved again and the drift guard over lane_mpi_cut.rs would be \
         meaningless. Re-scope this guard to the new home."
    );
    // the moved span's own marker census, measured at the extraction
    // head (brick 5): the 49-line windowed mpi cut march loop carried
    // 0 `think:` and 0 `thin:` markers, so the drift scan starts empty
    // here by construction. main.rs keeps its 13 `think:` markers: the
    // extraction moved none of them (the `[mpi cut]` summary stays in
    // the caller's reporting tail). this keeps the empty-start fact
    // pinned instead of assumed.
    assert!(
        src.matches("think:").count() == 0,
        "unexpected `think:` markers in lane_mpi_cut.rs: the extracted \
         windowed mpi cut march loop carried none; a marker here means the \
         loop moved again or the extraction picked up new code. Re-measure \
         and update this anchor."
    );
    // kernel identity: the extracted loop MUST carry the windowed cut
    // kernel, the termination tracker, the sponge relax, and the
    // progress heartbeat. if any of these is missing the module no
    // longer holds the whole march and the byte-identity claim is
    // broken. call-form tokens (with the opening paren): the module doc
    // comment names the kernel in prose, so a bare-name scan would pass
    // even if the code lost it. the paren form only matches the call
    // sites, which is what the byte-identity claim rests on.
    for kernel in [
        "cut_step_merged(",
        "term.keep_going(",
        "term.snapshot(",
        "term.measure(",
        "sp.relax(",
        "p.tick(",
    ] {
        assert!(
            src.contains(kernel),
            "lane_mpi_cut.rs is missing the mpi cut march kernel marker \
             `{kernel}`: the extracted loop no longer carries the full \
             march, so the byte-identity of the extraction is broken. \
             Re-extract the whole loop."
        );
    }
    // absence from main.rs: the mpi cut march loop body no longer lives
    // in the windowed_cut branch of `run_case_2d`. the windowed kernel
    // is reached only through lane_mpi_cut now, and main.rs delegates
    // via the single `lane_mpi_cut::march` call. the scan is scoped to
    // the windowed_cut branch so an unrelated `cut_step_merged` mention
    // elsewhere in main.rs (there is none today) cannot mask a stale
    // loop body.
    let main_src = cli_main_source();
    let branch_start = main_src
        .find("if let Some(cut) = windowed_cut {")
        .expect("main.rs no longer carries the `if let Some(cut) = windowed_cut {` branch");
    // brace-match the branch body from its opening brace
    let body_start = branch_start + "if let Some(cut) = windowed_cut {".len();
    let mut depth = 1usize;
    let mut end = body_start;
    let bytes = main_src.as_bytes();
    let mut in_str = false;
    let mut in_char = false;
    let mut in_line_comment = false;
    let mut esc = false;
    let mut i = body_start;
    while i < bytes.len() && depth > 0 {
        let c = bytes[i] as char;
        let next = if i + 1 < bytes.len() {
            bytes[i + 1] as char
        } else {
            '\0'
        };
        if in_line_comment {
            if c == '\n' {
                in_line_comment = false;
            }
            i += 1;
            continue;
        }
        if in_str {
            if esc {
                esc = false;
            } else if c == '\\' {
                esc = true;
            } else if c == '"' {
                in_str = false;
            }
            i += 1;
            continue;
        }
        if in_char {
            if esc {
                esc = false;
            } else if c == '\\' {
                esc = true;
            } else if c == '\'' {
                in_char = false;
            }
            i += 1;
            continue;
        }
        if c == '"' {
            in_str = true;
        } else if c == '\'' {
            in_char = true;
        } else if c == '/' && next == '/' {
            in_line_comment = true;
            i += 2;
            continue;
        } else if c == '{' {
            depth += 1;
        } else if c == '}' {
            depth -= 1;
            if depth == 0 {
                end = i;
                break;
            }
        }
        i += 1;
    }
    assert!(depth == 0, "windowed_cut branch braces do not balance");
    let branch = &main_src[branch_start..end];
    assert!(
        !branch.contains("cut_step_merged("),
        "main.rs still calls `cut_step_merged(` inside the windowed_cut \
         branch after the brick-5 extraction: the mpi cut march loop body \
         did not fully leave `run_case_2d`. The loop belongs in \
         lane_mpi_cut.rs now."
    );
    assert!(
        !branch.contains("term.keep_going("),
        "main.rs still marches `term.keep_going(` inside the windowed_cut \
         branch after the brick-5 extraction: the mpi cut march loop body \
         did not fully leave `run_case_2d`. The loop belongs in \
         lane_mpi_cut.rs now."
    );
    assert_eq!(
        main_src.matches("lane_mpi_cut::march").count(),
        1,
        "main.rs carries {} `lane_mpi_cut::march` call sites; the brick-5 \
         extraction wires exactly one. A different count means the call \
         site drifted.",
        main_src.matches("lane_mpi_cut::march").count()
    );
}

/// Anti-vacuity anchor for the axi-curvilinear mpi-lane module:
/// lane_axi_curv.rs must be a populated file carrying the extracted
/// axi-curvilinear mpi march fn, and the march kernel must actually
/// have left `run_case_axi_curv` in main.rs. If this fires while the
/// drift guard above passes, lane_axi_curv.rs went empty or the curv
/// march loop moved again, and the lane_axi_curv.rs half of the drift
/// scan would be passing vacuously. This is the brick-6 extraction
/// guard: it pins the kernel identity inside the module (the loop must
/// carry `curv_step_merged`, the serial `advance2d_axi_curv` fallback,
/// the termination tracker, and the progress tick) and their absence
/// from `run_case_axi_curv` in main.rs (the loop body no longer lives
/// there).
#[test]
fn lane_axi_curv_source_anchor_present() {
    let src = lane_axi_curv_source();
    assert!(
        !src.trim().is_empty(),
        "anti-vacuity anchor failed: crates/nufor-cli/src/lane_axi_curv.rs \
         is empty; the drift guard over it would pass vacuously."
    );
    assert!(
        src.contains("fn march"),
        "anti-vacuity anchor failed: crates/nufor-cli/src/lane_axi_curv.rs no \
         longer carries the extracted `fn march`; the axi-curvilinear mpi march \
         loop moved again and the drift guard over lane_axi_curv.rs would be \
         meaningless. Re-scope this guard to the new home."
    );
    // the moved span's own marker census, measured at the extraction
    // head (brick 6): the 48-line axi-curvilinear mpi march loop carried
    // 0 `think:` and 0 `thin:` markers, so the drift scan starts empty
    // here by construction. main.rs keeps its 13 `think:` markers: the
    // extraction moved none of them (the `[mpi o-grid]` summary stays in
    // the caller's reporting tail). this keeps the empty-start fact
    // pinned instead of assumed.
    assert!(
        src.matches("think:").count() == 0,
        "unexpected `think:` markers in lane_axi_curv.rs: the extracted \
         axi-curvilinear mpi march loop carried none; a marker here means the \
         loop moved again or the extraction picked up new code. Re-measure \
         and update this anchor."
    );
    // kernel identity: the extracted loop MUST carry the merged
    // curvilinear mpi kernel, the untouched serial kernel it falls back
    // to on a plain launch, the termination tracker, and the progress
    // heartbeat. if any of these is missing the module no longer holds
    // the whole march and the byte-identity claim is broken. call-form
    // tokens (with the opening paren): the module doc comment names the
    // kernels in prose, so a bare-name scan would pass even if the code
    // lost them. the paren form only matches the call sites, which is
    // what the byte-identity claim rests on.
    for kernel in [
        "curv_step_merged(",
        "advance2d_axi_curv(",
        "term.keep_going(",
        "term.snapshot(",
        "term.measure(",
        "p.tick(",
    ] {
        assert!(
            src.contains(kernel),
            "lane_axi_curv.rs is missing the axi-curvilinear march kernel \
             marker `{kernel}`: the extracted loop no longer carries the \
             full march, so the byte-identity of the extraction is broken. \
             Re-extract the whole loop."
        );
    }
    // absence from main.rs: the axi-curvilinear march loop body no
    // longer lives in `run_case_axi_curv`. brace-match the fn body from
    // its signature and assert neither march kernel nor the termination
    // tracker call survives in it: the loop belongs in lane_axi_curv.rs
    // now and main.rs delegates via the single `lane_axi_curv::march`
    // call. scoping to the fn body (instead of the whole file) keeps an
    // unrelated mention elsewhere from masking a stale loop body.
    let main_src = cli_main_source();
    let sig = "fn run_case_axi_curv(cfg: &CaseConfig, path: &str) -> i32 {";
    let fn_start = main_src
        .find(sig)
        .expect("main.rs no longer carries the `run_case_axi_curv` signature");
    // the fn body ends at the next top-level `fn ` (or end of file):
    // fn items start at column 0 in this file, so this boundary cannot
    // land inside the fn body. a string/char/comment-aware brace matcher
    // is deliberately avoided here; absence scoping does not need one.
    let body_end = main_src[fn_start + sig.len()..]
        .find("\nfn ")
        .map(|off| fn_start + sig.len() + off)
        .unwrap_or(main_src.len());
    assert!(
        body_end > fn_start + sig.len(),
        "run_case_axi_curv body boundary not found"
    );
    let body = &main_src[fn_start..body_end];
    assert!(
        !body.contains("curv_step_merged("),
        "main.rs still calls `curv_step_merged(` inside `run_case_axi_curv` \
         after the brick-6 extraction: the axi-curvilinear mpi march loop \
         body did not fully leave the runner. The loop belongs in \
         lane_axi_curv.rs now."
    );
    assert!(
        !body.contains("advance2d_axi_curv("),
        "main.rs still calls `advance2d_axi_curv(` inside `run_case_axi_curv` \
         after the brick-6 extraction: the axi-curvilinear march loop body \
         did not fully leave the runner. The loop belongs in lane_axi_curv.rs \
         now."
    );
    assert!(
        !body.contains("term.keep_going("),
        "main.rs still marches `term.keep_going(` inside `run_case_axi_curv` \
         after the brick-6 extraction: the axi-curvilinear march loop body \
         did not fully leave the runner. The loop belongs in lane_axi_curv.rs \
         now."
    );
    assert_eq!(
        main_src.matches("lane_axi_curv::march").count(),
        1,
        "main.rs carries {} `lane_axi_curv::march` call sites; the brick-6 \
         extraction wires exactly one. A different count means the call \
         site drifted.",
        main_src.matches("lane_axi_curv::march").count()
    );
}
