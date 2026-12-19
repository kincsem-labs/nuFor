# engine-cut chemistry bands — candidate A implementation receipt

commission: manager brief `/tmp/swarm-brief-chembands.md` (rung 2, candidate A)
worker: trawler (`trawler-ksl[bot]`)
branch: `worker/trawler/chem-bands`
base sha: `d687038` (origin/main tip at branch time; PR #45 merged docs-only
mid-recon, so the design study ships on main ahead of this implementation)
lock: acquired 2026-12-19T20:29:58Z, released at delivery (report carries both)

## what landed

design: `cases/engine-chem-design/20-design-candidates.md` (Candidate A, PR #45).
minimal faithful implementation, three microcommits:

1. `test(chem)` — red-first pure-integer partition invariant
   (`chem_bands_are_disjoint_and_cover_every_cell`, committed BEFORE impl;
   red captured: `error[E0425]: cannot find function chem_band_indices`).
2. `feat(chem)` — `chem_band_indices` + `chemistry_substep9_band`: index-set
   sibling of `chemistry_substep9`, SAME `advance_cell` dispatch, same
   internal-energy expression character-for-character, zero fp reorder.
3. `feat(mpi)` — call-site swap at the old `:639` in
   `engine_cut_step_merged_rk2` to `chemistry_band_merge`: band integration,
   species planes ride `gather_fields_mpi` + `mpi_bcast_field` in the MERGE 2
   layout verbatim (incl. live-dummy pattern for zero-width slabs), oversub
   rides one extra gathered plane reduced by plain f64 MAX (exact,
   order-free — never a sum). No ffi_mpi/Fortran signature change.

stated deviation (within stated scale): the band sibling is single-threaded
on purpose — under mpi the rank's band IS the parallel unit; stacked
intra-rank threads would violate the design's own failure-mode-2 policy
(threads-per-rank × ranks ≤ physical cores). Balance knob (contiguous vs
interleaved) deferred to bench phase per design. Total production delta:
+218/-8 across the two declared files, within the design's ~60-lines-per-file
scale once comments/docs are excluded (~150 code lines incl. doc-comments).

boundary check (declared == actual, exactly):
- `crates/nufor-core/src/combustion_march.rs` (+123)
- `crates/nufor-core/src/cutcell_combustion_mpi.rs` (+103/-8, includes module-doc update)
- `cases/engine-cut-chem-bands/` (this receipt dir; bench CSV deliberately ABSENT)
- NOTHING else: no docs/**, no Fortran, no workflows, no par-slabs, serial
  twin `cutcell_combustion.rs` byte-untouched (`git diff` on it = 0 bytes),
  `chemistry_substep9` body itself untouched (all four existing callers ride
  the unchanged function; only the mpi lane's call site swapped).

## verification (commands + results)

toolchain (CI pin honoured):
- `rustc +1.100.0 --version` → `rustc 1.100.0 (0ef1bc386 2026-11-09)`
- `cargo +1.100.0 fmt --check` → clean
- `cargo +1.100.0 clippy --workspace --all-targets -- -D warnings` → rc=0
- `cargo +1.100.0 test -p nufor-core` → 87 suites, 593 passed / 0 failed /
  44 ignored (pre-existing ignores), CORE_RC=0
- `cargo +1.100.0 test -p nufor-cli` → 14 suites, 47 passed / 0 failed, CLI_RC=0

red-before-green (partition invariant, pure integers):
- at `a1c6c2f` (test only): `cargo +1.100.0 test -p nufor-core --lib chem_bands`
  → `error[E0425]: cannot find function 'chem_band_indices' in module 'super'`
- at `f77a29d` (+impl): same command →
  `test combustion_march::tests::chem_bands_are_disjoint_and_cover_every_cell ... ok`

byte-parity gate (ZERO-EDIT, doubles as regression detector for the new path):
- test `engine_cut_merges_notice_free_and_reproduces_the_serial_bytes`
  (`crates/nufor-cli/tests/mpi_cli_engine_cut.rs`, unmodified — asserted by
  empty diff above); ran TWICE post-change: targeted standalone and inside
  the full `-p nufor-cli` suite. Both PASS.
- invocation: `cargo +1.100.0 test -p nufor-cli --test mpi_cli_engine_cut`
  with `LD_LIBRARY_PATH=/usr/lib64/openmpi/lib` (mpirun at the probed distro
  path; box load ~7–10 from co-resident SA marches — everything here ran
  `nice -19`).
- coverage: the gate itself runs serial + np=2,3,4 → the commissioned np=2
  and np=4 runs are both covered, twice over. Restart bytes BITWISE equal at
  every np; notice-free; windowed-lane marker present. Excerpt:
  `gate-pass.txt`. Fixture id: the gate's embedded #25 fixture — chamber-throat
  polygon contour, 110×40 uniform mesh, h2o2/Li2004 nine-species, mu=6e-5,
  cfl=0.3, quasi-1d seed p0=7.0e6 t0=3676.53, reservoir inflow, 12-step cap
  (`engine_case()` in the test source, verbatim from main).

commit identity: all three commits author AND committer
`trawler-ksl[bot]` with the registry noreply email (hash-compared in-process
against registry.json, literals never printed). Post-push remote readback
recorded in the delivery report.

## benchmark

NOT RUN. Explicitly confirmed: no #33-protocol wall-clock benchmark executed
this phase — measurement comes only on manager signal, per brief. Timings
visible in test logs (e.g. the gate's 244 s harness duration) are parity-test
wall times on a loaded shared box, not speedup measurements, and must not be
read as such. Receipt dir therefore carries NO bench CSV.

## honest notes

- self-review caught one wiring bug PRE-PUSH (unpack wrote only owned columns
  instead of the whole field, MERGE 2 shape); fixed inside commit 3, both
  gate runs above post-fix.
- one environment incident, disclosed: the predecessor working dir turned out
  to be a linked worktree of the SHARED checkout (`~/Bots/nuFor`), violating
  clone isolation. Repaired before any build or commit: dir moved aside,
  stale `.git/worktrees` admin pruned, fresh standalone `--depth 50` clone
  made at the mandated path. Shared checkout untouched throughout (no build,
  no test, no commit there); the accidental warm-build target-dir inheritance
  produced no writes into the shared tree (target lived inside the clone).
- gate timing note: single invocations exceed the 600 s foreground ceiling on
  this loaded box; they were run backgrounded under nice -19 and their logs
  are the evidence cited above.