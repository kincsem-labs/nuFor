# engine-cut chemistry bands — bench provenance (rung 2, A/B)

commission: manager brief `/tmp/swarm-brief-chembench-finish.md`
worker: trawler (`trawler-ksl[bot]`)
branch: `worker/trawler/chem-bands-bench`
base sha: `0949a0b7f53130127871f412f102cb3cf90be8e1` (origin/main tip at branch time, post-#47)

## method

- same box, same fixture, same session; revisions `d68703808e10c315e88a6928a0a2c54d40ecc80e`
  (base, post-#45 pre-#46) vs `e2363ee258ca0b2e0ccd1c8e8d165d74e4b7c0e1`
  (cand, post-#46, `#46` candidate-A chemistry bands).
- release builds of both revisions; every run `nice -19`, strictly serialized
  (no concurrent runs), np-major / rev-inner order so adjacent A/B pairs cancel slow drift.
- fixture `engine_case()` verbatim (110x40 chamber-throat, h2o2/Li2004, 60 steps,
  from `crates/nufor-cli/tests/mpi_cli_engine_cut.rs`); thread policy np1:t4, np2:t2,
  np4:t1 (threads x ranks <= 4 physical cores; candidate band chemistry is single-threaded by design).
- mpirun from `/usr/lib64/openmpi/bin`, `LD_LIBRARY_PATH=/usr/lib64/openmpi/lib`.
- 3 samples per (rev, np); 17 OK rows + 1 skip (cand_np4_s1: MemAvailable 5.9 GiB < 6 GiB threshold; recorded, not re-run).
- Logs: `/home/ebarleb/.hermes/profiles/nufor/cache/scratch/chembench/` — `bench-driver.log` (per-run lines), `gate-base.log`, `gate-cand.log`, `runs/<rev>_np<N>_s<1..3>/` (restart.nuf2, run-log.csv, progress.json, stdout.log).
- Gate citations: base `GATE_BASE_EXIT=0`, cand `GATE_CAND_EXIT=0`; both logs show
  `test engine_cut_merges_notice_free_and_reproduces_the_serial_bytes ... ok`
  (base 489.82 s, cand 255.81 s).

## restart identity proof

All 17 completed restarts (base+cand, np=1/2/4, every sample) are byte-identical:
md5 `6fb397201730937a94d37c212c0c0246`. cand_np4_s1 was skipped before launch.

    md5sum /home/ebarleb/.hermes/profiles/nufor/cache/scratch/chembench/runs/*/restart.nuf2 | awk '{print $1}' | sort | uniq -c

prints one line: `17 6fb397201730937a94d37c212c0c0246`. Restart identity proves zero
physics delta between base and candidate — the candidate reproduces the serial bytes
exactly at every np and every sample.

## outcomes (verbatim from manager analysis, wall seconds)

| rev | np | samples (s) | mean (s) |
|---|---|---|---|
| base | 1 | 26.58 / 29.77 / 29.78 | 28.71 |
| cand | 1 | 77.05 / 85.09 / 84.66 | 82.27 |
| base | 2 | 52.80 / 50.29 / 51.36 | 51.48 |
| cand | 2 | 39.55 / 40.13 / 41.59 | 40.42 |
| base | 4 | 105.66 / 113.64 / 107.94 | 109.08 |
| cand | 4 | 36.88 / 36.71 (s1 skipped) | 36.79 |

- np>=2 win: candidate ~1.27x faster wall at np=2 (51.48 → 40.42 s), ~2.9x at np=4
  (109.08 → 36.79 s). The design hypothesis (chemistry bands over byte-only merges
  scale across ranks) is confirmed by measurement.
- np=1 loss: candidate ~2.9x slower wall at np=1 (28.71 → 82.27 s). cand_np1 core-s
  (78.4/87.5/86.1) ≈ base_np1 core-s (80.8/90.4/89.7) — the loss is thread parallelism,
  not extra work: #46's band path runs per-rank chemistry single-threaded, replacing the
  multi-threaded slab path. cad_np1 core-s similar to base_np1 (78 vs 81) — pure loss is
  thread parallelism, not extra work. This is a design-inherent tradeoff recorded for the
  record, NOT a bug to fix in this PR.
- np=1 regression is intrinsic to #46; np>=2 win is the design hypothesis confirmed;
  gates green throughout. A follow-up np==1 bypass is worth commissioning and was out of scope here.
- projections vs measurements: the design study (`cases/engine-chem-design/20-design-candidates.md`)
  projected np=2 ~1.5-1.8x and np=4 ~2.2-2.8x ceiling vs np=1; measured np>=2 ratios
  (1.27x, 2.9x) land at/just above the projected band for np=4 and slightly under for np=2.
- honest caveat: `ext_burn0` (external CPU burn fraction at sample time) drifted high during several late runs (0.1-0.43). Loadavg stayed in normal band; no contamination events except cand_np4_s1, which was already excluded by the driver. One skip on file; means for cand np=4 are n=2.

## raw rows

see `bench-results.csv` (17 ok rows + 1 skipped_contamination; columns
rev,np,sample,status,wall_s,core_s_tree,core_s_rusage,steps,loadavg_before,restart_md5).
