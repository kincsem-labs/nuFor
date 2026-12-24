---
title: Batch sweep runner - design
---

Research/design artifact only. NO code, NO gates, NO benchmarks produced here.
Base: origin/main 2843add. This section audits the existing tooling first, then
scopes the runner as a supplement that composes the repo's proven gate and
isolation patterns. Nothing here is implemented or marched.

## tools/bench.py audit (first, per commission)

The audit verdict is SUPPLEMENT. bench.py is a mesh-throughput sweeper over a
synthetic benchmark subcommand. It is not a case-variant orchestrator and does
not do the five things a batch sweep runner needs. Real lines, quoted not
paraphrased:

```text
tools/bench.py:2   # benchmark the release solver across a mesh sweep and print a throughput table.
tools/bench.py:13  MESHES = [int(x) for x in sys.argv[3:]] or [200, 500, 1000, 2000, 4000, 10000]
tools/bench.py:14  RUNS = 3
tools/bench.py:20  out = subprocess.run([BIN, "benchmark", str(n), str(STEPS)], capture_output=True, text=True).stdout
tools/bench.py:35  with open("bench.csv", "w") as f:
```

What that tells us. The sweep axis is cell count (bench.py:13), not case.toml
variants. The unit of work is `nufor benchmark N STEPS` (bench.py:20), a
synthetic throughput kernel, not `nufor run case.toml`. There is one
subprocess.run per config with no exception handling, so one bad config kills
the whole sweep. There are no receipts, no gates, no per-case isolation, and no
wall-time budget. The only reusable surface is the best-of-N timing loop
(bench.py:14, bench.py:17-27) and the CSV writer (bench.py:35-38).

| bench.py surface | state | runner action |
|---|---|---|
| mesh-size sweep axis | present (bench.py:13) | replace with variant axis |
| `nufor benchmark` work unit | present (bench.py:20) | replace with `nufor run case.toml` |
| best-of-N timing loop | present (bench.py:17-27) | reuse idiom, not the command |
| CSV writer | present (bench.py:35-38) | reuse for the summary table |
| manifest of case variants | absent | add |
| per-case receipts + md5 | absent | add (cases/*/receipts/ pattern) |
| failure isolation | absent | add (regression.sh pattern) |
| wall-time budget | absent | add (systemd-run user unit) |
| MPI awareness | absent | add (serial vs mpirun per variant) |

Verdict stated plainly: the runner does NOT replace bench.py and does NOT
reimplement it. It supplements. bench.py stays the throughput tool; the runner
is a new orchestrator that borrows the timing idiom and the CSV writer.

## the two patterns the runner composes

Gate invocation. tools/case_gates.sh already runs one gate per case, captures
its output, and classifies the result. Real lines:

```text
tools/case_gates.sh:51  out=$(cd "$case_dir" && python3 gates.py 2>&1)
tools/case_gates.sh:52  rc=$?
tools/case_gates.sh:57  if printf '%s' "$out" | grep -qiE "no marched field|not marched|run the case|NOT RUN:|MISS"; then
tools/case_gates.sh:59      echo "SKIP $case_dir: no marched field here"
```

The committed-vs-field mode split (case_gates.sh:6-10) is exactly the receipt
contract a sweep variant needs: a committed-mode gate must pass everywhere, a
field-mode gate reports skip where the marched field is absent.

Failure isolation. tools/regression.sh runs every group even when an earlier
one fails, so one invocation reports every problem (regression.sh:6-7). The
runner inherits that rule at case granularity: one variant's crash or gate
failure does not end the batch.

## manifest-driven case variants

A sweep manifest (TOML, matching the case-file language) lists variants. Each
variant is a case.toml plus geometry parameter overrides. The first sweep's
override is the bell expansion ratio eps; the variant regenerates its body
polygon from the committed generator and writes a per-variant case.toml.

```text
[sweep]
name        = "legs-eps"
binary      = "target/release/nufor"
out_dir     = "cases/design-loop-seed/sweep/legs-eps"
per_case_cap_s = 120
total_cap_s    = 900

[[variant]]
name        = "eps4.0"
case        = "cases/engine-integrated-legs/case.toml"
generator   = "cases/engine-clustered-pilot/rao_gen.py"
overrides   = { eps = 4.0 }
launch      = "serial"
```

Schema notes. `overrides` are the geometry knobs the generator consumes; the
generator emits verts, the runner splices them into a per-variant case.toml.
`launch` is serial, mpirun-np-N, or threads-N, read per variant (MPI section
below). `per_case_cap_s` and `total_cap_s` are the budget knobs (budget
section). The manifest is the only new file shape; case.toml stays the unit of
march.

## per-case receipts

Each variant collects under one sweep directory, in the cases/*/receipts/
pattern the gated cases already ship. The layout mirrors
engine-integrated-legs/receipts/ (SOURCES.md5, STDOUT.txt, history.csv,
profile.csv, settled.json, thrust.json) plus the gate verdict:

```text
sweep/legs-eps/
  manifest.toml                 copy of the sweep manifest
  summary.csv                   one row per variant (reuse bench.py CSV idiom)
  eps4.0/
    case.toml                   regenerated variant case
    receipts/
      history.csv  profile.csv  settled.json  thrust.json
      wall-duty.csv  STDOUT.txt
      SOURCES.md5               md5 of every committed file in the variant
      gate.txt                  gates.py stdout + exit status
```

SOURCES.md5 is the reproducibility anchor: it lists every committed file in the
variant, the same role engine-integrated-legs/receipts/SOURCES.md5 plays. The
gate verdict is captured, not re-run, so a reader can see which checks bit.

## failure isolation

Per-case status is a closed vocabulary, reported in summary.csv:

| status | meaning | source rule |
|---|---|---|
| PASS | march settled, gate exit 0 | case_gates.sh:53-55 |
| FAIL | gate exit non-zero | case_gates.sh:67-69 |
| SKIP | field-mode gate, field absent | case_gates.sh:57-59 |
| CRASH | solver non-zero, no gate verdict | regression.sh:6 (group survives) |
| TIMEOUT | per-case cap exceeded | budget section |
| BUDGET | total cap hit before variant | budget section |

The batch never aborts on a single variant. CRASH and TIMEOUT are recorded and
the loop continues, the regression.sh rule at case granularity. The summary
table is the batch report.

## budget control (the systemd-run lesson)

The recorded failure mode is parenting a long march to an interactive kernel.
The repo's own receipt names the fix. The combustion-stability driven record ran
9000 steps, wall 5283.4 s, "under a systemd user unit so the long run survives
the shell" (combustion-stability/PROVENANCE.md:172-173). The runner launches
each march as a systemd user unit with a wall-time cap, never as a child of the
sweeping shell:

```text
systemd-run --user --unit=nufor-sweep-<variant> --collect \
  --property=RuntimeMaxSec=<per_case_cap_s> \
  --property=MemoryMax=<cap> \
  -- target/release/nufor run <variant case.toml>
```

RuntimeMaxSec is the per-case wall-time cap. MemoryMax is the memory guard that
keeps a runaway lane from exhausting host memory (the shared-host lesson: two
concurrent heavy lanes killed each other at exit 137). The runner polls the
unit, collects receipts on completion, and on cap-exceeded marks TIMEOUT and
moves on. The total cap stops the batch before it overruns its window.

Per-case caps derive from existing receipts, not guesses. The table below is a
design knob, provisional until the runner marches; the wall times are measured.

| lane | measured wall | receipt | per-case cap (design) |
|---|---|---|---|
| engine-integrated-legs | 9.9 s | receipts/STDOUT.txt:6 | 120 s |
| ramjet-duct | 249 s | receipts/STDOUT.txt:886 | 600 s |
| aeroshell station | 113-271 s | claim-register.md:24 | 600 s |
| combustion driven | 5283 s | PROVENANCE.md:173 | 7200 s |

Cap rule: measured wall times four, rounded up, as a design starting point. The
first sweep's variant is 9.9 s, so a 120 s cap carries twelve-fold headroom and
still finishes inside a minute on an idle host.

## MPI awareness

Not every lane is serial, and not every lane can be parallel. The runner reads
launch mode per variant and refuses unsafe fan-out.

| lane | launch | evidence |
|---|---|---|
| engine-integrated-legs | serial, threads=4 | case.toml:96; no mpirun in case dir |
| ramjet-duct | serial, threads=4 | case.toml:55; no mpirun in case dir |
| chamber-throat | serial | no mpirun in case dir |
| o-grid axiym | rank-guarded, np=1 | mpi_cli_ogrid_guard.rs:4-12 |

The o-grid precedent is the rule. The curvilinear o-grid runner has no MPI
decomposition. Before the guard, `mpirun -np N` ran the full serial march on
every rank, and every rank raced rank 0 onto the same output files
(mpi_cli_ogrid_guard.rs:5-10). The guard stands non-root ranks down.

The runner inherits that contract. It refuses to mpirun a lane without a
decomposition guard, and runs guarded lanes only at a known rank count. The
first sweep's variant is the serial legs lane, so the first sweep is
single-process by construction.

## CLI shape (design, not shipped)

```text
tools/sweep.py <manifest.toml> [--dry-run] [--only <variant>] [--total-cap <s>]
```

`--dry-run` regenerates every variant case.toml and prints the plan without
marching, the cheap pre-flight the campaign discipline wants. `--only` runs one
variant for debugging. `--total-cap` overrides the manifest total. The command
exits non-zero if any variant is FAIL or CRASH, zero only on a clean sweep, the
regression.sh contract at batch level.

## killed options

| option | reason killed |
|---|---|
| replace bench.py | different work unit (`benchmark` vs `run`); bench.py stays the throughput tool |
| pure bash loop | no manifest, no geometry overrides, no budget; borrow its isolation, not its shape |
| GNU parallel / xargs | no receipt collection, no gate classification; concurrent heavy lanes OOM-killed each other (exit 137) |
| tmux / screen session | dies with the shell; systemd user unit is the recorded survival pattern |
| CSV manifest | overrides are nested geometry; case files are TOML, so the manifest is TOML |
| cloud / cluster dispatch | out of scope; single-box repo, no cluster infrastructure exists |
| parent marches to the sweeping shell | the recorded mem-guard failure; systemd-run user unit is the fix |