---
title: Design-loop seed - batch sweep runner + gated trade sweep - scoping study
---

Research/design artifact only. NO code, NO gates, NO benchmarks produced here.
Base: origin/main 2843add (2026-12-24). Author: iguazu-ksl[bot], worker on the
AUTO-GOAL v2 rung-4 design pass. Every claim carries a file:line receipt at that
tip. Every citation URL resolves; citations.md states how each was checked.

The question this answers: nuFor's engine cases are individually gated, but
nothing orchestrates MANY case variants, collects per-case receipts, isolates
failures, and reports the trade. This directory scopes that batch sweep runner
and designs the ONE gated geometry/performance trade sweep that proves the loop
works. The implementation rung has since landed the runner
(`tools/sweep_runner.py`) and marched the first gated sweep (`sweep/legs-eps/`:
five eps points, receipts, summary.csv, PROVENANCE.md). The measured trend and
the two honest settle FAILs ride in that sweep's PROVENANCE; the claim-register
rows moved off provisional. This README and the two design docs stay as written.

Reading order:

| file | contents |
|---|---|
| `10-runner-design.md` | tools/bench.py audit (reuse/replace/supplement verdict); manifest-driven variants; per-case receipts; failure isolation; systemd-run budget control; MPI awareness; CLI, manifest, and receipt shape; killed options |
| `20-trade-sweep-design.md` | the chosen trade (Rao bell expansion ratio vs thrust, Cf, wall duty); expected shape; per-point bitwise gate; tampered-receipt negative controls; killed alternative families |
| `30-literature-anchor.md` | batch-computer-experiment and CFD V&V anchors; the honest "standard practice" verdict |
| `citations.md` | reference list with URLs and resolution status; in-repo receipt index |

Headline findings:

1. tools/bench.py is a 43-line mesh-throughput sweeper, not a case-variant
   orchestrator. It sweeps cell counts through `nufor benchmark` (bench.py:13,
   bench.py:20), not case.toml variants, and writes a throughput table with no
   receipts, gates, isolation, or budget. The runner SUPPLEMENTS it. It
   composes the gate pattern from case_gates.sh and the isolation pattern from
   regression.sh, and leaves bench.py alone.
2. The chosen trade is the Rao bell expansion ratio eps against marched thrust
   coefficient and wall duty, on the engine-integrated-legs lane. Each point
   costs 9.9 s (engine-integrated-legs/receipts/STDOUT.txt:6). The gate is the
   existing thrust.py bit-exact re-derivation plus gates.py. The contour
   regenerates from the committed engine-clustered-pilot/rao_gen.py. No new
   post code is needed for the first sweep.
3. Three alternative families are killed with reasons. ramjet-duct posts a
   net-negative thrust and zero wall flux at 25x the cost. chamber-throat
   carries a hand-sampled contour with no parameter generator. The aeroshell-h
   family has identical polygons across its four cases, so it sweeps altitude,
   not geometry. The aeroshell family stays as the runner's later
   operating-condition sweep.
4. The runner launches every march under a systemd-run user unit with a
   per-case and a total wall-time cap. Parenting a long march to an interactive
   kernel is the recorded mem-guard failure. The user unit survives the shell
   (combustion-stability/PROVENANCE.md:173).

Scope boundary: this PR ships the design and the literature anchor only. No
runner code, no marches, no new gates. The claim-register rows added here are
pointer-only and provisional; nothing is measured or gated by this artifact.