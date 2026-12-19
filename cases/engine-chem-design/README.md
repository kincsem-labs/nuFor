---
title: Engine-cut chemistry decomposition - design study
---

Research/design artifact only. NO code, NO gates, NO benchmarks produced here.
Base: origin/main d22b693b50d9 (2026-12-19). Author: trawler-ksl[bot], owner of
the engine-cut MPI lane (#31, 9e082f3) and its release-build bench (#33, 9220620).

Question: PR #33 measured the axiym engine-cut lane net-negative at np>=2
(speedup 0.59 at np=2, 0.30 at np=4) because every rank replicates the
nine-species Li2004 chemistry closure (~78-85% of step time), required today
for bit-identical restart parity (gate
`engine_cut_merges_notice_free_and_reproduces_the_serial_bytes`). Which parts
of that replicated work can be decomposed WITHOUT moving a single number?

Reading order:

| file | contents |
|---|---|
| `00-replication-map.md` | where replication happens, call chain, what each rank holds, necessity-vs-convenience per stage |
| `10-method-survey.md` | external practice survey, cited, verdict per method |
| `20-design-candidates.md` | surviving candidates with parity strategy + complexity, and killed options with reasons |
| `30-sequencing.md` | recommended implementation-phase sequencing and verification list |
| `citations.md` | full reference list with URLs |

Headline findings (details in the sections):

1. The chemistry substep is the ONLY large replicated term that is provably
   cell-independent (repo's own comment at `combustion_march.rs:613-616` plus
   the gated slab-parity receipts in the claim register). Splitting it across
   ranks preserves the byte-identical restart gate BY CONSTRUCTION - no
   tolerance relaxation, no gate edit.
2. The SRD pooling tail CANNOT be partitioned: its membership walk has
   placement-dependent reach (1-9 cells, measured, `engine_pool_reach.rs`),
   so the merged-full-state replication there is necessity, not laziness.
3. Honest speedup class on the measured 4-core box: de-duplicating chemistry
   recovers roughly np=1 parity (kills the proportional-to-ranks blowup) but
   cannot beat the fixed-core floor much, because the serial march already
   threads across the same cores. Real wins need D1b (frozen-cell early exit,
   parity-exact work reduction) or a bigger grid / more cores than one node's
   threads use well. All projections labeled; nothing here is measured.