---
title: Citations - design-loop seed
---

Every external URL was fetched during the study pass (2026-12-24) and carries at
least one claim used in the section files. Status codes below are the HTTP
results of that fetch. In-repo refs carry `file:line` at base 2843add
(origin/main tip at study time; every ref re-verified after the fast-forward).

External (`30-literature-anchor.md`):

1. Sacks, J., Welch, W.J., Mitchell, T.J., Wynn, H.P., "Design and Analysis of
   Computer Experiments", Statistical Science 4(4):409-423 (1989).
   Open access. Used for: the deterministic-computer-experiment premise
   (rerunning the code with the same inputs gives identical observations), which
   is nuFor's restart-bit-identity contract, and the designed-input-points rule
   for a monotone trade sweep.
   https://doi.org/10.1214/ss/1177012413 (fetch: 200; landing:
   https://projecteuclid.org/journals/statistical-science/volume-4/issue-4/Design-and-Analysis-of-Computer-Experiments/10.1214/ss/1177012413.full,
   fetch: 200)
2. Oberkampf, W.L., Roy, C.J., "Verification and Validation in Scientific
   Computing", Cambridge University Press (2010). Used for: the
   verification/validation split the claim register already encodes, and the
   rule that a bit-exact gate PASS is a verification verdict, not a validation
   verdict.
   https://doi.org/10.1017/CBO9780511760396 (fetch: 200; title confirmed on the
   Cambridge Core landing page)
3. "Development and Use of Engineering Standards for Computational Fluid
   Dynamics for Complex Aerospace Systems", NASA TM (2016), NTRS 20160010173.
   Used for: the record that AIAA G-077-1998(2002) was the first CFD V&V
   engineering standard, and that V&V are ongoing activities without a defined
   completion point, which grounds the sweep's repeating-campaign shape.
   https://ntrs.nasa.gov/citations/20160010173 (fetch: 200 after one retry;
   full text:
   https://ntrs.nasa.gov/api/citations/20160010173/downloads/20160010173.pdf,
   fetch: 200, content-type application/pdf, first page confirmed to name
   AIAA G-077-1998)

A candidate anchor was dropped: McKay, "Verification of Computer Programs"
(Technometrics 21(2), 1979, doi:10.1080/00401706.1979.10489755). The
publisher DOI answered 403 to every fetch shape tried, so it ships as a named
unverified reference only where the repo already cites it, and never as a
verified URL here. The brief's rule: a citation that cannot be web-verified is
dropped or marked unverified, never shipped as verified.

In-repo evidence anchors relied on by this artifact (no external citation):

- `tools/bench.py:2,13,14,20,35` - the mesh-throughput sweep and its work unit
  (`nufor benchmark`), the basis of the supplement-not-replace verdict.
- `tools/case_gates.sh:6-10,51-59,67-69` - the per-case gate invocation, the
  committed-vs-field mode split, and the PASS/FAIL/SKIP classification the
  runner composes.
- `tools/regression.sh:6-7` - the "every group runs even when an earlier one
  fails" isolation rule the batch inherits at case granularity.
- `cases/engine-integrated-legs/receipts/STDOUT.txt:6` - the 9.9 s measured
  wall time that sets the first sweep's per-case cap.
- `cases/engine-integrated-legs/receipts/thrust.json` - the committed thrust
  post (11788 N, Cf 1.2419) the sweep's eps=4.0 point must reproduce.
- `cases/engine-integrated-legs/README.md:19-20` - the thrust and 1.008 MW wall
  duty at the committed eps=4.0 point.
- `cases/engine-integrated-legs/gates.py:247,379-380,404-432` - the bit-exact
  thrust re-derivation (`rel_tol=0.0, abs_tol=0.0`) and the wall-duty checks
  each sweep point inherits.
- `cases/engine-integrated-legs/PROVENANCE.md:33,62,66-69,89-91` - the
  four-marches-one-restart determinism, the re-derivation chain, and the four
  tampered-receipt negative controls.
- `cases/engine-clustered-pilot/rao_gen.py:34-35,54` - the chamber-throat
  hand-sampled-contour kill and the EPS anchor that is the sweep axis.
- `cases/ramjet-duct/receipts/thrust.json:16-17` - the net-negative duct thrust
  (-1894 N) that kills the ramjet family as a trade.
- `cases/ramjet-duct/receipts/STDOUT.txt:886` - the 249 s measured wall that
  makes the duct 25x the cost of the legs point.
- `docs/research/claim-register.md:5,24,26` - the state vocabulary, the aeroshell
  station wall times (113-271 s), and the field-mode receipt regeneration rule.
- `cases/combustion-stability/PROVENANCE.md:172-173` - the systemd user unit
  that let a 5283 s march survive the shell, the budget-control precedent.
- `crates/nufor-cli/tests/mpi_cli_ogrid_guard.rs:4-12` - the o-grid rank-guard
  precedent the runner's MPI awareness inherits.
- `cases/engine-integrated-legs/case.toml:96`, `cases/ramjet-duct/case.toml:55`
  - the serial threads=4 launch mode of the two candidate lanes.