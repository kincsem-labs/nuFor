---
title: Literature anchor - batch campaigns and CFD validation
---

Research/design artifact only. NO code, NO gates, NO benchmarks produced here.
Base: origin/main 2843add. The honest finding first: a batch sweep runner over
deterministic simulators, with per-case receipts and a validation hierarchy, is
STANDARD PRACTICE, not an invention. The anchors below are the established
practice the runner applies. Every URL was fetched during this pass and its
status recorded in citations.md.

## anchor 1: design of experiments for computer campaigns

Sacks, Welch, Mitchell, Wynn, "Design and Analysis of Computer Experiments",
Statistical Science 4(4):409-423 (1989), doi:10.1214/ss/1177012413. The framing
the runner inherits: "A computer experiment is a number of runs of the code with
various inputs. A feature of many computer experiments is that the output is
deterministic -- rerunning the code with the same inputs gives identical
observations."

That deterministic-output premise is exactly nuFor's contract. The engine lane
writes a byte-identical restart across independent marches
(engine-integrated-legs/PROVENANCE.md:33, four marches, one restart md5), so
the sweep's repeats are bit-identical, not noisy. DACE is why the runner can
treat a variant's receipt as a point on a curve rather than a sample of a
distribution.

The transferable rule for the runner: a deterministic simulator campaign wants a
designed set of input points, not a random scatter. The eps ladder in
20-trade-sweep-design.md is a designed one-dimensional sweep, the cheapest
non-trivial design, chosen because the trade is monotone.

## anchor 2: the CFD validation hierarchy

Oberkampf, Roy, "Verification and Validation in Scientific Computing", Cambridge
University Press (2010), doi:10.1017/CBO9780511760396. The standard treatment of
the verification-versus-validation split the repo already lives by.
Verification is "does the code solve the equations right", validation is "does
it solve the right equations".

The repo's gates are verification instruments (bit-exact re-derivation, contract
checks), and its claim register separates measured, gated, and provisional
claims on that line (claim-register.md:5). The runner inherits the hierarchy.
A sweep point is VERIFIED when its receipts re-derive bit-exactly, and only
becomes a PERFORMANCE claim when an external validation anchor exists, which
none of the first-sweep variants has.

The transferable rule: keep verification and validation separate in the sweep
report. A PASS on the bit-exact gate is a verification verdict, not a
validation verdict. The summary.csv the runner writes must not let a green gate
read as a validated performance number.

## anchor 3: CFD V&V as engineering standards

"Development and Use of Engineering Standards for Computational Fluid Dynamics
for Complex Aerospace Systems", NASA TM (2016), NTRS 20160010173. The document
records that AIAA G-077-1998(2002) was "the first engineering standards
document available to the engineering community for V&V of simulations." The
guide's full title is "Guide for the Verification and Validation of
Computational Fluid Dynamics Simulations." It records that V&V are "ongoing
activities that do not have a clearly defined completion point."

This is the standards-grade backing for the claim register's state vocabulary
and for treating a sweep as a repeating campaign, not a one-shot run. The repo's
per-variant SOURCES.md5 manifest is the receipt discipline G-077's credibility
framing implies.

The transferable rule: a sweep is a standing capability, re-run as the geometry
or the environment changes, with its receipts as the credibility record. The
runner's --dry-run and per-variant manifests serve that repeating-campaign shape.

## what is NOT claimed

No anchor here licenses a performance number. The three sources ground the
RUNNER's shape (designed deterministic campaign, verification/validation split,
receipt-backed credibility). They do not validate any eps variant's thrust or
duty. Those stay provisional until the sweep marches and an external anchor is
named. The claim-register rows added for this artifact are pointer-only and
provisional for that reason.