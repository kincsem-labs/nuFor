---
title: Docs rubric
---

**R0. Net word count must decrease.** Additive rules yield to R0. Every touched page ends strictly smaller (`wc -w`) than its origin/main version; objects replace prose, never join it.

Mechanical rules only (counts, thresholds, greppable patterns).

Sources: dealii.org/9.8.0/doxygen/deal.II/Tutorial.html + step_17/step_53; mfem.org/examples + /tutorial/fem; numpy/numpy-tutorials style guide; numpy.org/devdocs/dev/howto-docs; scipy-lectures.org/intro/numpy/gallery; su2code.github.io/docs_v7 Theory + Turbulence-Models + Using-the-Documentation; openfoam.com guide-turbulence + wiki OpenFOAM-user-guide collection; ntrs.nasa.gov 20050189209 + NASA-C-25 (19930013813).

## A. Page structure

- **S1** One feature per page; merge only when two pages document one algorithm's variants.
- **S2** Method-page anatomy, in order: what this solves (2-3 sentences); display equations; how nuFor discretizes it (code paths); RESULTS table + figure; limitations. Every `docs/numerics/**` page mentioning solve/discret/scheme/model carries a results table or an explicit "not validated yet" line.
- **S3** No level-4 headings: deepest heading is `###`.
- **S4** Opening paragraph: informative abstract, <=3 sentences, <=60 words, no "this page describes".
- **S5** Landing pages (`index.md`, `roadmap.md`, folder landings) carry a question -> page routing table.
- **S6** Folder indexes: <=150 prose words plus the table.
- **S7** Stale-feature pages deleted or re-pointed in the same change that retires the feature.

## B. Prose mechanics

- **P1** Paragraph <=3 sentences AND <=80 words (target 45). Split on blank lines, strip tables/headings/lists; flag >80.
- **P2** Max prose run <=150 consecutive words without a structural break (equation, table, figure, fence, list).
- **P3** Sentence <=30 words typical, <=45 hard; semicolon chains count as one.
- **P4** Zero em dashes in prose (the character U+2014); colon or comma instead.
- **P5** Colon chains become periods WITH recapitalization; scan edited prose for `\.\s+[a-z]{3,}` after conversion (exclude list markers, backticks, URLs, citations).
- **P6** Forbidden: connective filler (worth noting / note that / furthermore / moreover / in addition), hedging stacks (one hedge max, attached to measured facts), restating-the-obvious, signposting ("as shown below", dead "below" promises), marketing register, machine/session references. Grep case-insensitive, review hits individually.
- **P7** First person allowed where natural; corporate voice banned.
- **P8** Numbers-as-prose ban: give the numeral or drop the claim.
- **P9** Focal-word ban: no discourse-adjective filler. Forbidden: delve, showcase, crucial, leverage, robust (as praise, not "robust to noise"), seamless, intricate, meticulous, boast, garner, significant (as praise, not "significant digits"), comprehensive, utilize, facilitate, myriad, plethora. Name the object, drop the adjective.
- **P10** No sentence opens with a discourse adverb: notably, importantly, crucially, interestingly, furthermore, moreover, additionally. State the fact.
- **P11** No rhetorical rule-of-three ("X, Y, and Z") as cadence. A genuine three-item enumeration of concrete nouns is fine; a triad of abstract praise is not.
- **P12** No question-immediately-answered. Ask only a question the page then answers with evidence, or drop it.
- **P13** Sentence length varies with content. A page whose sentence lengths are all near-equal reads flat; break the monotony where the content allows.
- **P14** Em-dash density (U+2014) is a P4 violation at any count in prose. Zero per page; period or comma.
- **P15** Monotone register. Zero emotion, zero character, zero rhetorical color. No personification of code ("the gate knows", "the lane refuses"); state what the code does ("the runner exits non-zero"). No characterful adjectives or colloquialisms ("controls that bite", "honest read", "loud failure", "simply vanishes", "a crisp contact", "a later nicety"); the enforced lexicon lives in `tools/prose_lint.py` (MONOTONE). Correct form: "Each gate includes negative controls; a doctored input must fail the gate." Technical meaning stays identical; only the coloring is removed. Quoted receipt labels that carry the word (e.g. the `honest settle FAIL` rows in the claim register, which cite a PROVENANCE section title) are the one exemption and are guarded in the linter.

## C. Equations, figures, tables

- **M1** Standalone equations `$$ ... $$` on their own lines; later-referenced ones get a manual tag `(1)`; `grep -c '[$][$]'` even per page.
- **M2** Equation -> gloss -> validation triad: every display equation followed by one naming fragment (<=12 words), eventually validated by a table cell, gate name, or figure; unvalidated equations marked "illustrative" or cut.
- **M3** Every H2 section carries >=1 object (display equation, table, figure, fence, or list). Pure-prose H2 sections die.
- **M4** Figures import `cases/figtemplate.py`: white canvas, equal aspect, labeled axes with units, one panel per PNG, caption states the field shown, `<Field>, <case>, <condition>` title, relative path, lands in the same commit as its page.
- **M5** Mermaid for CONTROL FLOW only (pipelines, gates, step sequences); raster for MEASURED quantities. Never mermaid-as-data-viz.
- **M6** Tables: header row, alignment pipes, units in header cells, no merged cells, gate/run-log tables cite the source file in a footnote line. Cells carry values, units, gate names, statuses; ZERO full-sentence cells.

## D. Units and notation

- **U1** Value + thin space + unit (`0.2 m/s`); dimensionless counts plain; glue allowed only in code/inline-math.
- **U2** Scientific-notation floor: values <0.001 or >10000 in e-notation.
- **U3** One symbol per quantity site-wide; the claim register is the authority; pages link, not redefine.

## E. Numeric-claim policy

- **E1** Every number traces to a receipt: claim-register row > frozen `cases/**` CSV > PROVENANCE md5 record > named gate > published citation. No receipt: DELETE or DEMOTE to pointer. New tokens land in the register in the SAME commit.
- **E2** Cross-link, never repeat: a number lives ONCE; pages may quote a headline number only with its receipt path adjacent in the same sentence or footnote. Shared-token diff between two pages >10 triggers merge/link review.
- **E3** Register row shape: claim | value | source path | state, closed vocabulary {measured, gated, provisional, published reference, withheld, model study}.
- **E4** Gates cite gates: name the gate file and tolerance; unnamed-gate claims demote to provisional.
- **E5** "Converged" requires the strict dual gate (residual + coefficient streak) named on the page; run-finished != converged.

## F. Anti-patterns (named, avoided)

- **AP1** SU2 Theory mega-page: one system per page, validation anchor per system, "what we do differently" bullets.
- **AP2** OpenFOAM option dumps: consequence tables, mesh requirements stated, receipts everywhere, question routing.
- **AP3** Wall-of-text method pages: P1/P2 caps plus INVENTORY classifications beat narrated history; guard-list tables beat prose.

## G. Enforcement

Checker script under `tools/`, invoked by the existing hygiene workflow. Enforced by script, not taste.

Working copy: plans/docs-restyle/RUBRIC.md (gitignored); this twin ships in the phase-3 PR.
