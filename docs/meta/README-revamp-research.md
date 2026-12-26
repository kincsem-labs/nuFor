---
title: README revamp research
---

Patterns surveyed for the README and docs-page revamp. Sources opened and read,
not cited from memory.

| source | what was read |
|---|---|
| Cantera README.rst | repo README: "What is Cantera?" + capability bullets + language links + install |
| SU2 README.md | repo README: intro + build badges + news/docs links + developer model |
| OpenFOAM README.org | repo README: about paragraph + download/doc/style-guide links |
| mfem.org/examples | the example index: one entry per example |
| ntrs.nasa.gov 20050189209 | NASA Publications Guide for Authors, sections 4.2-4.4 |
| tokio.rs/tokio/tutorial | tutorial landing + "when not to use" section |
| tailwindcss.com/docs/upgrade-guide | change-class layout |
| doc.rust-lang.org/cargo/guide | guide landing, chapter-per-question shape |

## CFD README shapes

The three CFD READMEs share a shape, and none is a changelog of recent runs:

| element | Cantera | SU2 | OpenFOAM |
|---|---|---|---|
| what-it-is paragraph | yes | yes | yes |
| capability list | bullets | prose | prose |
| representative figure | no | logo only | no |
| install / quickstart pointer | yes | yes | yes |
| docs + license links | yes | yes | yes |

Distilled shape for the nuFor README: a tight what-it-is (1-3 sentences), a
scannable capability list, one representative figure, a quickstart pointer, the
run pipeline, links to docs + roadmap + license. The detailed workstream
receipts stay in docs/, not the README.

## Patterns adopted

1. **Equation opens the topic, one per idea.** MFEM states the PDE in a display
   block, then two sentences of what the example shows. No page earns a paragraph
   before its first equation. Adopted: every README/docs section on a physical
   quantity leads with the equation or the number table, prose last at one
   sentence per section.
2. **Titles and captions must survive the table of contents.** NASA rule: a
   reader of the contents list understands the illustration before opening it;
   never two figures share a title. Adopted: figure titles carry field + case +
   condition, captions state the field shown, receipt path adjacent.
3. **Tables are the primary object; prose carries only what tables cannot.**
   MFEM and Cargo landings are routing tables or short imperative lists. Adopted:
   every measured quantity lives in a table with a receipt column; no number
   appears only in a sentence.
4. **Honest negatives are first-class results.** Tokio's "when not to use" is a
   first-class section, not a footnote. Adopted: the stability sweep's unresolved
   verdict, the ramjet's negative net thrust, and the sweep's two settle FAILs
   get their own table rows and figure marks, not caveats buried in prose.
5. **Change-class and question-class headings.** Tailwind groups changes by
   class; Cargo groups chapters by the question. Adopted: README section names
   are the capability or the measured question, never "Overview" or "Summary".
6. **Cut list.** Signposting ("this page describes"), meta-phrases, helper
   prose, parenthetical supplements, colon chains. All already forbidden by
   docs/meta/rubric.md P5/P6; the revamp applies them to the README and the
   cluttered pages, not just new pages.

## Prose patterns the rubric forbids

A reviewer spots these cadence patterns before the rubric rules do. Each is
greppable; the repo hygiene gate enforces them mechanically (rubric G).

| pattern | forbidden form | house rule |
|---|---|---|
| focal words | delve, showcase, crucial, leverage, robust, seamless, intricate, meticulous, boast, garner, notably, importantly, comprehensive, utilize, facilitate, myriad, plethora | P9; name the object, drop the adjective |
| em-dash density | " — " standing in for a comma | P4; period or comma |
| adverb openers | "Notably," "Importantly," "Crucially," "Interestingly," at sentence head | P10; state the fact |
| rule-of-three | "X, Y, and Z" rhetorical triad | P11; enumerate, or keep the load-bearing item |
| question-then-answer | a rhetorical question the next sentence answers | P12; ask only what the page answers with evidence |
| uniform cadence | low sentence-length variance across a page | P13; vary length with the content |
| filler | "it is worth noting," "in order to," "this section covers" | P6; cut |

Sources: the CFD READMEs above carry none of these; NASA Publications Guide
(ntrs.nasa.gov 20050189209) sections 4.2-4.4 on plain declarative prose; the
repo rubric.