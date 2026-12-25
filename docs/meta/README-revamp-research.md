---
title: README revamp research
---

Patterns surveyed for the README and docs-page revamp. Sources opened and read,
not cited from memory. Cantera docs rate-limited this session (HTTP 429 on every
path tried); the repo's own restyle rubric already encodes its equation-first
pattern, so nothing was lost by the miss.

| source | what was read |
|---|---|
| mfem.org/examples | the example index: one entry per example |
| ntrs.nasa.gov 20050189209 | NASA Publications Guide for Authors, sections 4.2-4.4 |
| tokio.rs/tokio/tutorial | tutorial landing + "when not to use" section |
| tailwindcss.com/docs/upgrade-guide | change-class layout |
| doc.rust-lang.org/cargo/guide | guide landing, chapter-per-question shape |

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
   every measured quantity in the README lives in a table with a receipt column;
   no number appears only in a sentence.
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