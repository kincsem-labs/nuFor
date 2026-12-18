# nuFor docs restyle rubric

Derived 2026-12-17 from external survey: FEniCS/DOLFINx docs, deal.II step-N
tutorials, MFEM examples + tutorials, NumPy tutorial style guide + devdocs,
SciPy lecture notes, SU2 v7 docs, OpenFOAM user guide + wiki, NASA publications
guide for authors (NTRS 20050189209) and NASA technical-report-writing guidance
(NASA-C-25). Every rule is mechanical: a count, a threshold, or a greppable
pattern. Taste enters only in rule selection, not enforcement.

Sources consulted (exact pages):
- https://dealii.org/9.8.0/doxygen/deal.II/Tutorial.html (four-part tutorial contract)
- http://dealii.org/developer/doxygen/deal.II/step_17.html, step_53.html (intro -> program -> results shape)
- https://mfem.org/examples/, https://mfem.org/tutorial/fem (equation-first example pages)
- https://github.com/numpy/numpy-tutorials/blob/main/content/tutorial-style-guide.md (avoid asides; figures double win; concrete payoffs)
- https://numpy.org/devdocs/dev/howto-docs.html (Diataxis four-formula split)
- https://scipy-lectures.org/intro/numpy/gallery.html (gallery layout, figure-per-concept)
- https://su2code.github.io/docs_v7/Theory (ANTI-PATTERN A), https://su2code.github.io/docs_v7/Turbulence-Models (counter-example: short paragraphs, select-a-model tables, "what we do differently" bullets), https://su2code.github.io/docs_v7/Using-the-Documentation (question->page routing table)
- https://www.openfoam.com/documentation/guides/latest/doc/guide-turbulence.html and https://wiki.openfoam.com/Collection_of_turbulence_modeling (ANTI-PATTERN B)
- https://ntrs.nasa.gov/api/citations/20050189209/downloads/20050189209.pdf (headings <=3 levels, informative abstract <=200 words, cross-reference checking)
- https://ntrs.nasa.gov/api/citations/19930013813/downloads/19930013813.pdf (equations numbered when referenced later; abbreviate units after numbers; discrepancies explained)

## A. Page structure

**S1. One feature per page.** A page exists where the feature lives
(`numerics/2d/<feature>.md`). Merge candidates only when two pages document one
algorithm's variants. Source: DOLFINx splits C++/Python docs per component;
MFEM one example per page. Check: no page documents two unrelated solver
features (manual review at triage).

**S2. Anatomy of a method page (deal.II contract).** Five blocks in order:
(1) what this solves, 2-3 sentences; (2) the equations as display blocks;
(3) how nuFor discretizes it (stencil, flux, limiter - short, pointed at code
paths); (4) RESULTS: table of measured values plus the figure; (5) limitations
and open items. Source: deal.II Tutorial.html ("Introduction / commented
program / Results / plain program"); SU2 Turbulence-Models shows the compact
form. Check: every `docs/numerics/**` page containing the words
"solve|discret|scheme|model" has a results table or an explicit
"not validated yet" line.

**S3. Heading depth cap: 3 levels.** `###` is the deepest heading. NASA guide
5.1: headings "ranked in no more than three levels". Check:
`grep -c '^####' page` must be 0.

**S4. Opening paragraph is an informative abstract, <=3 sentences, <=60 words.**
Objectives + methods + results, NASA abstract elements (200-word ceiling scaled
down for pages). No "this page describes" meta-openers. Check: first non-heading
paragraph word count <=60.

**S5. Question-routing table on landing pages.** `index.md`, `roadmap.md`,
folder landings carry a table mapping reader question -> page. Source: SU2
"Using the Documentation" table. Check: each `*/index.md` has >=1 markdown
table.

**S6. Landing pages stay thin.** Folder index pages: <=150 words of prose plus
the routing table. Source: SciPy lecture notes chapter TOCs; DOLFINx version
hub. Check: `wc -w docs/**/index.md` <=150 prose words.

**S7. Stale-feature pages get deleted or re-pointed in the same change that
retires the feature.** Project-ops fact: a docs page describing deleted
behavior is a defect (stale claims anywhere = defect, standing directive).
Current instance: `numerics/tools/web-ui.md` documents the retired `nufor
serve` lane (serve.rs deleted in b1d0a54); phase 2 confirms and deletes or
rewrites to the shipped CLI surface. Check: grep page names against
`git log --diff-filter=D --name-only` for deleted source modules.

## B. Prose mechanics

**P1. Paragraph: <=3 sentences AND <=80 words, target <=45.** Baseline today:
33/81 pages contain paragraphs >100 words, worst 280 (boundaries.md). Source:
SU2 Turbulence-Models paragraph rhythm; numpy style guide "don't explain
anything the learner doesn't need". Check: split on blank lines, strip table/
heading/list markers; flag any paragraph >80 words.

**P2. max_prose_run: <=150 consecutive words without a structural break.** A
structural break = display equation, table, figure, code fence, or bullet list.
Source: MFEM annotated examples interleave prose with code/eq at ~3-sentence
cadence; OpenFOAM anti-pattern shows uninterrupted narration losing readers.
Check: sliding counter over prose-only stream.

**P3. Sentence: <=30 words typical, <=45 hard.** Measured worst today (after
stripping frontmatter/fences/tables): 247-word run-on in engine-wall-bracket.md
(artifact-table narration), 168 in mpi.md, 152 in roadmap.md ("Where we are"
laundry list). Semicolon-chain stacks count as one sentence for this check.
Check: max sentence word count per paragraph-joined prose, fences and tables
excluded.

**P4. Zero em dashes in prose.** House rule (humanizer pass) already binding;
baseline 25 em dashes across 5 pages (uplus-checkerboard 12,
engine-cut-mpi-diagnosis 7). Rewrite as period/comma/parenthesis, never ` — `.
Check: `grep -c '—' page` == 0 outside quoted literature titles.

**P5. Colon chains become periods - WITH recapitalization.** The roadmap
conversion defect class: `MHD.no magnetic`, `CFD-DSMC.below 43 km`, `CI.a rust
audit` (roadmap.md L82/L83/L166) and lowercase sentence starts after periods
across ~12 further pages (viscous.md, equilibrium-air.md,
engine-wall-bracket.md, sa-model.md, case-toml.md, 3d/solver.md,
foundations/state-grid.md, mpi.md, boundary-groups.md, amr-march-design.md,
regression-suite.md). Rule: `X: Y` -> `X. Y` ONLY when Y is capitalized as a
new sentence; glued forms fixed by hand; scan edited prose for
`\.\s+[a-z]{3,}` after any conversion. Check: regex sweeps P5a (glued acronym
forms) and P5b (lowercase after period), both excluding list markers, backtick
spans, URLs, and citations.

**P6. Forbidden phrases (delete on sight):**
- Connective filler: "it is worth noting", "note that", "furthermore",
  "moreover", "in addition", "additionally", "however," sentence-openers
  stacked twice, "in conclusion", "to summarize", "as mentioned above",
  "building on this", "with that said".
- Hedging stacks: "may possibly", "could potentially", "somewhat", "relatively
  speaking", triple qualifiers ("quite fairly well"). One hedge max per claim,
  and hedges attach to measured facts ("within 2%"), not to adjectives.
- Restating-the-obvious: "in other words", "that is to say", "which means
  that" unless immediately defining a symbol.
- Signposting: "as shown below", "the figure below", "we will now discuss" -
  replace with direct content or a real cross-link (dead "below" promises are
  already banned).
- Marketing/business register: "product thesis", "customer", "value
  proposition", " Own your mesh"-style imperatives, significance-inflation
  openers ("notable changes", "graduated cadence"), bolded inline pseudo-headers.
- Machine/session references: "this box", "session pace", agent voice.
Check: `grep -inE '(worth noting|note that|furthermore|moreover|in addition|possibly|potential ly|in other words|as shown below|below\b)'` reviewed hit-by-hit; allowed contexts whitelisted per file.

**P7. First person is allowed and expected where natural** ("I measured",
"I have not validated this") - college-student register, standing house rule.
Corporate "we/this project" voice banned. Not mechanically checkable; enforced
at humanizer pass. Kept here so the rubric is complete.

**P8. Numbers-as-prose ban.** A quantity described in words when a numeral
exists ("roughly ten to twenty-five percent" for a measured 20.78%) is a
violation; give the numeral or drop the claim. Source: NASA "accuracy,
precision, reproducibility ... clearly stated"; discrepancy-explained rule.
Check: prose numerals-vs-spelled-numbers review during phase 2 per page.

## C. Equations, figures, tables

**M1. Display-block convention (KaTeX).** Standalone equations use `$$ ... $$`
on their own lines; in-prose symbols use `$x$`. An equation referenced later
gets a manual number tag `(1)` in text ("eq. (3) sets ...") - never auto-number.
Source: NASA-C-25 "Equations needed for later reference are numbered";
MFEM pages number the Poisson pair. Check: `grep -c '\$\$'` even per page;
cross-reference regex `eq\. \(\d\+\)` resolves.

**M2. Equation -> gloss -> validation triad.** Every display equation is
followed by one line naming each new symbol, then eventually by a measured
quantity that validates it (table cell, gate name, or figure). An equation with
no downstream validation gets marked "illustrative" or cut. Source: MFEM
tutorial/fem (Poisson eq -> annotated code -> actual iteration output);
deal.II Results sections interpret output. Check: method page contains >=1
validation table or "not validated" statement (S2).

**M3. Minimum object density: every H2 section carries >=1 of {display
equation, table, figure, code fence, bullet list}.** Pure-prose H2 sections die.
Baseline: 20+ pages currently have ZERO figures and ZERO tables site-wide
(including 1d/sod, 1d/lax, blasius, euler, oblique-shock, turbulent-plate,
shock-reflection - validation pages with no data objects at all). Source:
NumPy "figures are a double win"; SciPy gallery figure-per-concept. Check:
per-H2 object count script.

**M4. Figure rules (house template, binding).** Line plots import
`cases/figtemplate.py`; white canvas, equal aspect, real axis labels with
units; one panel per PNG; caption states the field actually shown (thermo
claims get temperature fields, schlieren is a density-gradient picture). Titles:
`<Field>, <case>, <condition>`. New figures land in the same commit as the page
they illustrate, relative path, white opaque background. Source: standing
user directives; caption-honesty rule. Check: image src resolves at build;
caption mentions field name.

**M5. Mermaid vs raster selection.** Mermaid for CONTROL FLOW only: build
pipelines, gate wiring, step sequences, dependency graphs (roadmap ladder is
the model). Raster PNG (via figtemplate) for MEASURED quantities: profiles,
fields, convergence curves, comparison charts. Never mermaid-as-data-viz,
never a screenshot of a plot. Check: `mermaid` fences contain node/edge syntax
and no numeric series; `![` images sit next to a results table.

**M6. Table format.** Header row always; alignment pipes; no merged cells;
numbers right-aligned by convention; units in the header cell (`cf (local)`),
not repeated per row; a table that quotes a gate or run-log cites the source
file in a footnote line under the table. Source: NASA "tables and figures
integrated into the text" + receipt discipline. Check: manual at phase 2.

## D. Units and notation

**U1. Siemens-style units: value + thin space + unit.** `0.2 m/s`, `4.8e-7
Pa s`, `320x176` grids unchanged (dimensionless counts), `MW/m^2` in prose,
`MW/m2` acceptable inside tables/code. No unit glued to the numeral except in
code/inline-math contexts where a space breaks rendering (`$5.18\times10^{-5}$`).
SI base units preferred; km/s and MPa allowed as prefixed SI. Check:
`grep -nE '[0-9](km/s|m/s|MPa|kPa|K)\b'` reviews glue violations (allow
whitelist: filenames, version strings).

**U2. Scientific notation floor.** Values <0.001 or >10000 written in e-notation
(`5.18e-5`, not 0.0000518). Source: house usage already dominant; NASA
precision rule. Check: regex for long decimal strings.

**U3. Symbol consistency.** One symbol per quantity site-wide: `cf` skin
friction (not c_f/Cf interchangeably in prose), `u+` inner-scaled velocity,
`Re_theta` momentum-thickness Reynolds. The claim register is the authority for
symbol spellings; pages link, not redefine. Source: NASA symbols-list
discipline (alphabetical, defined once).

## E. Numeric-claim policy (receipt discipline)

**E1. Every number traces to a receipt.** Acceptable receipts, in priority
order: (a) `docs/research/claim-register.md` row; (b) frozen CSV under
`cases/**` (regenerable by a committed `analyze.py`); (c) `cases/*/PROVENANCE.md`
md5-pinned march record; (d) a gate (`gates.py`, `tools/case_gates.sh`) that
re-measures against a stored reference; (e) published literature value with
citation. A number with none of these is DELETE or DEMOTE to a pointer - no
third category. Current baseline: 93% of distinct numeric tokens across 81
pages match the receipt corpus at 4-sig-fig normalization; residual
unreceipted tokens concentrate in uplus-checkerboard (14), engine-wall-bracket
(12), threading (10), cut-cell-wall-pump (9), chamber-throat (8),
engine-cut-mpi-diagnosis (8), optimization-ledger (7). Check: the sig-4 corpus
matcher (plans/docs-restyle tooling) run per page after every edit; new numeric
tokens must land in the claim register in the SAME commit.

**E2. Cross-link, never repeat.** A number lives ONCE - in the claim register
or a frozen CSV - and pages link to it (`[[research/claim-register|the claim
register]]`, or the receipt path in backticks). Pages may quote a headline
number ONLY with its receipt path adjacent in the same sentence or table
footnote. Violations to fix in phase 2: roadmap.md carries perf numbers
("3.96 h for 11,549 steps", "9791 N at Cf 1.102, Isp 264 s") despite its own
header vow "this file tracks sequence, not numbers"; results.md and
claim-register overlap heavily (pick one home per claim family, the other links).
Source: our own claim-register design; SU2 reference pages state extraction
limits; NASA claim/source table practice. Check: duplicated-token diff between
any two pages >10 shared numeric tokens triggers a merge/link review.

**E3. Register row shape.** claim | value | source (path) | state
{measured|gated|provisional|published reference|withheld|model study}. States
are closed vocabulary; "withheld" stays withheld until a gate closes it
(catalytic accommodation precedent). New rows added in the same commit that
first publishes the number anywhere else. Check: state column values subset of
the closed vocabulary.

**E4. Gates cite gates.** When a page says a gate holds a bound, name the gate
file and the tolerance (`cases/aeroshell-station/gates.py`, within 12% fluxes /
6% forces - the pattern already used). Unnamed-gate claims demote to provisional.
Check: `gate` mentions resolve to an existing path.

**E5. Convergence language is bounded.** "Converged" requires the strict dual
gate (residual + coefficient streak) named on the page; run-finished !=
converged; window means carry settled/unsettled verdicts. Source: standing
verification doctrine. Check: word "converged" in prose co-occurs with a gate
name or a numeric criterion in the same paragraph.

## F. Anti-pattern registry (what we are NOT doing, named)

**AP1. SU2 docs_v7/Theory failure:** eleven governing-equation systems packed
into one mega-page, per-system detail deferred to external references, no
validation anchor per system, reader cannot tell what SU2 actually implemented
differently without hunting. Our avoidance: S1/S2/M2 - one feature per page,
equation+gloss+validation triad, and the SU2 *Turbulence-Models* page pattern
(select-a-model table, "What SU2 does differently from the literature" bullets)
is the positive counter-example we copy.

**AP2. OpenFOAM wiki/user-guide failure:** organization by author and tutorial
collection rather than by reader question; option dumps (`simulationType LES`
dictionary listings) with no consequence table; mesh requirements buried in
prose; no receipt anywhere for claimed accuracy. Our avoidance: S5 routing
tables, M6 tables-with-sources, E1-E4 receipts, M3 object density.

**AP3. Wall-of-text method page (the general failure):** >200-word paragraphs
(boundaries.md 280, uplus-checkerboard 266, cut-cell-wall-pump 238, web-ui 231,
mpi 222), narrated contamination-control history instead of a guard-list table
(engine-cut-mpi-diagnosis perf section), follow-up data dressed as paragraphs
(uplus-checkerboard cross-check section). Our avoidance: P1/P2 caps plus the
triage classifications in INVENTORY.md.

## G. Enforcement

Every rule maps to a check runnable as a script over `find docs -name '*.md'`:
counts (S3, S4, S6, P1, P2, P3), greps (P4, P5a/b, P6, U1, U2, M1), corpus
matching (E1), duplicate-token diffs (E2). Phase 2 ships the checker as a
script under `tools/` invoked by the existing hygiene workflow surface
(no new CI permission needed; repo-hygiene precedent). The rubric is enforced
by script, not taste; taste is only consulted where a rule says "reviewed
hit-by-hit".

---
Working copy location: plans/docs-restyle/RUBRIC.md (gitignored). Tracked twin:
docs/meta/rubric.md - identical content, ships in the phase-3 PR as the durable
standard because plans/ cannot hold tracked files.