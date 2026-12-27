#!/usr/bin/env python3
"""Prose style linter for the markdown corpus.

Mechanically enforces the technical-prose house rules recorded in
docs/meta/rubric.md (sections P and M). Deterministic, stdlib-only, no
network. Runs per file and reports each finding with a rule name, a line
number, and a short snippet.

Rules and the rubric line each maps to:

  focal_word      over-represented discourse words        (rubric P6)
  em_dash         em-dash characters in prose, U+2014      (rubric P4)
  adverb_opener   sentences opening with a discourse adverb (rubric P6)
  filler          signposting and connective filler        (rubric P6)
  monotone        characterful/emotive wording, rubric P15 (hard)
  tricolon        "X, Y, and Z" rule-of-three cadence      (soft)
  qa_pair         a rhetorical question immediately answered (soft)
  burstiness      near-uniform sentence length             (soft)

A file is FLAGGED when it carries any hard finding (focal_word, em_dash,
adverb_opener, filler, monotone) or more than --soft-max soft findings
(qa_pair, burstiness). The default gate is strict: hard findings must be zero.
Tricolons are ADVISORY: reported, never gating. Rubric P11 allows a
genuine three-item enumeration of concrete nouns and forbids only the
rhetorical praise triad; a mechanical proxy cannot tell the two apart,
and this corpus is overwhelmingly concrete ("momentum shear, heat
conduction, and species diffusion"). Gating on the pattern would fail
clean technical pages, so the report carries tricolons for human review
and the gate does not. The negative-control fixtures in --selftest show
the linter still bites on machine-drafted cadence through the hard
rules.

docs/meta/ is exempt by default: those pages are the house-rule documents
and necessarily quote the forbidden patterns as examples. Pass
--include-meta to scan them anyway.

Usage:
  prose_lint.py [paths ...]      scan the given paths (default: the docs
                                 tree plus README.md, meta/ exempt)
  prose_lint.py --selftest       run the negative-control fixtures and
                                 prove the linter flags the machine-drafted
                                 passage and passes the clean one
  prose_lint.py --json           emit findings as JSON
  prose_lint.py --soft-max N     soft-finding ceiling per file (default 2)

Exit status is 0 when every scanned file is within threshold, 1 otherwise.
"""

from __future__ import annotations

import argparse
import json
import re
import statistics
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]

# --------------------------------------------------------------------------
# rule tables
# --------------------------------------------------------------------------

# (word_regex, guard_regex_or_None). A hit is reported unless the guard
# matches the text immediately after the word, which marks a legitimate
# technical use rather than a discourse filler. Guards are anchored at the
# start of the trailing window.
FOCAL = [
    (r"delv(?:e|es|ing|ed)", None),
    (r"showcas(?:e|es|ing|ed)", None),
    (r"underscor(?:e|es|ing|ed)", None),
    (r"crucial(?:ly)?", None),
    (r"leverag(?:e|es|ing|ed)", None),
    # "robust to <noun>" / "a robust solver" is engineering prose; a bare
    # "robust" praise word is not.
    (r"robust", r"^\s*(?:to|solver|method|scheme|algorithm|formulation|"
                r"stability|mesh|grid|flux|treatment|condition|setup|"
                r"boundary|kernel|coupl)"),
    (r"seamless(?:ly)?", None),
    (r"intricate(?:ly)?", None),
    (r"meticulous(?:ly)?", None),
    (r"boast(?:s|ing|ed)?", None),
    (r"garner(?:s|ed|ing)?", None),
    # "significant digits/figures" is a measurement term, not a tell.
    (r"significant", r"^\s*(?:digits?|figures?|more|less|greater|smaller|"
                     r"higher|lower|reduction|increase|decrease|larger)"),
    (r"notably", None),
    (r"importantly", None),
    (r"comprehensive(?:ly)?", None),
    (r"utiliz(?:e|es|ing|ed)", None),
    (r"facilitat(?:e|es|ing|ed)", None),
    (r"myriad", None),
    (r"plethora", None),
]

# Monotone-register lexicon (rubric P15): characterful, emotional, or
# rhetorical wording that must be replaced with plain factual statements.
# Same (regex, guard) shape as FOCAL. Guards protect legitimate technical
# uses: "bite" in a machining/physics sense, "honest" inside a quoted
# receipt label ("honest settle FAIL" cites a PROVENANCE section title),
# "quiet"/"loud" in an acoustics sense.
MONOTONE = [
    # gate rhetoric: "negative controls that bite", "drive bites"
    (r"bite[sd]?\b", r"^\s*(?:angle|depth|cut|wheel|gear|mill)"),
    (r"bite-proof", None),
    # "honest read", "honest limits", "honest negative": the exemption is a
    # quoted receipt label only ("honest settle FAIL" = PROVENANCE section).
    (r"honest(?:y|ly)?", r"^\s*settle\s+FAIL"),
    # characterful volume words; acoustics senses guarded
    (r"loud(?:ly)?", r"^\s*(?:speaker|source|noise floor)"),
    (r"quiet(?:ly)?", r"^\s*(?:wind tunnel|tunnel|anechoic|facility)"),
    # emphasis adverbs / adjectives
    (r"simply", None),
    (r"crisp(?:ly)?", None),
    (r"trick(?:y|s)?", None),
    (r"niceties?", None),
    (r"elegantly?", None),
    (r"clever(?:ly)?", None),
    # NOTE: "magic" (magic number), "clean" (clean checkout/tree/run),
    # "ship" (shipped), "story" (in history) and "refuse" (bad read
    # refused) all carry legitimate technical senses in this corpus and
    # are deliberately NOT in the lexicon; the rhetorical uses are swept
    # by hand, not gated.
    (r"beauti(?:ful|fully)", None),
    (r"gorgeous(?:ly)?", None),
    (r"stunning(?:ly)?", None),
    (r"wonderful(?:ly)?", None),
    (r"amazing(?:ly)?", None),
    (r"awesome", None),
    (r"delightful(?:ly)?", None),
    (r"painstaking(?:ly)?", None),
    (r"frankly", None),
    (r"obviously", None),
    (r"nasty", None),
    (r"brutal(?:ly)?", None),
    (r"magic(?:ally)?", r"^\s*(?:number|numbers|byte|bytes|word|value|header|"
                       r"signature|constant)"),
]

# Personification of code (rubric P15): "the gate knows", "the lane wants",
# "the mass balance forgot". High precision only: a code-noun subject within
# ~15 characters of an unambiguously mental verb. Verbs like "refuse",
# "see", "agree", "swallow", "like" carry legitimate technical senses in
# this corpus ("bad read refused", "rates still see all 53 species",
# "maze-like states", "the closure assumes local near-equilibrium") and are
# swept manually, not flagged.
_PERSONIFY_SUBJECTS = (
    "nuFor", "solver", "gate", "lane", "kernel", "code", "suite", "test",
    "runner", "march", "page", "register", "linter", "case", "chamber",
    "balance", "closure", "runner", "report", "receipt", "ledger",
)
PERSONIFICATION_RE = re.compile(
    r"\b(?:" + "|".join(_PERSONIFY_SUBJECTS) + r")\b"
    r"(?:'?s)?(?:\s+(?:that|which|itself|it|then|also|itself))?"
    r"[^.\n|]{0,15}?"
    r"\b(knows?|knows|wants?|cares?|thinks?|thought|believes?|complains?|"
    r"remembers?|forgot|forgets?|understands?|realizes?|apologiz\w+|"
    r"loves?|hates?|prefers?)\b",
    re.IGNORECASE,
)

# connective filler and signposting (rubric P6). Plain substrings, matched
# case-insensitively on word boundaries.
FILLER = [
    r"it is worth noting",
    r"worth noting",
    r"note that",
    r"it should be noted",
    r"it is important to",
    r"in order to",
    r"this section covers",
    r"this page describes",
    r"as shown below",
    r"as mentioned",
    r"in this section",
    r"furthermore",
    r"moreover",
    r"in addition",
    r"additionally",
]

# sentences that open with one of these discourse adverbs are a cadence tell
# (rubric P6). The brief's four plus the connective adverbs that double as
# fillers.
ADVERB_OPENERS = (
    "notably",
    "importantly",
    "crucially",
    "interestingly",
    "furthermore",
    "moreover",
    "additionally",
)

EM_DASH = "\u2014"

# burstiness: coefficient of variation of sentence word-length. Machine
# prose is uniform; human technical prose bursts. The statistic is noisy on
# short pages, so require a longer run before it can fire; a 10-sentence
# page at CV 0.43 is legitimate variation, not a tell.
BURST_MIN_SENTENCES = 12
BURST_CV_FLOOR = 0.45

HARD_RULES = ("focal_word", "em_dash", "adverb_opener", "filler", "monotone")
# Tricolons are reported but never counted toward the gate: the pattern
# cannot be told apart from a concrete technical enumeration mechanically,
# and rubric P11 explicitly allows the latter. Advisory output only.
ADVISORY_RULES = ("tricolon",)
SOFT_RULES = ("qa_pair", "burstiness")

# regexes for the structural soft rules
TRICOLON_RE = re.compile(
    r"\b([^,.;:()]{1,40}),\s*([^,.;:()]{1,40}),\s+and\s+([^,.;:()]{1,40})\b"
)
# a question mark followed within two sentences by a declarative answer
QA_RE = re.compile(r"\?")


# --------------------------------------------------------------------------
# text preparation
# --------------------------------------------------------------------------

def strip_non_prose(text: str) -> str:
    """Blank out code, frontmatter, and comments while preserving line count.

    Fenced code blocks become blank lines (same number), inline code becomes
    spaces, HTML comments become spaces. This keeps line numbers stable so a
    finding's line maps back to the source, and keeps equations, table
    plumbing, and code out of the prose statistics.
    """
    lines = text.split("\n")
    out: list[str] = []
    in_fence = False
    in_front = False
    front_done = False
    for i, line in enumerate(lines):
        stripped = line.strip()
        # YAML frontmatter: a leading '---' block opened at line 0.
        if i == 0 and stripped == "---":
            in_front = True
            out.append("")
            continue
        if in_front:
            if stripped == "---":
                in_front = False
                front_done = True
            out.append("")
            continue
        # fenced code block
        if stripped.startswith("```"):
            in_fence = not in_fence
            out.append("")
            continue
        if in_fence:
            out.append("")
            continue
        # HTML comment (may span lines; blank what we see of it)
        line = re.sub(r"<!--.*?-->", " ", line)
        line = re.sub(r"<!--.*", " ", line)
        # inline code spans -> spaces (preserve length/offsets)
        line = re.sub(r"`[^`]*`", lambda m: " " * len(m.group(0)), line)
        out.append(line)
    return "\n".join(out)


def blank_headings_tables(prose: str) -> str:
    """Blank heading lines and table rows, preserving line count.

    Sentence-level rules (adverb openers, tricolons, question-then-answer,
    burstiness) read narrative prose, not navigation. A heading like
    "## New here?" is a section title, not a rhetorical question; a table
    row of data cells is not a sentence. Blanking those lines keeps line
    numbers aligned with the source so findings still map back, and stops
    the structural rules from firing on correct technical markup.
    """
    out: list[str] = []
    for line in prose.split("\n"):
        s = line.lstrip()
        if s.startswith("#") or s.startswith("|"):
            out.append("")
        else:
            out.append(line)
    return "\n".join(out)


def _line_of(offset: int, text: str) -> int:
    """1-based line number for a character offset."""
    return text.count("\n", 0, offset) + 1


def _snippet(text: str, start: int, end: int, width: int = 70) -> str:
    line_start = text.rfind("\n", 0, start) + 1
    line_end = text.find("\n", end)
    if line_end == -1:
        line_end = len(text)
    line = text[line_start:line_end].strip()
    if len(line) > width:
        cut = max(0, min(start - line_start, width - 3))
        line = line[cut:cut + width - 3] + "..."
    return line


# --------------------------------------------------------------------------
# sentence splitting
# --------------------------------------------------------------------------

_SENT_SPLIT = re.compile(r"(?<=[.!?])\s+(?=[A-Z(\u201c])")


def split_sentences(prose: str) -> list[str]:
    """Split prose into sentences, protecting decimals and abbreviations.

    Equations and code are already blanked by strip_non_prose, so the main
    hazard is a decimal point or a known abbreviation swallowing a split.
    """
    prose = re.sub(r"(?<=\d)\.(?=\d)", "\u00b7", prose)  # decimal points
    prose = re.sub(
        r"\b(?:e\.g|i\.e|etc|vs|approx|Eq|Refs?|Sec|Fig|Tab|Dr|Mr|Ms)\.",
        lambda m: m.group(0).replace(".", "\u00b7"),
        prose,
    )
    parts = _SENT_SPLIT.split(prose)
    return [p.strip() for p in parts if p.strip()]


def _word_count(sentence: str) -> int:
    return len(re.findall(r"[A-Za-z0-9][A-Za-z0-9'\-/]*", sentence))


# --------------------------------------------------------------------------
# the linter
# --------------------------------------------------------------------------

class Finding:
    __slots__ = ("rule", "line", "snippet", "hard", "advisory")

    def __init__(self, rule: str, line: int, snippet: str):
        self.rule = rule
        self.line = line
        self.snippet = snippet
        self.hard = rule in HARD_RULES
        self.advisory = rule in ADVISORY_RULES

    def to_dict(self) -> dict:
        return {
            "rule": self.rule,
            "line": self.line,
            "snippet": self.snippet,
            "hard": self.hard,
            "advisory": self.advisory,
        }


def lint_text(text: str, soft_max: int = 2) -> list[Finding]:
    """Lint one markdown string and return its findings."""
    prose = strip_non_prose(text)
    findings: list[Finding] = []

    # --- focal words (with guards) ---
    for pattern, guard in FOCAL:
        for m in re.finditer(r"\b(" + pattern + r")\b", prose, re.IGNORECASE):
            if guard is not None:
                tail = prose[m.end():m.end() + 48]
                if re.search(guard, tail, re.IGNORECASE):
                    continue
            findings.append(
                Finding("focal_word", _line_of(m.start(), prose),
                        _snippet(prose, m.start(), m.end()))
            )

    # --- monotone register (rubric P15) ---
    for pattern, guard in MONOTONE:
        for m in re.finditer(r"\b(" + pattern + r")\b", prose, re.IGNORECASE):
            if guard is not None:
                tail = prose[m.end():m.end() + 48]
                head = prose[max(0, m.start() - 48):m.start()]
                if re.search(guard, tail, re.IGNORECASE) or \
                        re.search(guard, head, re.IGNORECASE):
                    continue
            findings.append(
                Finding("monotone", _line_of(m.start(), prose),
                        _snippet(prose, m.start(), m.end()))
            )
    sp_mono = blank_headings_tables(prose)
    for m in PERSONIFICATION_RE.finditer(sp_mono):
        findings.append(
            Finding("monotone", _line_of(m.start(), sp_mono),
                    _snippet(sp_mono, m.start(), m.end()))
        )

    # --- em dashes ---
    for m in re.finditer(re.escape(EM_DASH), prose):
        findings.append(
            Finding("em_dash", _line_of(m.start(), prose),
                    _snippet(prose, m.start() - 20, m.start() + 20))
        )

    # --- filler phrases ---
    for phrase in FILLER:
        for m in re.finditer(r"\b" + re.escape(phrase) + r"\b", prose,
                             re.IGNORECASE):
            findings.append(
                Finding("filler", _line_of(m.start(), prose),
                        _snippet(prose, m.start(), m.end()))
            )

    # --- sentence-level: adverb openers, tricolons, qa, burstiness ---
    # These read narrative prose. Headings and table rows are blanked first
    # (line count preserved, so finding line numbers still map to the source):
    # "## New here?" is a section title, not a rhetorical question, and a
    # data table is not a sentence.
    sp = blank_headings_tables(prose)
    sentences = split_sentences(sp)
    for sent in sentences:
        first = re.match(r"[\"(\u201c]*([A-Za-z]+)", sent)
        if first and first.group(1).lower() in ADVERB_OPENERS:
            off = sp.find(sent)
            findings.append(
                Finding("adverb_opener", _line_of(max(off, 0), sp),
                        _snippet(sp, max(off, 0), max(off, 0) + len(sent)))
            )

    # tricolons: three comma-separated items joined by "and", in one sentence.
    # A numeric or dimensional enumeration ("1D, 2D, and 3D", "0.5, 1.0, 2.0")
    # is a specification, not a rhetorical rule of three; skip those.
    for sent in sentences:
        for m in TRICOLON_RE.finditer(sent):
            a, b, c = (g.strip() for g in m.groups())
            if len(a) < 2 or len(b) < 2 or len(c) < 2:
                continue
            if any(item[0].isdigit() for item in (a, b, c)):
                continue
            off = sp.find(sent)
            findings.append(
                Finding("tricolon", _line_of(max(off, 0), sp),
                        _snippet(sp, max(off, 0), max(off, 0) + len(sent)))
            )
            break  # one tricolon finding per sentence

    # question-immediately-answered: a '?' followed by a declarative sentence
    for idx, sent in enumerate(sentences):
        if sent.rstrip().endswith("?") and idx + 1 < len(sentences):
            nxt = sentences[idx + 1]
            if nxt and not nxt.rstrip().endswith("?"):
                off = sp.find(sent)
                findings.append(
                    Finding("qa_pair", _line_of(max(off, 0), sp),
                            _snippet(sp, max(off, 0),
                                     max(off, 0) + len(sent)))
                )

    # burstiness: coefficient of variation over substantive sentences
    lengths = [_word_count(s) for s in sentences if _word_count(s) >= 4]
    if len(lengths) >= BURST_MIN_SENTENCES:
        mean = statistics.mean(lengths)
        if mean > 0:
            cv = statistics.pstdev(lengths) / mean
            if cv < BURST_CV_FLOOR:
                findings.append(
                    Finding("burstiness", 1,
                            f"sentence-length CV {cv:.2f} < {BURST_CV_FLOOR} "
                            f"over {len(lengths)} sentences")
                )

    return findings


def is_flagged(findings: list[Finding], soft_max: int = 2) -> bool:
    hard = sum(1 for f in findings if f.hard)
    soft = sum(1 for f in findings if not f.hard and not f.advisory)
    return hard > 0 or soft > soft_max


def lint_file(path: Path, soft_max: int = 2) -> tuple[bool, list[Finding]]:
    """Lint one file. Returns (flagged, findings); flagged=True means the
    file exceeds the threshold. An unreadable file is reported as flagged
    with no findings so a decode error can never pass the gate silently."""
    try:
        text = path.read_text(encoding="utf-8")
    except (UnicodeDecodeError, OSError):
        return True, []
    findings = lint_text(text, soft_max)
    return is_flagged(findings, soft_max), findings


# --------------------------------------------------------------------------
# default scan set
# --------------------------------------------------------------------------

def default_paths() -> list[Path]:
    paths: list[Path] = []
    docs = ROOT / "docs"
    if docs.is_dir():
        for p in sorted(docs.rglob("*.md")):
            rel = p.relative_to(ROOT)
            if rel.parts[:2] == ("docs", "meta"):
                continue  # rule documents quote the forbidden patterns
            paths.append(p)
    readme = ROOT / "README.md"
    if readme.is_file():
        paths.append(readme)
    return paths


# --------------------------------------------------------------------------
# negative-control fixtures (selftest)
# --------------------------------------------------------------------------

# A machine-drafted passage: focal words, em dashes, an adverb opener, a
# tricolon, a question-immediately-answered, filler, and uniform sentence
# length. MUST be flagged.
AI_FIXTURE = """\
## Overview of the solver

The nuFor framework is a robust and comprehensive tool for modern CFD.
It is worth noting that the architecture leverages a modular design.
Notably, the solvers are fast, accurate, and easy to use.

In order to understand the workflow, consider this: what does the pipeline do?
The pipeline executes the simulation. The framework underscores its flexibility
through seamless integration of many components. It facilitates a myriad of
use cases and garners attention from the community — a robust, comprehensive
design. The implementation showcases a robust solver. The design is intricate,
meticulous, and boasts a plethora of features. Furthermore, the documentation
is comprehensive and the results are significant.

This section covers the core ideas. The approach delves into the details.
The implementation showcases a robust solver. It is important to note that
the system is crucial for hypersonic work. The outcome is notable and the
method is importantly sound.
"""

# A clean dense technical passage: equations, a results table, varied sentence
# length, concrete nouns, no discourse fillers. MUST pass.
CLEAN_FIXTURE = """\
## The HLLC flux

The interface flux comes from the HLLC Riemann solver. For a face with left
state $U_L$ and right state $U_R$, the numerical flux is

$$F = F_HLLC(U_L, U_R; n)$$

The solver reconstructs a contact wave between the two star states. Wave
speeds bound the flux so the scheme stays monotone. A van Leer limiter caps
the reconstruction at an extremum.

| case | mach | density ratio | gate |
|---|---|---|---|
| sod | 1.5 | 2.1 | pass |
| lax | 0.8 | 1.4 | pass |

The shock tube admits an exact Riemann solution. The march tracks it. Mass
momentum and energy each conserve to roundoff. The density ratio at the
contact is within 0.3 percent of the analytic value. No limiter is applied
to the pressure floor. The run holds freestream at the outlet.
"""


def selftest() -> int:
    """Prove the linter bites on the machine passage and passes the clean one."""
    ai = lint_text(AI_FIXTURE)
    clean = lint_text(CLEAN_FIXTURE)
    ai_flagged = is_flagged(ai)
    clean_flagged = is_flagged(clean)

    ai_hard = [f for f in ai if f.hard]
    ai_rules = sorted({f.rule for f in ai})
    clean_rules = sorted({f.rule for f in clean})

    print("== negative controls ==")
    print(f"AI-style fixture:    {len(ai)} findings, "
          f"{len(ai_hard)} hard, rules={ai_rules}")
    print(f"clean fixture:       {len(clean)} findings, rules={clean_rules}")

    ok = True
    if not ai_flagged:
        print("FAIL: the machine-drafted fixture was NOT flagged")
        ok = False
    else:
        print("PASS: the machine-drafted fixture is flagged")
    if clean_flagged:
        print("FAIL: the clean technical fixture was flagged:")
        for f in clean:
            print(f"       {f.rule} line {f.line}: {f.snippet}")
        ok = False
    else:
        print("PASS: the clean technical fixture passes")
    # the AI fixture must trip the specific tells the brief names
    for must in ("focal_word", "em_dash", "adverb_opener", "filler",
                 "tricolon", "qa_pair"):
        if must not in ai_rules:
            print(f"WARN: AI fixture did not trip '{must}' "
                  f"(rules seen: {ai_rules})")
    return 0 if ok else 1


# --------------------------------------------------------------------------
# CLI
# --------------------------------------------------------------------------

def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("paths", nargs="*", help="files or directories to scan")
    ap.add_argument("--selftest", action="store_true",
                    help="run the negative-control fixtures")
    ap.add_argument("--json", action="store_true", help="JSON output")
    ap.add_argument("--soft-max", type=int, default=2,
                    help="soft-finding ceiling per file (default 2)")
    ap.add_argument("--include-meta", action="store_true",
                    help="scan docs/meta/ too (exempt by default)")
    args = ap.parse_args(argv)

    if args.selftest:
        return selftest()

    if args.paths:
        targets: list[Path] = []
        for raw in args.paths:
            p = Path(raw)
            if p.is_dir():
                targets.extend(sorted(p.rglob("*.md")))
            elif p.is_file():
                targets.append(p)
    else:
        targets = default_paths()
        if not args.include_meta:
            pass  # default_paths already skips docs/meta

    flagged = 0
    total_findings = 0
    report: list[dict] = []
    for path in targets:
        # Resolve before the ROOT comparison: relative CLI paths (e.g.
        # "docs") fail relative_to() against an absolute ROOT, which would
        # silently defeat the docs/meta exemption below.
        resolved = path.resolve()
        try:
            rel = resolved.relative_to(ROOT)
        except ValueError:
            rel = None
        if not args.include_meta and rel is not None \
                and rel.parts[:2] == ("docs", "meta"):
            continue  # rule documents quote the forbidden patterns
        ok, findings = lint_file(path, args.soft_max)
        total_findings += len(findings)
        rel = resolved.relative_to(ROOT) if resolved.is_relative_to(ROOT) else path
        if ok:
            flagged += 1
        report.append({
            "path": str(rel),
            "flagged": ok,
            "findings": [f.to_dict() for f in findings],
        })

    if args.json:
        print(json.dumps({
            "flagged_files": flagged,
            "total_findings": total_findings,
            "files": report,
        }, indent=2))
    else:
        for entry in report:
            if not entry["findings"]:
                continue
            mark = "FLAG" if entry["flagged"] else "ok  "
            print(f"[{mark}] {entry['path']}")
            for f in entry["findings"]:
                tag = "hard" if f["hard"] else "soft"
                print(f"    {tag:4s} {f['rule']:13s} L{f['line']:4d}  "
                      f"{f['snippet']}")
        print(f"\nscanned {len(report)} file(s): {flagged} flagged, "
              f"{total_findings} finding(s)")

    return 1 if flagged else 0


if __name__ == "__main__":
    sys.exit(main())