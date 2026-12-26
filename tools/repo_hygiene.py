#!/usr/bin/env python3
"""Repository hygiene gate.

Checks the things that quietly rot a public repo:

1. private local paths must never be tracked. plans/, goals/, the
   local nuFor_README.md and the research scratch dir are working
   material, not product. docs/ and docs-site/ ARE product (the
   published site), so they are required to be tracked.
2. tracked text files must be LF-only, so line-ending drift never
   lands in a clone.
3. tracked markdown files carrying YAML frontmatter must parse.
4. published markdown must meet the prose house rules (rubric P/M),
   enforced by tools/prose_lint.py so the standard bites on every PR
   instead of resting on review taste.

Runs on linux and windows runners. reads only git-tracked files, so
ignored work areas never enter a fresh checkout.
"""

from __future__ import annotations

import subprocess
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import prose_lint  # noqa: E402  (sibling tool, imported for the prose gate)

try:
    import yaml
except ImportError:
    subprocess.run(
        [sys.executable, "-m", "pip", "install", "--quiet", "pyyaml"],
        capture_output=True,
    )
    try:
        import yaml
    except ImportError:
        yaml = None

ROOT = Path(__file__).resolve().parents[1]

FORBIDDEN_TRACKED_PREFIXES = (
    "plans/",
    "goals/",
    "nuFor_README.md",
    "research/scratch/",
)

# a published repo carries only the dot-directories a reader needs.
# every other dot-directory is local working material.
ALLOWED_DOT_DIRECTORIES = (".github",)

REQUIRED_TRACKED = (
    "docs/research/results.md",
    "docs/index.md",
    "docs-site/quartz.config.yaml",
)

BINARY_SUFFIXES = {
    ".png", ".jpg", ".jpeg", ".gif", ".webp", ".pdf", ".zip",
    ".gz", ".tar", ".h5", ".o", ".mod", ".so", ".dll", ".exe",
}
BINARY_NAMES = {"Cargo.lock"}


def tracked_paths(root: Path) -> list[str]:
    """the paths git tracks, newline separated."""
    out = subprocess.run(
        ["git", "-C", str(root), "ls-files"],
        capture_output=True, check=True, text=True,
    )
    return [p for p in out.stdout.split("\n") if p]


def frontmatter_yaml_errors(text: str) -> list[str]:
    """yaml parse errors inside a markdown frontmatter block.

    empty list when there is no frontmatter (first line '---', closing
    '---') or when the block parses cleanly. otherwise one error string
    carrying the parser message; callers attach the filename.
    """
    lines = text.split("\n")
    if not lines or lines[0].strip() != "---":
        return []
    close = None
    for i, line in enumerate(lines[1:], start=1):
        if line.strip() == "---":
            close = i
            break
    if close is None:
        # opened but never closed: no frontmatter contract to honour.
        return []
    if yaml is None:
        # main() records the hard error when pyyaml is unavailable.
        return []
    block = "\n".join(lines[1:close])
    errors: list[str] = []
    try:
        yaml.safe_load(block)
    except yaml.YAMLError as exc:
        errors.append(str(exc))
    return errors


def main() -> int:
    errors: list[str] = []
    tracked = tracked_paths(ROOT)

    for prefix in FORBIDDEN_TRACKED_PREFIXES:
        hits = [p for p in tracked if p == prefix or p.startswith(prefix)]
        if hits:
            errors.append(
                f"private path tracked: {prefix} ({len(hits)} file(s), "
                f"first: {hits[0]})"
            )

    for rel in tracked:
        head = rel.split("/", 1)[0]
        if (
            "/" in rel
            and head.startswith(".")
            and head not in ALLOWED_DOT_DIRECTORIES
        ):
            errors.append(f"local dot-directory tracked: {head}/ ({rel})")

    for rel in REQUIRED_TRACKED:
        if rel not in tracked:
            errors.append(f"required published path not tracked: {rel}")

    for rel in tracked:
        path = ROOT / rel
        if not path.is_file():
            continue
        name = path.name
        if name in BINARY_NAMES or path.suffix in BINARY_SUFFIXES:
            continue
        if b"\r\n" in path.read_bytes():
            errors.append(f"CRLF line endings in {rel}")

    # a research doc shipped 2026-12-17 whose frontmatter carried
    # 'title: Diagnosis: engine-cycle...' -- an unquoted colon that made
    # the yaml unparseable and broke the quartz build AFTER merge. gate
    # that class pre-merge instead: tracked markdown frontmatter must
    # parse. no silent skip; a missing parser fails the gate loudly.
    if yaml is None:
        errors.append(
            "pyyaml unavailable: cannot verify markdown frontmatter "
            "(pip self-install failed)"
        )
    else:
        for rel in tracked:
            if not rel.endswith(".md"):
                continue
            path = ROOT / rel
            if not path.is_file():
                continue
            try:
                text = path.read_text(encoding="utf-8")
            except UnicodeDecodeError:
                continue
            for msg in frontmatter_yaml_errors(text):
                errors.append(f"frontmatter yaml invalid in {rel}: {msg}")

    # prose house rules on published markdown (rubric P/M, enforced by
    # tools/prose_lint.py). docs/meta is exempt: those pages quote the
    # forbidden patterns as the rules themselves.
    prose_targets = [
        ROOT / rel for rel in tracked
        if rel.endswith(".md")
        and (rel == "README.md" or rel.startswith("docs/"))
        and not rel.startswith("docs/meta/")
        and (ROOT / rel).is_file()
    ]
    prose_flagged = 0
    prose_findings = 0
    for rel in prose_targets:
        flagged, findings = prose_lint.lint_file(rel)
        prose_findings += len(findings)
        if flagged:
            prose_flagged += 1
            for f in findings:
                errors.append(
                    f"prose rule {f.rule} in {rel.relative_to(ROOT)}:"
                    f"L{f.line}: {f.snippet}"
                )

    if errors:
        for err in errors:
            print("FAIL", err)
        return 1

    print(f"OK: repo hygiene verified ({len(tracked)} tracked paths, "
          f"prose: {len(prose_targets)} pages clean, {prose_findings} findings)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
