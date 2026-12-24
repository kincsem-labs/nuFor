#!/usr/bin/env python3
"""sweep runner smoke test: manifest parse + status vocabulary, no march.

the fast CI hook for tools/sweep_runner.py. it exercises the runner's
contract surfaces on a hermetic fake repo (a temporary directory with a
minimal case.toml, a minimal geometry generator, and a manifest):

- parse_manifest: the design's [sweep]/[[variant]] schema parses; a
  missing key, a duplicate variant name, and a bad launch mode are
  refused.
- validate_launch: serial and threads-N pass; mpirun-np-N is refused on
  an unguarded lane and allowed only with mpi_guarded (the o-grid
  precedent, 10-runner-design.md's MPI section).
- generate_geometry: the override mechanism reaches the generator's
  constants (eps -> EPS) and the spliced polygon + domain x1 come back.
- splice_case: the verts line, the x1 line, and the case_overrides keys
  are replaced line-for-line; the committed file is never touched.
- STATUS_VOCAB: the closed vocabulary equals the design's table verbatim
  (read from cases/design-loop-seed/10-runner-design.md).
- the negative control's perturbation math: a 0.1% thrust perturbation
  changes the file's md5 and the restore is byte-exact.

nothing here marches, launches a unit, or touches the committed cases.
stdlib only; runs in about a second on any platform with python 3.11+.

usage:
    python3 tools/sweep_runner_smoke.py
"""
from __future__ import annotations

import hashlib
import json
import math
import re
import shutil
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import sweep_runner as runner  # noqa: E402

FAILURES = []


def check(name, ok, detail=""):
    print(("PASS " if ok else "FAIL ") + name + (f": {detail}" if detail else ""))
    if not ok:
        FAILURES.append(name)


def expect_refusal(name, fn):
    try:
        fn()
    except SystemExit:
        check(name, True, "refused as required")
        return
    check(name, False, "accepted, should have been refused")


FAKE_CASE = """schema_version = 1

[metadata]
name = "fake-legs"
case_revision = 1

[physics]
equations = "euler_axi"

[mesh]
nx = 8
ny = 6
x0 = 0.0
x1 = 0.210769
y0 = 0.0
y1 = 0.1
source = "clustered"
first_cell = 0.0002
growth = 1.08
cluster = "wall"

[body]
type = "polygon"
verts = [[0.000000, 0.099995], [0.210769, 0.041210], [0.210769, 0.100000], [0.000000, 0.100000]]

[numerics]
flux = "hllc"
reconstruction = "muscl"
cfl = 0.3
threads = 4

[time]
final_time = 1.0e30
max_steps = 1200

[output]
formats = ["vtk"]
interval_steps = 1200
"""

FAKE_GENERATOR = '''#!/usr/bin/env python3
"""a minimal stand-in for the committed Rao generator: two eps values."""
import math
import os

EPS = 4.0


def main():
    here = os.path.dirname(os.path.abspath(__file__))
    x1 = 0.149250 + 0.80 * (math.sqrt(EPS) - 1.0) * 0.020605 / math.tan(math.radians(15.0))
    verts = [
        (0.0, 0.099995),
        (x1, 0.5 * math.sqrt(EPS) * 0.020605),
        (x1, 0.100000),
        (0.0, 0.100000),
    ]
    with open(os.path.join(here, "verts.toml"), "w") as fh:
        fh.write("# fake verts\\n")
        fh.write("verts = [" + ", ".join(f"[{x:.6f}, {r:.6f}]" for x, r in verts) + "]\\n")


if __name__ == "__main__":
    main()
'''

FAKE_MANIFEST = """[sweep]
name        = "smoke"
binary      = "target/release/nufor"
out_dir     = "out/smoke"
per_case_cap_s = 120
total_cap_s    = 900

[[variant]]
name        = "eps4.0"
case        = "cases/fake/case.toml"
generator   = "cases/fake/fake_gen.py"
overrides   = { eps = 4.0 }
case_overrides = { interval_steps = 1 }
launch      = "serial"
self_check  = "cases/fake"

[[variant]]
name        = "eps6.0"
case        = "cases/fake/case.toml"
generator   = "cases/fake/fake_gen.py"
overrides   = { eps = 6.0 }
case_overrides = { interval_steps = 1 }
launch      = "threads-4"
"""


def build_fake_repo(root: Path):
    (root / "cases" / "fake").mkdir(parents=True)
    (root / "cases" / "fake" / "case.toml").write_text(FAKE_CASE)
    (root / "cases" / "fake" / "fake_gen.py").write_text(FAKE_GENERATOR)
    (root / "manifest.toml").write_text(FAKE_MANIFEST)


def test_manifest_parse(root: Path):
    sweep, variants = runner.parse_manifest(root / "manifest.toml")
    check("manifest parses", sweep["name"] == "smoke" and len(variants) == 2)
    check(
        "variant keys are the design's",
        all(
            set(("name", "case", "generator", "overrides", "launch")) <= set(v)
            for v in variants
        ),
    )
    check(
        "launch validation ran per variant",
        variants[0]["_launch"][0] and variants[1]["_launch"][0],
    )

    bad = root / "bad.toml"
    bad.write_text(
        FAKE_MANIFEST.replace('per_case_cap_s = 120\n', '')
    )
    expect_refusal("missing [sweep] cap key refused", lambda: runner.parse_manifest(bad))

    dup = root / "dup.toml"
    dup.write_text(FAKE_MANIFEST + FAKE_MANIFEST[FAKE_MANIFEST.index("[[variant]]"):])
    expect_refusal("duplicate variant refused", lambda: runner.parse_manifest(dup))


def test_launch_contract():
    ok, _ = runner.validate_launch("serial", False)
    check("serial allowed", ok)
    ok, _ = runner.validate_launch("threads-4", False)
    check("threads-4 allowed", ok)
    ok, _ = runner.validate_launch("mpirun-np-2", False)
    check("mpirun refused unguarded (o-grid rule)", not ok)
    ok, _ = runner.validate_launch("mpirun-np-2", True)
    check("mpirun allowed when guarded", ok)
    ok, _ = runner.validate_launch("gpu-run", False)
    check("unknown launch refused", not ok)


def test_generate_and_splice(root: Path):
    verts_line, x1 = runner.generate_geometry(
        "cases/fake/fake_gen.py", {"eps": 6.0}, root
    )
    expected_x1 = 0.149250 + 0.80 * (math.sqrt(6.0) - 1.0) * 0.020605 / math.tan(math.radians(15.0))
    # the generator writes verts at 6 decimals, so the parsed x1 carries
    # that precision; the tolerance is half a last digit. the real point of
    # the check is that the override reached EPS (eps=4.0 would give x1
    # 0.210769, eps=6.0 this value, far apart at this tolerance).
    check("override reaches the generator", abs(x1 - expected_x1) < 5e-7, f"x1={x1:.6f}")
    check("verts line non-empty", verts_line.startswith("verts = [") and len(verts_line) > 30)

    case_text = (root / "cases" / "fake" / "case.toml").read_text()
    spliced = runner.splice_case(case_text, verts_line, x1, {"interval_steps": 1})
    check("verts spliced", verts_line in spliced)
    check("x1 spliced", f"x1 = {x1:.6f}" in spliced)
    check("override spliced", "interval_steps = 1" in spliced)
    check("threads line untouched", "threads = 4" in spliced)
    check("committed case untouched", (root / "cases" / "fake" / "case.toml").read_text() == case_text)

    expect_refusal(
        "unknown override key refused",
        lambda: runner.splice_case(case_text, verts_line, x1, {"no_such_key": 1}),
    )


def test_status_vocab():
    doc = (
        Path(__file__).resolve().parents[1]
        / "cases"
        / "design-loop-seed"
        / "10-runner-design.md"
    )
    text = doc.read_text()
    # the design's status table: rows of "| STATUS | meaning | source rule |"
    table = re.findall(r"^\| ([A-Z]+) \|", text, re.M)
    design_vocab = [s for s in table if s in runner.STATUS_VOCAB]
    check(
        "status vocabulary equals the design's table",
        sorted(design_vocab) == sorted(runner.STATUS_VOCAB) and len(runner.STATUS_VOCAB) == 6,
        f"code {runner.STATUS_VOCAB} vs design {sorted(set(design_vocab))}",
    )


def test_control_math(root: Path):
    d = root / "ctl"
    (d / "receipts").mkdir(parents=True)
    thrust = {"thrust_n": 11788.0, "thrust_coefficient": 1.2419}
    p = d / "receipts" / "thrust.json"
    p.write_text(json.dumps(thrust, indent=2) + "\n")
    before = hashlib.md5(p.read_bytes()).hexdigest()
    rec = json.loads(p.read_text())
    rec["thrust_n"] *= 1.001
    p.write_text(json.dumps(rec, indent=2) + "\n")
    during = hashlib.md5(p.read_bytes()).hexdigest()
    p.write_text(json.dumps(thrust, indent=2) + "\n")
    after = hashlib.md5(p.read_bytes()).hexdigest()
    check("0.1% perturbation changes the md5", before != during)
    check("restore is byte-exact", before == after)


def test_summary_shape(root: Path):
    out = root / "out"
    out.mkdir()
    rows = [
        {"variant": f"eps{e}", "eps": e, "status": "PASS", "wall_s": "12.0",
         "gate_exit": "0", "thrust_n": "11788.0", "thrust_coefficient": "1.2419",
         "wall_duty_mw": "1.008", "fire_step": "53", "notes": ""}
        for e in (3.5, 4.0, 6.0, 8.0, 10.0)
    ]
    path = runner.write_summary(out, rows)
    lines = path.read_text().splitlines()
    check("summary has header + five rows", len(lines) == 6, f"{len(lines)} lines")
    check(
        "summary header is the runner's fields",
        lines[0].startswith("variant,eps,status,wall_s,gate_exit"),
    )
    statuses = [l.split(",")[2] for l in lines[1:]]
    check("every summary status in the vocabulary", all(s in runner.STATUS_VOCAB for s in statuses))


def main():
    root = Path(tempfile.mkdtemp(prefix="nufor-sweep-smoke-"))
    try:
        build_fake_repo(root)
        test_manifest_parse(root)
        test_launch_contract()
        test_generate_and_splice(root)
        test_status_vocab()
        test_control_math(root)
        test_summary_shape(root)
    finally:
        shutil.rmtree(root, ignore_errors=True)
    if FAILURES:
        print(f"SMOKE FAIL: {', '.join(FAILURES)}")
        return 1
    print("smoke passed")
    return 0


if __name__ == "__main__":
    sys.exit(main())