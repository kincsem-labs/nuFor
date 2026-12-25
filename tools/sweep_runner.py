#!/usr/bin/env python3
"""batch sweep runner: a manifest-driven case-variant orchestrator.

a supplement to tools/bench.py, not a replacement. bench.py stays the
throughput tool (a mesh sweep over `nufor benchmark`, bench.py:13,20);
this runner sweeps CASE VARIANTS over `nufor run case.toml` and adds the
five things cases/design-loop-seed/10-runner-design.md scopes that
bench.py does not do: a manifest of case variants, per-variant receipts
under the cases/*/receipts/ pattern, failure isolation at case
granularity, a systemd-run wall-time budget, and a per-variant launch
mode. it borrows only bench.py's best-of-N timing idiom (bench.py:14,
17-27) and its CSV-writer idiom (bench.py:35-38).

the manifest schema is the design's verbatim ([sweep] + [[variant]] with
name, case, generator, overrides, launch), plus three optional
[[variant]] keys the design's own receipt chain requires but its schema
does not express. each is logged in the sweep PROVENANCE deviation
section:

  case_overrides  case.toml scalar keys the runner rewrites per variant.
                  the receipt chain needs interval_steps = 1: extract.py
                  reads the per-step snapshots.csv an interval-1 march
                  writes (extract.py docstring; the committed case's own
                  PROVENANCE section 7 documents the same recipe, and its
                  settled field is byte-identical across interval
                  settings, so this is the receipt recipe, not tuning).
  self_check      a committed case directory this variant must re-derive
                  bit-exactly (the sweep's self-check anchor). the design
                  requires the self-check but its schema cannot name it.
  mpi_guarded     true only for a lane the CLI decomposes across ranks.
                  the runner refuses mpirun on a lane without it (the
                  o-grid precedent: an unguarded mpirun runs the full
                  serial march on every rank and races them onto the same
                  output files, mpi_cli_ogrid_guard.rs:4-12).

budget: each march runs as a systemd-run --user transient unit under
nice -19 with RuntimeMaxSec = per_case_cap_s and MemoryMax (the runner
default below). the march is never parented to the sweeping shell (the
recorded mem-guard lesson; the user unit survives the shell, the
combustion-stability record is the repo's own precedent). the total cap
is a pre-launch stop: a variant is not started once the batch window is
spent, and the variants after it are marked BUDGET.

per-variant flow: regenerate the geometry from the committed generator,
splice it (and the generator's domain x1, which tracks the bell exit)
into a per-variant case.toml, march under the unit, then run the case's
OWN extract.py -> thrust.py -> gates.py chain on that variant's receipts
(no new gate code; the copies are byte-identical to the case's, and the
md5 that proves it rides in SOURCES.md5). the self-check variant is
compared against the committed case's receipts field for field.

per-point negative control (20-trade-sweep-design.md): a copy of the
variant's thrust.json perturbed by 0.1% must fail gates.py's bit-exact
re-derivation, then the file is restored byte-exact (md5 verified) and
the gate re-run to confirm the restore returns the variant to its
baseline verdict. the control is the proof the gate bites on that
variant, not a one-time case check.

usage (from the repo root):
    python3 tools/sweep_runner.py <manifest.toml> [--dry-run] [--only NAME]
                                  [--total-cap SECONDS] [--self-test]

--dry-run regenerates every variant case.toml and prints the plan
without marching. exits non-zero if any variant is not PASS (the
regression.sh contract at batch level: one variant's crash, timeout, or
gate failure never ends the batch, but a dirty sweep is not a clean
exit).

--self-test is the failure-isolation receipt: it runs the batch loop
against a synthetic manifest whose variants are (a) a missing binary
(CRASH: the solver could not run and there is no gate verdict, the
regression.sh rule made concrete: one variant never ends the batch),
(b) a launch mode the runner refuses (FAIL), and (c) a variant never
reached because the total cap is zero (BUDGET). it writes a
summary.csv under a scratch out_dir, checks the three statuses, and
prints the receipt; the committed sweep's receipts carry the observed
rows.
"""
from __future__ import annotations

import argparse
import contextlib
import csv
import hashlib
import importlib.util
import io
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
import time
from pathlib import Path

# the closed status vocabulary, 10-runner-design.md's table verbatim.
STATUS_VOCAB = ("PASS", "FAIL", "SKIP", "CRASH", "TIMEOUT", "BUDGET")

# memory headroom for the systemd unit's MemoryMax. the design's budget
# command leaves <cap> open; 4G is the de-risk-validated headroom for the
# legs lane (the march itself is far under it on a 110x60 grid).
DEFAULT_MEMORY_MAX = "4G"

# the openmpi runtime library path this box's nufor binary links against
# (libmpi_mpifh.so.40; the repo's standing convention). the launch
# wrapper exports it so the transient unit does not depend on the
# caller's shell.
OPENMPI_LIB = "/usr/lib64/openmpi/lib"
OPENMPI_BIN = "/usr/lib64/openmpi/bin"

# the nine fields gates.py re-derives bit-exactly (gates.py:379-392). the
# self-check compares exactly these against the committed case's receipt.
THRUST_FIELDS = (
    "chamber_p0_pa",
    "throat_area_m2",
    "exit_area_m2",
    "exit_p_pa",
    "exit_velocity_m_s",
    "mass_flow_exit_kg_s",
    "thrust_n",
    "thrust_coefficient",
    "specific_impulse_s",
)

# the wall-duty fields the self-check compares (the solver's duty row).
DUTY_FIELDS = (
    "steps",
    "heat_mw",
    "conduction_mw",
    "radiation_mw",
    "film_mw",
    "surface_t_k",
    "perimeter_m",
)

# the post scripts the variant runs are copies of the case's own, byte
# for byte. "no new gate code" means these are never edited by the runner.
POST_SCRIPTS = ("extract.py", "thrust.py", "gates.py")

# the receipt files a variant commits, in SOURCES.md5 order.
RECEIPT_FILES = (
    "history.csv",
    "profile.csv",
    "settled.json",
    "thrust.json",
    "STDOUT.txt",
    "gate.txt",
    "control.txt",
    "self-check.txt",
)

# the gate check the negative control must bite (gates.py's check name).
BIT_EXACT_CHECK = "the thrust post re-derives bit-exactly"


def md5_file(path):
    h = hashlib.md5()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def sh_quote(s):
    import shlex

    return shlex.quote(str(s))


def validate_launch(launch, mpi_guarded):
    """the launch-mode contract. returns (ok, detail).

    serial and threads-N are single-process and always allowed.
    mpirun-np-N is allowed only on a lane the CLI decomposes across ranks
    (mpi_guarded); an unguarded mpirun runs the full serial march on every
    rank and races them onto the same output files (the o-grid precedent,
    mpi_cli_ogrid_guard.rs:4-12). the runner refuses that fan-out.
    """
    if launch == "serial":
        return True, "serial"
    m = re.fullmatch(r"threads-(\d+)", launch)
    if m:
        if int(m.group(1)) < 1:
            return False, f"threads-N with N below 1: {launch}"
        return True, f"threads-{m.group(1)} (single process, N threads)"
    m = re.fullmatch(r"mpirun-np-(\d+)", launch)
    if m:
        if not mpi_guarded:
            return False, (
                f"refused: mpirun-np-{m.group(1)} on a lane without a "
                "decomposition guard; set mpi_guarded = true only for a "
                "rank-decomposed lane"
            )
        return True, f"mpirun -np {m.group(1)} (guarded)"
    return False, f"unknown launch mode: {launch}"


def parse_manifest(path):
    """parse and validate the sweep manifest. returns (sweep, variants).

    the [sweep] keys and the [[variant]] keys are the design's verbatim.
    the three optional variant keys (case_overrides, self_check,
    mpi_guarded) are the runner's additions, logged in PROVENANCE.
    """
    import tomllib

    with open(path, "rb") as fh:
        doc = tomllib.load(fh)
    sweep = doc.get("sweep")
    if not isinstance(sweep, dict):
        raise SystemExit(f"{path}: no [sweep] table")
    for key in ("name", "binary", "out_dir", "per_case_cap_s", "total_cap_s"):
        if key not in sweep:
            raise SystemExit(f"{path}: [sweep] missing {key}")
    variants = doc.get("variant", [])
    if not variants:
        raise SystemExit(f"{path}: no [[variant]] entries")
    seen = set()
    for v in variants:
        for key in ("name", "case", "generator", "overrides", "launch"):
            if key not in v:
                raise SystemExit(f"{path}: variant {v.get('name', '?')} missing {key}")
        if v["name"] in seen:
            raise SystemExit(f"{path}: duplicate variant {v['name']}")
        seen.add(v["name"])
        ok, detail = validate_launch(v["launch"], v.get("mpi_guarded", False))
        v["_launch"] = (ok, detail)
    return sweep, variants


def generate_geometry(generator_rel, overrides, repo_root):
    """run the committed geometry generator with the variant's overrides.

    the generator writes meridian.csv and verts.toml beside its own
    __file__, so it is copied to a scratch directory first: the committed
    generator and its committed outputs stay untouched. override keys are
    matched to the generator's module constants by uppercasing (eps ->
    EPS). returns (verts_line, x1), where verts_line is the generator's
    `verts = [...]` line verbatim and x1 is the bell-exit domain extent
    the generator declares (max vertex x; the committed case's x1 is
    exactly this at eps=4.0).
    """
    src = repo_root / generator_rel
    if not src.exists():
        raise SystemExit(f"generator not found: {generator_rel}")
    scratch = Path(tempfile.mkdtemp(prefix="nufor-sweep-gen-"))
    try:
        shutil.copy(src, scratch / src.name)
        spec = importlib.util.spec_from_file_location("nufor_sweep_generator", scratch / src.name)
        if spec is None or spec.loader is None:
            raise SystemExit(f"cannot load generator {generator_rel}")
        mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(mod)
        for key, value in overrides.items():
            if not hasattr(mod, key.upper()):
                raise SystemExit(
                    f"generator {generator_rel} has no constant {key.upper()} "
                    f"for override {key}"
                )
            setattr(mod, key.upper(), value)
        buf = io.StringIO()
        with contextlib.redirect_stdout(buf), contextlib.redirect_stderr(buf):
            mod.main()
        verts_text = (scratch / "verts.toml").read_text()
    finally:
        shutil.rmtree(scratch, ignore_errors=True)
    m = re.search(r"^verts = \[.*\]$", verts_text, re.M)
    if not m:
        raise SystemExit(f"generator {generator_rel} wrote no `verts = [...]` line")
    verts_line = m.group(0)
    import ast

    verts = ast.literal_eval(verts_line[len("verts = "):])
    if not verts:
        raise SystemExit(f"generator {generator_rel} emitted an empty polygon")
    x1 = max(v[0] for v in verts)
    return verts_line, x1


def splice_case(case_text, verts_line, x1, case_overrides):
    """splice the regenerated geometry into the committed case.toml.

    line-based replacement, never a regex over the whole file: the verts
    block is one line in the committed case, and x1 / the override keys
    are single scalar lines. returns the spliced text.
    """
    lines = case_text.splitlines()
    out = []
    n_verts = n_x1 = 0
    pending = {k: val for k, val in case_overrides.items()}
    for line in lines:
        stripped = line.strip()
        if stripped.startswith("verts = ["):
            out.append(verts_line)
            n_verts += 1
            continue
        if stripped.startswith("x1 =") and n_x1 == 0:
            out.append(f"x1 = {x1:.6f}")
            n_x1 += 1
            continue
        replaced = False
        for key, val in list(pending.items()):
            if stripped.startswith(key + " =") or stripped.startswith(key + "="):
                if isinstance(val, bool):
                    rendered = "true" if val else "false"
                else:
                    rendered = str(val)
                indent = line[: len(line) - len(line.lstrip())]
                out.append(f"{indent}{key} = {rendered}")
                del pending[key]
                replaced = True
                break
        if not replaced:
            out.append(line)
    if n_verts != 1:
        raise SystemExit(f"case.toml has {n_verts} verts lines, expected exactly 1")
    if n_x1 != 1:
        raise SystemExit(f"case.toml has {n_x1} x1 lines, expected exactly 1")
    if pending:
        raise SystemExit(f"case_overrides keys not found in case.toml: {sorted(pending)}")
    return "\n".join(out) + "\n"


def march_variant(variant, sweep, repo_root, vdir):
    """march one variant under a systemd-run --user transient unit.

    returns (status, wall_s, detail). status is PASS when the march
    exited 0, CRASH when it exited non-zero, TIMEOUT when the per-case
    cap killed the unit (no exit-code file and elapsed reached the cap),
    or FAIL when the launch itself was refused. the march is never a
    child of this shell: systemd-run --user owns it, nice -19 inside the
    unit, RuntimeMaxSec + MemoryMax as the budget. RuntimeMaxSec kills
    the whole cgroup (verified), so a killed march leaves no child
    behind.
    """
    ok, detail = variant["_launch"]
    if not ok:
        return "FAIL", 0.0, detail
    launch = variant["launch"]
    binary = repo_root / sweep["binary"]
    if not binary.exists():
        # the solver could not run and no gate verdict exists: the closed
        # vocabulary's CRASH rule (solver non-zero, no gate verdict), not
        # a gate FAIL.
        return "CRASH", 0.0, f"binary not found: {sweep['binary']} (build it first)"
    cap = int(sweep["per_case_cap_s"])
    mem = str(sweep.get("memory_max", DEFAULT_MEMORY_MAX))
    unit = f"nufor-sweep-{variant['name']}"
    rc_path = vdir / "receipts" / "march.rc"
    wrapper = vdir / "march.sh"

    cmd = " ".join(sh_quote(a) for a in [str(binary), "run", "case.toml"])
    if launch.startswith("mpirun-np-"):
        body = f"mpirun -np {launch.split('-np-')[1]} {cmd}"
    else:
        body = cmd
    # the wrapper cds into the variant dir so the march writes its
    # products (vtk, wall-duty.csv, restart) beside the variant case.toml,
    # and records the march's exit code for the runner to read.
    wrapper.write_text(
        "#!/bin/sh\n"
        f"export LD_LIBRARY_PATH={OPENMPI_LIB}\n"
        f"export PATH={OPENMPI_BIN}:$PATH\n"
        f"cd {sh_quote(str(vdir))}\n"
        f"nice -n 19 {body} > receipts/STDOUT.txt 2>&1\n"
        "echo $? > receipts/march.rc\n"
    )
    wrapper.chmod(0o755)

    cmd = [
        "systemd-run",
        "--user",
        f"--unit={unit}",
        "--collect",
        "--wait",
        f"--property=RuntimeMaxSec={cap}",
        f"--property=MemoryMax={mem}",
        "--quiet",
        "--",
        str(wrapper),
    ]
    t0 = time.monotonic()
    try:
        proc = subprocess.run(cmd, capture_output=True, text=True, timeout=cap + 60)
        launcher_rc = proc.returncode
        launcher_err = (proc.stderr or "").strip()
    except subprocess.TimeoutExpired:
        return "TIMEOUT", time.monotonic() - t0, "systemd-run --wait exceeded cap+60s"
    wall = time.monotonic() - t0

    if rc_path.exists():
        march_rc = int((rc_path.read_text().strip() or "-1"))
        if march_rc == 0:
            return "PASS", wall, f"unit {unit} exited 0 in {wall:.1f}s"
        return "CRASH", wall, f"march exited {march_rc} in {wall:.1f}s ({launcher_err[:120]})"
    # no exit-code file: the unit was killed before the wrapper could
    # write it. a cap-reached elapsed is the RuntimeMaxSec signature;
    # anything else is a crash (e.g. a MemoryMax kill).
    if wall >= cap * 0.95:
        return "TIMEOUT", wall, f"unit {unit} killed at the {cap}s cap (elapsed {wall:.1f}s)"
    return "CRASH", wall, f"unit {unit} died before writing an exit code ({launcher_err[:120]})"


def run_post_chain(vdir, case_dir):
    """run the case's OWN extract.py -> thrust.py -> gates.py on the
    variant's receipts. the scripts are copied byte-identical from the
    case dir first (no new gate code), the copies' md5 is verified against
    the originals, then the chain runs with the variant dir as its HERE.
    returns (gate_rc, gate_output); gate_rc is None when a post script
    itself failed (extract/thrust), distinct from a gate verdict.
    """
    for script in POST_SCRIPTS:
        src = case_dir / script
        if not src.exists():
            raise SystemExit(f"case {case_dir} has no {script}")
        shutil.copy(src, vdir / script)
        if md5_file(vdir / script) != md5_file(src):
            raise SystemExit(f"post-script copy {script} is not byte-identical to the case's")
    # extract.py takes the run dir + case path; the march wrote its
    # snapshots beside the variant case.toml, so the run dir is vdir.
    r = subprocess.run(
        ["python3", "extract.py", str(vdir), str(vdir / "case.toml")],
        cwd=str(vdir),
        capture_output=True,
        text=True,
    )
    if r.returncode != 0:
        return None, f"extract.py failed rc={r.returncode}: {r.stderr[-400:]}"
    r = subprocess.run(["python3", "thrust.py"], cwd=str(vdir), capture_output=True, text=True)
    if r.returncode != 0:
        return None, f"thrust.py failed rc={r.returncode}: {r.stderr[-400:]}"
    r = subprocess.run(["python3", "gates.py"], cwd=str(vdir), capture_output=True, text=True)
    return r.returncode, (r.stdout + (("\n[stderr]\n" + r.stderr) if r.stderr.strip() else ""))


def negative_control(vdir, baseline_rc):
    """the per-point tampered-receipt control (20-trade-sweep-design.md).

    perturb the variant's thrust.json by 0.1%, run gates.py, require a
    non-zero exit AND that the bit-exact re-derivation check is the one
    that bit, restore the file byte-exact (md5 verified), and re-run
    gates.py to confirm the restore returns the variant to its baseline
    verdict. returns (ok, detail).
    """
    thrust_path = vdir / "receipts" / "thrust.json"
    if not thrust_path.exists():
        return False, "no thrust.json to control"
    original = thrust_path.read_bytes()
    md5_before = hashlib.md5(original).hexdigest()
    record = json.loads(original)
    if "thrust_n" not in record:
        return False, "thrust.json carries no thrust_n to perturb"
    record["thrust_n"] = record["thrust_n"] * 1.001
    thrust_path.write_bytes((json.dumps(record, indent=2) + "\n").encode())
    try:
        r = subprocess.run(["python3", "gates.py"], cwd=str(vdir), capture_output=True, text=True)
        tampered_rc = r.returncode
        tampered_out = r.stdout + r.stderr
    finally:
        thrust_path.write_bytes(original)
    md5_after = md5_file(thrust_path)
    restored = md5_after == md5_before
    r2 = subprocess.run(["python3", "gates.py"], cwd=str(vdir), capture_output=True, text=True)
    restore_rc = r2.returncode
    bite = tampered_rc != 0 and (f"FAIL {BIT_EXACT_CHECK}" in tampered_out)
    restore_ok = restored and restore_rc == baseline_rc
    ok = bite and restore_ok
    detail = (
        f"thrust.json perturbed +0.1%: gates.py exit {tampered_rc}, "
        f"bit-exact check {'BIT' if bite else 'NO-BITE'}; restored md5 "
        f"{md5_after} == {md5_before} ({restored}); post-restore gates.py "
        f"exit {restore_rc} (baseline {baseline_rc})"
    )
    (vdir / "receipts" / "control.txt").write_text(detail + "\n")
    return ok, detail


def read_duty_row(path):
    if not path.exists():
        return None
    with open(path) as fh:
        rows = list(csv.DictReader(fh))
    return rows[0] if rows else None


def self_check(vdir, case_dir):
    """the eps=4.0 self-check: re-derive the committed case bit-exactly.

    compares the variant's thrust.json against the committed case's
    receipts field for field (exact equality on the nine gate fields), the
    wall-duty row field for field, and the rounded headline numbers the
    design names (thrust 11788 N, Cf 1.2419, wall duty 1.008 MW). returns
    (ok, detail_lines).
    """
    lines = []
    ok = True
    v_thrust = json.loads((vdir / "receipts" / "thrust.json").read_text())
    c_thrust = json.loads((case_dir / "receipts" / "thrust.json").read_text())
    for k in THRUST_FIELDS:
        equal = v_thrust.get(k) == c_thrust.get(k)
        ok = ok and equal
        lines.append(f"  {'==' if equal else '!='} {k}: variant {v_thrust.get(k)!r} vs committed {c_thrust.get(k)!r}")
    v_duty = read_duty_row(vdir / "wall-duty.csv")
    c_duty = read_duty_row(case_dir / "wall-duty.csv")
    if v_duty is None or c_duty is None:
        ok = False
        lines.append("  != wall-duty row missing on one side")
    else:
        for k in DUTY_FIELDS:
            equal = v_duty.get(k) == c_duty.get(k)
            ok = ok and equal
            lines.append(f"  {'==' if equal else '!='} duty {k}: variant {v_duty.get(k)!r} vs committed {c_duty.get(k)!r}")
    headline = (
        round(c_thrust["thrust_n"]),
        round(c_thrust["thrust_coefficient"], 4),
        round(float(c_duty["heat_mw"]), 3) if c_duty else None,
    )
    design_anchor = (11788, 1.2419, 1.008)
    anchor_ok = headline == design_anchor
    ok = ok and anchor_ok
    lines.append(
        f"  committed headline {headline} vs the design's named anchor "
        f"{design_anchor}: {'MATCH' if anchor_ok else 'MISMATCH'}"
    )
    return ok, "\n".join(lines)


def write_sources_md5(vdir, repo_root):
    """SOURCES.md5: the md5 of every committed file in the variant, the
    same role engine-integrated-legs/receipts/SOURCES.md5 plays. paths are
    repo-root-relative, matching the committed case's convention.
    """
    entries = []
    candidates = [
        vdir / "case.toml",
        vdir / "wall-duty.csv",
        *[vdir / s for s in POST_SCRIPTS],
        *[vdir / "receipts" / f for f in RECEIPT_FILES],
    ]
    for p in candidates:
        if p.exists():
            entries.append((md5_file(p), p.relative_to(repo_root)))
    out = vdir / "receipts" / "SOURCES.md5"
    with open(out, "w", newline="\n") as fh:
        for digest, rel in entries:
            fh.write(f"{digest}  {rel}\n")
    return out


def run_variant(variant, sweep, repo_root):
    """the per-variant flow, isolated: any exception here is recorded and
    the batch continues (the regression.sh rule at case granularity)."""
    name = variant["name"]
    vdir = repo_root / sweep["out_dir"] / name
    case_dir = repo_root / Path(variant["case"]).parent
    vdir.mkdir(parents=True, exist_ok=True)
    (vdir / "receipts").mkdir(exist_ok=True)

    row = {
        "variant": name,
        "eps": variant["overrides"].get("eps", ""),
        "status": "",
        "wall_s": "",
        "gate_exit": "",
        "thrust_n": "",
        "thrust_coefficient": "",
        "wall_duty_mw": "",
        "fire_step": "",
        "notes": "",
    }
    try:
        # the launch mode's thread count rides the case's [numerics] key.
        overrides = dict(variant.get("case_overrides", {}))
        if variant["launch"].startswith("threads-"):
            overrides["threads"] = int(variant["launch"].split("-")[1])

        # 1. regenerate + splice the geometry.
        verts_line, x1 = generate_geometry(variant["generator"], variant["overrides"], repo_root)
        case_text = (repo_root / variant["case"]).read_text()
        spliced = splice_case(case_text, verts_line, x1, overrides)
        (vdir / "case.toml").write_text(spliced)
        # re-parse the spliced case before launching: an empty-but-valid
        # verts = [] passes a parse but triggers a modulo-by-zero deep in
        # the solver, so the parse alone is not enough.
        import tomllib

        parsed = tomllib.loads(spliced)
        n_verts = len(parsed["body"]["verts"])
        if n_verts == 0:
            row["status"] = "FAIL"
            row["notes"] = "spliced case.toml has an empty verts block"
            return row
        row["notes"] = f"x1={x1:.6f}, {n_verts} verts"

        # 2. march under the systemd-run unit.
        status, wall, detail = march_variant(variant, sweep, repo_root, vdir)
        row["status"] = status
        row["wall_s"] = f"{wall:.1f}"
        row["notes"] += f"; march: {detail}"
        if status != "PASS":
            return row

        # 3. the case's own post chain on this variant's receipts.
        gate_rc, gate_out = run_post_chain(vdir, case_dir)
        if gate_rc is None:
            row["status"] = "CRASH"
            row["notes"] += f"; post chain: {gate_out}"
            return row
        row["gate_exit"] = str(gate_rc)
        (vdir / "receipts" / "gate.txt").write_text(gate_out)
        if gate_rc != 0:
            row["status"] = "FAIL"
            tail = [l for l in gate_out.splitlines() if l.startswith("FAIL")]
            row["notes"] += "; gate: " + ("; ".join(tail[:3]) if tail else "non-zero exit")
        else:
            row["status"] = "PASS"
            thrust = json.loads((vdir / "receipts" / "thrust.json").read_text())
            row["thrust_n"] = f"{thrust['thrust_n']:.1f}"
            row["thrust_coefficient"] = f"{thrust['thrust_coefficient']:.4f}"
            duty = read_duty_row(vdir / "wall-duty.csv")
            if duty:
                row["wall_duty_mw"] = duty["heat_mw"]
            stdout_text = (vdir / "receipts" / "STDOUT.txt").read_text()
            m = re.search(r"march stopped at step (\d+)", stdout_text)
            if m:
                row["fire_step"] = m.group(1)

        # 4. the per-point negative control, whenever a thrust.json exists
        # (a gate-FAIL variant still gets its control: the design requires
        # the control per point, not only per passing point).
        if (vdir / "receipts" / "thrust.json").exists():
            ok, ctrl = negative_control(vdir, int(row["gate_exit"]))
            row["notes"] += f"; control: {ctrl}"
            if not ok and row["status"] == "PASS":
                row["status"] = "FAIL"
                row["notes"] += " (negative control did not bite or restore)"

        # 5. the self-check, when the variant names a committed case.
        if variant.get("self_check"):
            sc_dir = repo_root / variant["self_check"]
            ok, sc = self_check(vdir, sc_dir)
            (vdir / "receipts" / "self-check.txt").write_text(sc + "\n")
            row["notes"] += f"; self-check: {'RE-DERIVED' if ok else 'MISMATCH'}"
            if not ok:
                row["status"] = "FAIL"
                row["notes"] += " (committed point did not re-derive: the sweep is broken)"
    except SystemExit as e:
        row["status"] = "FAIL"
        row["notes"] += f"; runner: {e}"
    except Exception as e:  # failure isolation: one variant never ends the batch
        row["status"] = "CRASH"
        row["notes"] += f"; unexpected: {type(e).__name__}: {e}"
    return row


def write_summary(out_dir, rows):
    """the summary table, reusing bench.py's CSV-writer idiom (bench.py:35-38):
    a header line then one line per row, LF endings."""
    path = out_dir / "summary.csv"
    fields = [
        "variant",
        "eps",
        "status",
        "wall_s",
        "gate_exit",
        "thrust_n",
        "thrust_coefficient",
        "wall_duty_mw",
        "fire_step",
        "notes",
    ]
    with open(path, "w", newline="\n") as fh:
        writer = csv.DictWriter(fh, fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow({k: row.get(k, "") for k in fields})
    return path


def run_batch(sweep, variants, repo_root, total_cap):
    """the batch loop: every variant in order, isolated, under the total cap.

    returns the summary rows. a variant is never started once the batch
    window is spent (BUDGET), and one variant's crash, timeout, or gate
    failure never ends the batch (the regression.sh rule at case
    granularity).
    """
    batch_t0 = time.monotonic()
    rows = []
    for v in variants:
        elapsed = time.monotonic() - batch_t0
        if elapsed >= total_cap:
            rows.append(
                {
                    "variant": v["name"],
                    "eps": v["overrides"].get("eps", ""),
                    "status": "BUDGET",
                    "wall_s": "",
                    "gate_exit": "",
                    "thrust_n": "",
                    "thrust_coefficient": "",
                    "wall_duty_mw": "",
                    "fire_step": "",
                    "notes": f"total cap {total_cap}s hit before this variant (elapsed {elapsed:.1f}s)",
                }
            )
            print(f"  {v['name']}: BUDGET (total cap hit)")
            continue
        row = run_variant(v, sweep, repo_root)
        # SOURCES.md5 after the variant's receipts exist.
        if row["status"] in ("PASS", "FAIL"):
            try:
                write_sources_md5(repo_root / sweep["out_dir"] / v["name"], repo_root)
            except Exception as e:
                row["notes"] += f"; SOURCES.md5: {e}"
        rows.append(row)
        print(f"  {v['name']}: {row['status']} wall={row['wall_s']}s gate={row['gate_exit']} {row['notes'][:110]}")
    return rows


# the synthetic fixture --self-test runs against: a minimal case.toml and
# a minimal geometry generator, both hermetic (a temp dir), so the
# failure-isolation receipt needs no committed case and no binary.
SELFTEST_CASE = """schema_version = 1

[metadata]
name = "selftest-legs"
case_revision = 1

[mesh]
nx = 8
ny = 6
x0 = 0.0
x1 = 0.210769
y0 = 0.0
y1 = 0.1

[body]
type = "polygon"
verts = [[0.000000, 0.099995], [0.210769, 0.041210], [0.210769, 0.100000], [0.000000, 0.100000]]

[numerics]
threads = 4

[time]
max_steps = 1200

[output]
interval_steps = 1200
"""

SELFTEST_GENERATOR = '''#!/usr/bin/env python3
"""a minimal stand-in for the committed Rao generator."""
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

SELFTEST_MANIFEST = """[sweep]
name        = "selftest"
binary      = "missing/nufor"
out_dir     = "out/selftest"
per_case_cap_s = 5
total_cap_s    = 900

[[variant]]
name        = "missing-binary"
case        = "cases/selftest/case.toml"
generator   = "cases/selftest/gen.py"
overrides   = { eps = 4.0 }
launch      = "serial"

[[variant]]
name        = "refused-launch"
case        = "cases/selftest/case.toml"
generator   = "cases/selftest/gen.py"
overrides   = { eps = 4.0 }
launch      = "mpirun-np-2"

[[variant]]
name        = "third-serial"
case        = "cases/selftest/case.toml"
generator   = "cases/selftest/gen.py"
overrides   = { eps = 4.0 }
launch      = "serial"
"""


def self_test():
    """the failure-isolation receipt, no march.

    builds a synthetic fixture in a temp dir and runs the real batch loop
    against it twice, deterministically:

    - total cap zero: every variant is stopped before it starts (BUDGET).
    - cap unlimited: a missing binary (CRASH: the solver could not run
      and no gate verdict exists), a launch mode the runner refuses
      (FAIL: the o-grid guard), and a third variant that also hits the
      missing binary (CRASH). the batch survives all of them: one
      variant's failure never ends the batch.

    returns the process exit code.
    """
    root = Path(tempfile.mkdtemp(prefix="nufor-sweep-selftest-"))
    try:
        (root / "cases" / "selftest").mkdir(parents=True)
        (root / "cases" / "selftest" / "case.toml").write_text(SELFTEST_CASE)
        (root / "cases" / "selftest" / "gen.py").write_text(SELFTEST_GENERATOR)
        manifest = root / "manifest.toml"
        manifest.write_text(SELFTEST_MANIFEST)
        sweep, variants = parse_manifest(manifest)
        print(f"self-test: {len(variants)} synthetic variants, no march")

        ok = True
        # pass 1: the total cap stops the batch before every variant.
        print("pass 1: total cap zero (expect BUDGET x3)")
        rows = run_batch(sweep, variants, root, total_cap=0.0)
        got = {r["variant"]: r["status"] for r in rows}
        want = {v["name"]: "BUDGET" for v in variants}
        if got != want:
            ok = False
            print(f"  FAIL: got {got}, want {want}")
        else:
            print("  PASS: BUDGET x3")

        # pass 2: unlimited cap, the failures must be isolated per variant.
        print("pass 2: cap unlimited (expect CRASH, FAIL, CRASH)")
        rows = run_batch(sweep, variants, root, total_cap=float("inf"))
        got = {r["variant"]: r["status"] for r in rows}
        want = {"missing-binary": "CRASH", "refused-launch": "FAIL", "third-serial": "CRASH"}
        for name, expected in want.items():
            mark = "PASS" if got.get(name) == expected else "FAIL"
            if got.get(name) != expected:
                ok = False
            print(f"  {mark} {name}: {got.get(name)} (expected {expected})")
        summary = write_summary(root / sweep["out_dir"], rows)
        print(f"self-test summary: {summary}")
        print("self-test passed: the batch isolated every failure class" if ok else "self-test FAILED")
        return 0 if ok else 1
    finally:
        shutil.rmtree(root, ignore_errors=True)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("manifest", nargs="?", help="the sweep manifest.toml")
    ap.add_argument("--dry-run", action="store_true", help="regenerate case.toml, print the plan, do not march")
    ap.add_argument("--only", help="run a single variant by name")
    ap.add_argument("--total-cap", type=float, help="override the manifest total_cap_s")
    ap.add_argument(
        "--self-test",
        action="store_true",
        help="run the failure-isolation receipt on a synthetic fixture (no march, no binary needed)",
    )
    args = ap.parse_args(argv)
    if args.self_test:
        return self_test()
    if not args.manifest:
        ap.error("a manifest path is required unless --self-test")

    repo_root = Path(__file__).resolve().parents[1]
    manifest_path = Path(args.manifest)
    if not manifest_path.is_absolute():
        manifest_path = repo_root / manifest_path
    sweep, variants = parse_manifest(manifest_path)
    if args.only:
        variants = [v for v in variants if v["name"] == args.only]
        if not variants:
            raise SystemExit(f"--only {args.only}: no such variant")
    total_cap = float(args.total_cap) if args.total_cap else float(sweep["total_cap_s"])
    out_dir = repo_root / sweep["out_dir"]
    out_dir.mkdir(parents=True, exist_ok=True)
    # the sweep dir carries a copy of the manifest it ran (the design's
    # tree), unless the manifest already lives there.
    manifest_copy = out_dir / "manifest.toml"
    if manifest_path.resolve() != manifest_copy.resolve():
        shutil.copy(manifest_path, manifest_copy)

    print(f"sweep {sweep['name']}: {len(variants)} variants, cap {sweep['per_case_cap_s']}s/case, {total_cap}s total")
    for v in variants:
        ok, detail = v["_launch"]
        flag = "" if ok else "  [LAUNCH REFUSED]"
        print(f"  {v['name']}: eps={v['overrides'].get('eps', '')} launch={v['launch']}{flag}")

    if args.dry_run:
        for v in variants:
            vdir = out_dir / v["name"]
            vdir.mkdir(parents=True, exist_ok=True)
            verts_line, x1 = generate_geometry(v["generator"], v["overrides"], repo_root)
            case_text = (repo_root / v["case"]).read_text()
            spliced = splice_case(case_text, verts_line, x1, v.get("case_overrides", {}))
            (vdir / "case.toml").write_text(spliced)
            print(f"  [dry-run] {v['name']}: wrote {vdir / 'case.toml'} (x1={x1:.6f})")
        print("dry run: no march, no receipts")
        return 0

    rows = run_batch(sweep, variants, repo_root, total_cap)
    summary = write_summary(out_dir, rows)
    print(f"wrote {summary}")
    dirty = [r["variant"] for r in rows if r["status"] != "PASS"]
    if dirty:
        print(f"sweep not clean: {', '.join(dirty)}")
        return 1
    print("sweep clean: every variant PASS")
    return 0


if __name__ == "__main__":
    sys.exit(main())