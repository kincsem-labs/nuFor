#!/usr/bin/env python3
"""measure the spray lane's wall time vs rank count, with field rank-invariance.

the spray lane's scaling question is different from the eqair lanes' (which
tools/bench_mpi.py serves): the spray leg refuses the replicated all-rank
march and falls to the loud rank-0 serial writer, so the question is not
"how fast does it get with more ranks" but "what does a rank count cost, and
is the field rank-invariant". this script measures both: the march `wall:`
line per rank count, and the md5 of the marched vtk field per run, so the
rank-invariance receipt is measured, not assumed.

the idiom matches bench_mpi.py: every rank count including np=1 runs under
mpirun with NFOR_MPI=1 so all rows take the mpi dispatch path; the serial
reference sets neither, so it is the true serial path. 3 repeats, nice -19.
each finished run carries its own external busy-core score (integrated over
a /proc/stat window around the run), so contamination is a property of the
record and post-hoc filtering beats any single gate.

usage:
    tools/bench_spray_mpi.py [--bin target/release/nufor] [--case FILE]
                             [--name TAG] [--ranks 1 2 4 8] [--repeats 3]
                             [--json OUT]
"""
import argparse
import hashlib
import json
import os
import re
import shutil
import statistics
import subprocess
import tempfile
import time
import tomllib

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def default_bin() -> str:
    return os.path.join(REPO, "target", "release", "nufor")


def find_mpirun() -> str:
    for p in (
        "/usr/lib64/openmpi/bin/mpirun",
        "/usr/bin/mpirun",
        "/usr/local/bin/mpirun",
        shutil.which("mpirun") or "",
    ):
        if p and os.path.exists(p):
            return p
    raise SystemExit("mpirun not found on this machine")


def external_busy_cores() -> float:
    """the box's external busy cores over a 0.5s /proc/stat window. the
    host is multi-tenant, so every finished run carries its own score."""
    def snap():
        with open("/proc/stat") as h:
            parts = h.readline().split()[1:]
        vals = [int(x) for x in parts]
        idle = vals[3] + (vals[4] if len(vals) > 4 else 0)
        return idle, sum(vals)

    i0, t0 = snap()
    time.sleep(0.5)
    i1, t1 = snap()
    dt = max(t1 - t0, 1)
    busy = (dt - (i1 - i0)) / dt
    return round(busy * (os.cpu_count() or 1), 2)


def md5(path: str) -> str:
    with open(path, "rb") as h:
        return hashlib.md5(h.read()).hexdigest()


def run(case: str, np_: "int | None", workdir: str, binary: str):
    """run once; return (wall_s, steps, vtk_md5, (busy_before, busy_after)).
    np_=None -> the plain serial path (no launcher, no NFOR_MPI)."""
    if np_ is None:
        cmd = [binary, "run", case]
    else:
        cmd = [
            find_mpirun(), "--allow-run-as-root", "--oversubscribe",
            "-np", str(np_), binary, "run", case,
        ]
    env = dict(os.environ)
    env["PATH"] = "/usr/lib64/openmpi/bin:" + env.get("PATH", "")
    env["LD_LIBRARY_PATH"] = "/usr/lib64/openmpi/lib:" + env.get("LD_LIBRARY_PATH", "")
    if np_ is not None:
        # np=1 under mpirun also takes the mpi path (the bench idiom): the
        # fallback guard sees the launcher and announces.
        env["NFOR_MPI"] = "1"
    env.setdefault("NFOR_VIEWER", "none")
    cmd = ["nice", "-19"] + cmd
    busy_before = external_busy_cores()
    done = subprocess.run(cmd, cwd=workdir, env=env, capture_output=True,
                          text=True, timeout=3600)
    busy_after = external_busy_cores()
    if done.returncode != 0:
        raise SystemExit(f"np={np_} run failed ({done.returncode}):\n{done.stderr[-1500:]}")
    m = re.search(r"^wall:\s+([0-9.]+)s", done.stdout, re.M)
    if not m:
        raise SystemExit(f"np={np_} printed no wall line:\n{done.stdout[-1500:]}")
    s = re.search(r"^steps:\s+(\d+)", done.stdout, re.M)
    steps = int(s.group(1)) if s else -1
    # the runner names the field off the case's metadata.name
    with open(case, "rb") as h:
        meta = tomllib.load(h)["metadata"]["name"]
    vtk = os.path.join(workdir, meta + ".vtk")
    digest = md5(vtk) if os.path.exists(vtk) else None
    return float(m.group(1)), steps, digest, (busy_before, busy_after)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--bin", default=default_bin())
    ap.add_argument("--case", required=True, help="a spray case.toml")
    ap.add_argument("--name", default="spray")
    ap.add_argument("--json", default=None)
    ap.add_argument("--ranks", nargs="+", type=int, default=[1, 2, 4, 8])
    ap.add_argument("--repeats", type=int, default=3)
    args = ap.parse_args()

    binary = os.path.abspath(args.bin)
    if not os.path.exists(binary):
        raise SystemExit(f"no binary at {binary}")
    case = os.path.abspath(args.case)

    work = tempfile.mkdtemp(prefix="nufor-spray-bench-")
    staged = os.path.join(work, os.path.basename(case))
    shutil.copy(case, staged)
    try:
        # the receipt names the case repo-relative when it lives in the
        # repo, so the committed artifact never carries a box-local path.
        try:
            case_ref = os.path.relpath(case, REPO)
        except ValueError:
            case_ref = os.path.basename(case)
        payload = {
            "campaign": f"spray np-scaling ({args.name})",
            "binary": os.path.relpath(binary, REPO) if binary.startswith(REPO) else binary,
            "case": case_ref,
            "method": ("bench_mpi.py idiom: march wall: line only, np=1 also under "
                       "mpirun with NFOR_MPI=1 so every row takes the mpi path; "
                       "the serial reference sets neither (true serial path); "
                       "3 repeats, nice -19; per-run external busy-core score"),
            "ranks": args.ranks,
            "repeats": args.repeats,
        }

        ser_walls, ser_steps, ser_md5s, ser_busy = [], [], [], []
        for _ in range(args.repeats):
            w, s, d, b = run(staged, None, work, binary)
            ser_walls.append(w); ser_steps.append(s); ser_md5s.append(d); ser_busy.append(b)
        ser_best = min(ser_walls)
        payload["serial"] = {
            "external_busy_cores": ser_busy,
            "best_s": round(ser_best, 4),
            "median_s": round(statistics.median(ser_walls), 4),
            "all_s": [round(x, 4) for x in ser_walls],
            "steps": ser_steps[0],
            "vtk_md5": ser_md5s[0],
        }
        print(f"[{args.name}] serial best {ser_best:.3f}s md5 {ser_md5s[0]}")

        payload["rows"] = []
        for np_ in args.ranks:
            walls, steps, md5s, busies = [], [], [], []
            for _ in range(args.repeats):
                w, s, d, b = run(staged, np_, work, binary)
                walls.append(w); steps.append(s); md5s.append(d); busies.append(b)
            best = min(walls)
            speedup = ser_best / best if best else None
            identical = all(d == ser_md5s[0] for d in md5s)
            payload["rows"].append({
                "ranks": np_,
                "external_busy_cores": busies,
                "best_s": round(best, 4),
                "median_s": round(statistics.median(walls), 4),
                "all_s": [round(x, 4) for x in walls],
                "speedup_vs_serial": None if speedup is None else round(speedup, 3),
                "steps": steps[0],
                "vtk_md5": md5s[0],
                "vtk_md5_set": sorted(set(md5s)),
                "field_identical_to_serial": identical,
            })
            print(f"[{args.name}] np={np_}: best {best:.3f}s "
                  f"speedup {speedup:.2f}x field==serial {identical} md5 {md5s[0]}")

        if args.json:
            with open(args.json, "w") as h:
                json.dump(payload, h, indent=2)
                h.write("\n")
            print(f"wrote {args.json}")
    finally:
        shutil.rmtree(work, ignore_errors=True)


if __name__ == "__main__":
    main()
