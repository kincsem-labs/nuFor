#!/usr/bin/env python3
"""classify perf record samples of an mpi nufor march into phase buckets.

method: per-frame priority walk. each sample's call chain (leaf-first) is
scanned frame by frame; the first frame matching a bucket's substring set
assigns the bucket. chains are often truncated at depth 1-2 (dwarf unwind
loss in -O2 fortran/rust frames), so membership is decided by ANY frame in
the chain, not just the entry anchor.

buckets (priority order):
  halo_comm   : halo_exchange_* / seam_column_check frames (the MPI exchange)
  ghost_ops   : reseed_edge_ghosts / reseed_eqair_res_ghosts / restore_*solids
                (local ghost-column management around the exchange protocol)
  mpi_reduce  : global_max / global_min / allreduce frames (cfl + scheme vote)
  visc_chem   : viscous / sa transport / species / chemistry kernels
                (structurally zero on the euler body probe; measured anyway)
  transport   : per-step chunk machinery: nfor_mpi_gather/bcast, band
                projection (apply_solid_ref/body_cache), residual measure
                (convergence), progress ticks, slab-carve glue
                (march_euler2d_mpi frames)
  stencil     : euler2d_step_rk2 + flux/riemann/eqair-closure work + the
                nfor_mpi_step frame itself (pack/unpack + scheme choice)
  mpi_lib_wait: chains whose only identifiable frames are the MPI runtime's
                own wait/progress machinery (opal_progress, ompi_request_*,
                mca_*, PMPI_Wait, sched_yield under those) with no solver
                caller visible -- truncated comm chains land here honestly
  non_march   : everything else (startup, table ships, vtk/html writes,
                case parse, shutdown) -- sits outside the `wall:` line

usage: classify_perf.py <perf.data> [--json out.json] [--comm nufor]
"""

import argparse
import collections
import json
import re
import subprocess

# ordered (bucket, substrings); first frame matching any substring wins
FRAME_RULES = (
    ("halo_comm", ("halo_exchange", "seam_column_check")),
    ("ghost_ops", ("reseed_edge_ghosts", "reseed_eqair_res_ghosts",
                   "restore_eqair_solids", "restore_solids",
                   "reseed_pg_edge", "restore_pg_solids")),
    ("mpi_reduce", ("global_max", "global_min", "allreduce")),
    ("visc_chem", ("viscous", "sa_transport", "species", "chem", "park5",
                   "mixture_viscosity", "lam_mu")),
    ("transport", ("nfor_mpi_gather", "bcast", "gatherv", "apply_solid",
                   "body_cache", "convergence", "nufor8progress",
                   "progress::", "termination", "march_euler2d_mpi",
                   "march_viscous2d_mpi", "march_rans2d_mpi")),
    ("stencil", ("euler2d_step_rk2", "x_row_fluxes", "y_row_fluxes",
                 "hllc", "star_state", "face_states", "tgas1", "cea_",
                 "eqair", "gamm_and_partials", "riemann", "nfor_mpi_step",
                 "fluxes", "nuforprops")),
    ("mpi_lib_wait", ("opal_progress", "ompi_request", "mca_", "pmpi_wait",
                      "sched_yield", "epoll", "event_base_loop",
                      "ompi_datatype_sndrcv", "non_overlap_accelerator",
                      "ompi_coll_base", "pt2pt", "btl_", "ob1_", "sm_",
                      "cuda_", "vader", "openib")),
)

REC_RE = re.compile(
    r"^(?P<comm>\S+)\s+(?P<pid>\d+)(?:/(?P<tid>\d+))?\s+"
    r"(?P<ts>[0-9.]+):\s+(?P<period>\d+)\s+(?P<event>\S+):\s*$"
)
FRAME_RE = re.compile(
    r"^\s+(?:[0-9a-f]+|\s+)\s+(?P<sym>.+?)(?:\s+\((?P<obj>[^)]+)\))?\s*$"
)


def parse_perf_script(path):
    """yield dicts: comm, pid, period(ns for task-clock), chain of symbols."""
    proc = subprocess.Popen(
        ["perf", "script", "-i", path],
        stdout=subprocess.PIPE, text=True, errors="replace",
    )
    cur = None
    for line in proc.stdout:
        if not line.strip():
            if cur is not None:
                yield cur
                cur = None
            continue
        m = REC_RE.match(line)
        if m:
            if cur is not None:
                yield cur
            cur = {
                "comm": m.group("comm"),
                "pid": int(m.group("pid")),
                "ns": int(m.group("period")),
                "event": m.group("event"),
                "chain": [],
            }
            continue
        if cur is not None:
            fm = FRAME_RE.match(line)
            if fm:
                sym = re.sub(r"\+0x[0-9a-f]+$", "", fm.group("sym").strip())
                cur["chain"].append(sym)
    if cur is not None:
        yield cur
    proc.wait()


SOLVER_BUCKETS = ("halo_comm", "ghost_ops", "mpi_reduce", "visc_chem",
                  "transport", "stencil")


def classify(sample):
    # pass 1: any solver frame anywhere in the chain decides the bucket,
    # scanned leaf-first so the innermost solver frame wins. truncated comm
    # chains (sched_yield/opal_progress leaves with the solver caller lost)
    # fall through to pass 2.
    for frame in sample["chain"]:
        low = frame.lower()
        for bucket, subs in FRAME_RULES:
            if bucket in SOLVER_BUCKETS and any(s in low for s in subs):
                return bucket
    # pass 2: no solver frame visible -> MPI runtime wait/progress machinery
    for frame in sample["chain"]:
        low = frame.lower()
        for bucket, subs in FRAME_RULES:
            if bucket == "mpi_lib_wait" and any(s in low for s in subs):
                return bucket
    return "non_march"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("perf_data")
    ap.add_argument("--json", default=None)
    ap.add_argument("--comm", default=None,
                    help="only count samples from this comm (e.g. nufor)")
    args = ap.parse_args()

    buckets = collections.Counter()
    bucket_ns = collections.Counter()
    comm_ns = collections.Counter()
    pid_ns = collections.Counter()
    pid_bucket = collections.Counter()
    leaf_self = collections.Counter()
    chain_self = collections.Counter()
    n_samples = 0
    n_march = 0
    events = set()

    for s in parse_perf_script(args.perf_data):
        events.add(s["event"])
        comm_ns[s["comm"]] += s["ns"]
        if args.comm and s["comm"] != args.comm:
            continue
        n_samples += 1
        b = classify(s)
        buckets[b] += 1
        bucket_ns[b] += s["ns"]
        pid_ns[s["pid"]] += s["ns"]
        pid_bucket[(s["pid"], b)] += s["ns"]
        if b != "non_march":
            n_march += 1
            leaf = s["chain"][0] if s["chain"] else "[empty]"
            leaf_self[(b, leaf)] += s["ns"]
            top3 = " <- ".join(s["chain"][:4]) if s["chain"] else "[empty]"
            chain_self[(b, top3)] += s["ns"]

    total_ns = sum(bucket_ns.values())
    march_ns = total_ns - bucket_ns["non_march"]
    out = {
        "perf_data": args.perf_data,
        "comm_filter": args.comm,
        "events": sorted(events),
        "samples_counted": n_samples,
        "samples_march": n_march,
        "cpu_ns_march": march_ns,
        "cpu_s_by_comm_all": {k: round(v / 1e9, 3)
                              for k, v in comm_ns.most_common()},
        "cpu_s_by_rank_pid": {str(k): round(v / 1e9, 3)
                              for k, v in sorted(pid_ns.items())},
        "buckets": {},
    }
    for b in sorted(bucket_ns, key=lambda k: -bucket_ns[k]):
        entry = {
            "samples": buckets[b],
            "cpu_s": round(bucket_ns[b] / 1e9, 3),
        }
        if b != "non_march":
            entry["pct_of_march"] = (
                round(100.0 * bucket_ns[b] / march_ns, 2) if march_ns else 0.0
            )
        out["buckets"][b] = entry
    out["per_rank_pct_of_march"] = {
        str(pid): {
            b: round(100.0 * pid_bucket[(pid, b)] /
                     sum(v for (p, bb), v in pid_bucket.items() if p == pid
                         and bb != "non_march"), 1)
            for b in sorted({bb for (p, bb) in pid_bucket if p == pid})
        }
        for pid in sorted(pid_ns)
    }
    out["top_leaf_per_bucket"] = [
        {"bucket": b, "leaf": leaf, "cpu_s": round(ns / 1e9, 3)}
        for (b, leaf), ns in leaf_self.most_common(25)
    ]
    out["top_chains_per_bucket"] = [
        {"bucket": b, "chain": chain, "cpu_s": round(ns / 1e9, 3)}
        for (b, chain), ns in chain_self.most_common(25)
    ]
    text = json.dumps(out, indent=2)
    if args.json:
        with open(args.json, "w") as fh:
            fh.write(text + "\n")
        print(f"wrote {args.json}")
    else:
        print(text)


if __name__ == "__main__":
    main()
