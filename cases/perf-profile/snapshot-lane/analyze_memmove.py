#!/usr/bin/env python3
"""break down memmove-leaf (and alloc-leaf) samples by nearest solver caller."""
import re, subprocess, collections, sys

REC_RE = re.compile(
    r"^(?P<comm>\S+)\s+(?P<pid>\d+)(?:/(?P<tid>\d+))?\s+"
    r"(?P<ts>[0-9.]+):\s+(?P<period>\d+)\s+(?P<event>\S+):\s*$"
)
FRAME_RE = re.compile(r"^\s+(?:[0-9a-f]+|\s+)\s+(?P<sym>.+?)(?:\s+\((?P<obj>[^)]+)\))?\s*$")

# solver frames that identify the copy's purpose, in priority order
CALLER_RULES = (
    ("snapshot_clone", ("convergence", "snapshot", "state2d::clone", "<conservedstate2d as clone")),
    ("bcast_pack", ("bcast", "nfor_mpi_bcast4")),
    ("gather", ("nfor_mpi_gather", "gatherv")),
    ("march_glue", ("march_euler2d_mpi", "march_viscous2d_mpi", "march_rans2d_mpi",
                    "march_perfect", "slab", "carve")),
    ("apply_solid", ("apply_solid", "body_cache")),
    ("progress", ("progress",)),
    ("stencil", ("euler2d_step", "x_row_fluxes", "y_row_fluxes", "hllc", "tgas1",
                 "nfor_mpi_step", "star_state", "face_states", "riemann")),
)

def classify_chain(chain):
    # chain is leaf-first; find the nearest (innermost) identifiable caller
    for frame in chain:
        low = frame.lower()
        for name, subs in CALLER_RULES:
            if any(s in low for s in subs):
                return name
    return "other"

LEAF_TARGETS = ("memmove", "memset", "malloc", "free", "memcpy")

def main():
    path = sys.argv[1]
    proc = subprocess.Popen(["perf", "script", "-i", path],
                            stdout=subprocess.PIPE, text=True, errors="replace")
    cur = None
    leaf_ns = collections.Counter()
    pair_ns = collections.Counter()   # (leaf_class, caller_class) -> ns
    total_ns = 0
    n = 0
    def flush():
        nonlocal n
        if cur is None or not cur["chain"]:
            return
        n += 1
        leaf = cur["chain"][0].lower()
        lclass = next((t for t in LEAF_TARGETS if t in leaf), None)
        if lclass is None:
            return
        cclass = classify_chain(cur["chain"][1:])
        leaf_ns[lclass] += cur["ns"]
        pair_ns[(lclass, cclass)] += cur["ns"]
    for line in proc.stdout:
        if not line.strip():
            flush(); cur = None; continue
        m = REC_RE.match(line)
        if m:
            flush()
            cur = {"ns": int(m.group("period")), "chain": []}
            continue
        fm = FRAME_RE.match(line)
        if fm and cur is not None:
            cur["chain"].append(re.sub(r"\+0x[0-9a-f]+$", "", fm.group("sym").strip()))
    flush(); proc.wait()
    tot = sum(leaf_ns.values())
    print(f"samples with alloc/copy leaf: {n}, leaf ns total: {tot/1e9:.3f}s")
    print("\n=== leaf class totals ===")
    for k, v in leaf_ns.most_common():
        print(f"{k:10s} {v/1e9:8.3f}s")
    print("\n=== (leaf, nearest-caller) pairs ===")
    for (l, c), v in sorted(pair_ns.items(), key=lambda kv: -kv[1]):
        if v / 1e9 >= 0.05:
            print(f"{l:10s} <- {c:14s} {v/1e9:8.3f}s")

if __name__ == "__main__":
    main()