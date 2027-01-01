#!/usr/bin/env python3
"""isolate the snapshot-clone + measure family from a perf profile by chain.
reports: snapshot-clone memmove/alloc, state_change2d (measure), and the
total convergence-family CPU. this is the exact surface the change touches,
so it is far less host-noise-sensitive than whole-bucket totals."""
import re, subprocess, collections, sys

REC_RE = re.compile(
    r"^(?P<comm>\S+)\s+(?P<pid>\d+)(?:/(?P<tid>\d+))?\s+"
    r"(?P<ts>[0-9.]+):\s+(?P<period>\d+)\s+(?P<event>\S+):\s*$"
)
FRAME_RE = re.compile(r"^\s+(?:[0-9a-f]+|\s+)\s+(?P<sym>.+?)(?:\s+\((?P<obj>[^)]+)\))?\s*$")

def main():
    path = sys.argv[1]
    proc = subprocess.Popen(["perf", "script", "-i", path],
                            stdout=subprocess.PIPE, text=True, errors="replace")
    cur = None
    clone_ns = 0      # snapshot clone: memmove/malloc under a convergence/snapshot frame
    measure_ns = 0    # state_change2d self (the measure read)
    conv_total_ns = 0 # any chain with a convergence/snapshot/state_change frame
    n_conv = 0
    def flush():
        nonlocal clone_ns, measure_ns, conv_total_ns, n_conv
        if cur is None:
            return
        chain = cur["chain"]
        low = [f.lower() for f in chain]
        has_conv = any(("convergence" in f or "snapshot" in f or "state_change" in f
                        or "state2d::" in f) for f in low)
        if has_conv:
            n_conv += 1
            conv_total_ns += cur["ns"]
            leaf = chain[0].lower() if chain else ""
            # clone family: the snapshot frame is present and the leaf is a copy/alloc
            if any("snapshot" in f or "convergence" in f for f in low) and (
                    "memmove" in leaf or "memcpy" in leaf or "malloc" in leaf
                    or "free" in leaf or "_int_" in leaf):
                clone_ns += cur["ns"]
            # measure family: state_change2d is the leaf (the read loop)
            if "state_change2d" in leaf:
                measure_ns += cur["ns"]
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
    print(f"samples: convergence-family={n_conv}")
    print(f"  snapshot-clone (copy/alloc under snapshot frame): {clone_ns/1e9:.3f}s")
    print(f"  measure read (state_change2d leaf):               {measure_ns/1e9:.3f}s")
    print(f"  convergence family total (any frame):             {conv_total_ns/1e9:.3f}s")

if __name__ == "__main__":
    main()