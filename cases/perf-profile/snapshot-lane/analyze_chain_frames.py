#!/usr/bin/env python3
"""deeper breakdown: (a) sample chains under snapshot/convergence frames,
(b) the measure() read-loop cost (state_change2d self time),
(c) what the bcast memmove chains look like."""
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
    conv_leaf = collections.Counter()     # leaf -> ns for chains w/ convergence frame
    conv_full = collections.Counter()     # full chain tuple -> ns (top ones)
    bcast_memmove_chains = collections.Counter()
    n_conv = n_bcast_mm = 0
    def flush():
        nonlocal n_conv, n_bcast_mm
        if cur is None:
            return
        chain = cur["chain"]
        low = [f.lower() for f in chain]
        has_conv = any("convergence" in f or "snapshot" in f or "state_change" in f
                       or "state2d::" in f for f in low)
        has_bcast = any("bcast" in f for f in low)
        if has_conv:
            n_conv += 1
            leaf = chain[0] if chain else "[empty]"
            conv_leaf[leaf] += cur["ns"]
            conv_full[tuple(chain[:6])] += cur["ns"]
        if has_bcast and chain and "memmove" in chain[0].lower():
            n_bcast_mm += 1
            bcast_memmove_chains[tuple(chain[:5])] += cur["ns"]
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
    print(f"=== chains with a convergence/snapshot/state2d frame: {n_conv} samples ===")
    print("--- leaf breakdown ---")
    for k, v in conv_leaf.most_common(12):
        print(f"{v/1e9:8.3f}s  {k}")
    print("--- top full chains ---")
    for k, v in conv_full.most_common(8):
        print(f"{v/1e9:8.3f}s  {' <- '.join(k)}")
    print(f"\n=== bcast chains with memmove leaf: {n_bcast_mm} samples ===")
    for k, v in bcast_memmove_chains.most_common(6):
        print(f"{v/1e9:8.3f}s  {' <- '.join(k)}")

if __name__ == "__main__":
    main()