#!/usr/bin/env python3
"""distill an archived sa_uplus_probe march directory into frozen CSVs.

reads <march-dir>/probe.jsonl (the probe's own telemetry bank) and writes
data/<arm>/*.csv next to this script's parent dir (or --outdir/--arm):

- grid_wallnormals.csv    the wall-normal cell centers/heights (j, y_center, dy)
- sim_stations_final.csv  per station at the LAST banked record: solver cf,
                          u_star, band score, alternation, mu_t ratio
- sim_profiles_final.csv  raw wall-normal u columns per station
- sim_cf_series.csv       the per-dump cf tail (t >= 3.0 when present)
- sim_dumps_summary.csv   EVERY dump's per-station line (t, x, cf, u_star,
                          umax/U_inf, f_edge, band score, alternation):
                          the failure-signature record for arms that never
                          reached a settled state

conventions replicate cases/uplus-validation/data (analyze.py family): the
cf is the solver's own two-point wall-derivative route as banked by the
probe; u_plus scores are the probe's canonical alternating_amplitude over
the inner-scaled window. nothing here recomputes physics; this is a
format transplant so the derivation chain has a stable input.

pure stdlib, offline, deterministic: fixed float format, fixed row order,
byte-identical reruns.
"""

import argparse
import csv
import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))
CASE = os.path.dirname(HERE)
DATA = os.path.join(CASE, "data")


def fmt(x):
    return f"{x:.9e}"


def load_records(path):
    recs = []
    with open(path) as f:
        for line in f:
            line = line.strip()
            if line:
                recs.append(json.loads(line))
    return recs


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("march_dir")
    ap.add_argument("--arm", required=True, help="label for this arm's output subdir")
    ap.add_argument("--outdir", default=DATA)
    args = ap.parse_args()
    outdir = os.path.join(args.outdir, args.arm)
    os.makedirs(outdir, exist_ok=True)

    recs = load_records(os.path.join(args.march_dir, "probe.jsonl"))
    station_recs = [r for r in recs if "stations" in r]
    meta_recs = [r for r in recs if "rows" in r]
    if not station_recs:
        raise SystemExit("no station records in probe.jsonl")
    final = station_recs[-1]
    t_final = final["t"]

    # ---- grid wall normals (from a record matching the final t) ----
    rows_meta = None
    for r in reversed(meta_recs):
        if abs(r["t"] - t_final) < 1e-9:
            rows_meta = r["rows"]
            break
    if rows_meta is None:
        rows_meta = meta_recs[-1]["rows"]
    with open(os.path.join(outdir, "grid_wallnormals.csv"), "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["j", "y_center", "dy"])
        for row in rows_meta:
            w.writerow([row["j"], fmt(row["y"]), fmt(row["dy"])])

    # ---- stations at the last banked t ----
    xs = [s["x"] for s in final["stations"]]
    with open(os.path.join(outdir, "sim_stations_final.csv"), "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["x", "t", "cf", "u_star", "u_score_band", "u_alternation", "mu_t_ratio_band"])
        for s in final["stations"]:
            w.writerow(
                [
                    fmt(s["x"]),
                    fmt(t_final),
                    fmt(s["cf"]),
                    fmt(s["u_star"]),
                    fmt(s["u"]["score_band"]),
                    fmt(s["u"]["alternation"]),
                    fmt(s["mu_t_ratio"]["score_band"]),
                ]
            )

    # ---- raw profiles at the last banked t ----
    with open(os.path.join(outdir, "sim_profiles_final.csv"), "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["x", "j", "y", "u"])
        for s in final["stations"]:
            for j, (y, u) in enumerate(zip((r["y"] for r in rows_meta), s["u_raw"])):
                w.writerow([fmt(s["x"]), j, fmt(y), fmt(u)])

    # ---- cf series tail ----
    with open(os.path.join(outdir, "sim_cf_series.csv"), "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["x", "t", "cf"])
        for r in station_recs:
            if r["t"] < 3.0:
                continue
            for s in r["stations"]:
                w.writerow([fmt(s["x"]), fmt(r["t"]), fmt(s["cf"])])

    # ---- every-dump summary (failure signatures live here) ----
    with open(os.path.join(outdir, "sim_dumps_summary.csv"), "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["t", "x", "cf", "u_star", "umax_over_uinf", "f_edge", "band", "alt"])
        for r in station_recs:
            for s in r["stations"]:
                u = s["u_raw"]
                w.writerow(
                    [
                        fmt(r["t"]),
                        fmt(s["x"]),
                        fmt(s["cf"]),
                        fmt(s["u_star"]),
                        fmt(max(u) / 0.2),
                        fmt(u[-1] / 0.2),
                        fmt(s["u"]["score_band"]),
                        fmt(s["u"]["alternation"]),
                    ]
                )

    print(
        f"distilled {len(station_recs)} dumps -> {args.arm}, "
        f"last t={t_final:.6f}, stations x={xs}"
    )


if __name__ == "__main__":
    main()