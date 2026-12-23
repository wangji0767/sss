"""Run the frozen original baseline on the large 139 graphs with default memory limit."""
from __future__ import annotations

import argparse
import csv
import os
import re
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
G139 = ROOT.parent / "instance" / "139" / "realworld_graphs" / "graphs"
FROZEN = ROOT / "build" / "loss" / "bench"
DEFAULT_GRAPHS = [
    "inf/inf-road-usa",
    "soc/soc-orkut",
    "soc/soc-livejournal",
    "col/ca-hollywood-2009",
]


def run_one(graph: str, k: int, budget: float, mem: int, outer: float) -> dict[str, object]:
    env = dict(os.environ)
    for key in ("LGR_KDN", "LOSS_GAP", "LOSS_DEPTH", "LOSS_DOMAIN"):
        env.pop(key, None)
    path = G139 / graph
    cmd = [str(FROZEN), str(path), "-k", str(k), "-time", str(budget),
           "-mem", str(mem), "-quiet"]
    wrapped = ["/usr/bin/time", "-f", "MEASURE %e %M",
               "timeout", str(outer), *cmd]
    started = time.monotonic()
    run = subprocess.run(wrapped, capture_output=True, text=True, env=env)
    elapsed = time.monotonic() - started
    out = run.stdout
    status_m = re.search(r"^OUT:(\w+)$", out, re.M)
    if status_m:
        status = status_m.group(1)
    elif run.returncode == 124:
        status = "outer_timeout"
    else:
        status = f"error({run.returncode})"
    ans_m = re.search(r"^ANS:(\d+)$", out, re.M)
    gv_m = re.search(r"^GV:(\d+)$", out, re.M)
    time_m = re.search(r"^TIME:([0-9.]+)$", out, re.M)
    measure = re.search(r"MEASURE ([0-9.]+) (\d+)", run.stderr)
    return {
        "graph": graph, "k": k, "config": "frozen_loss", "status": status,
        "answer": int(ans_m.group(1)) if ans_m else "",
        "remaining_vertices": int(gv_m.group(1)) if gv_m else "",
        "wall_s": round(elapsed, 6),
        "self_time_s": float(time_m.group(1)) if time_m else "",
        "peak_kib": int(measure.group(2)) if measure else 0,
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--budget", type=float, default=1000.0)
    parser.add_argument("--outer", type=float, default=1080.0)
    parser.add_argument("--mem", type=int, default=30720)
    parser.add_argument("--graphs", nargs="+", default=DEFAULT_GRAPHS)
    parser.add_argument("--ks", type=int, nargs="+", default=[2, 3, 4])
    parser.add_argument("--workers", type=int, default=2)
    parser.add_argument("--resume", type=Path, default=None)
    parser.add_argument("--output", type=Path,
                        default=HERE / "frozen139_long.csv")
    args = parser.parse_args()
    # Interleave graphs across workers to avoid starting multiple heavy
    # same-graph jobs together when memory headroom is limited.
    tasks = [(g, k) for k in args.ks for g in args.graphs]
    fields = ["graph", "k", "config", "status", "answer",
              "remaining_vertices", "wall_s", "self_time_s", "peak_kib"]
    existing_rows = []
    done_keys = set()
    if args.resume and args.resume.exists():
        with args.resume.open(newline="") as old:
            for row in csv.DictReader(old):
                existing_rows.append(row)
                done_keys.add((row["graph"], int(row["k"])))
        tasks = [(g, k) for g, k in tasks if (g, k) not in done_keys]
    print(f"tasks={len(tasks)} existing={len(existing_rows)} "
          f"budget={args.budget}s outer={args.outer}s "
          f"mem={args.mem}MiB workers={args.workers}", flush=True)
    with args.output.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows(existing_rows)
        handle.flush()
        with ThreadPoolExecutor(max_workers=max(1, args.workers)) as pool:
            futures = {
                pool.submit(run_one, graph, k, args.budget, args.mem, args.outer):
                    (graph, k)
                for graph, k in tasks
            }
            done = 0
            for future in as_completed(futures):
                row = future.result()
                done += 1
                writer.writerow(row)
                handle.flush()
                print(f"[{done}/{len(tasks)}] {row['graph']} k={row['k']} "
                      f"{row['status']} ans={row['answer']} "
                      f"rem={row['remaining_vertices']} wall={row['wall_s']}s "
                      f"rss={row['peak_kib']}KiB", flush=True)
    print(f"done csv={args.output}", flush=True)


if __name__ == "__main__":
    main()
