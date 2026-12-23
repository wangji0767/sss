"""Long-budget comparison of latest default vs no-power sparse pipeline on 139 large graphs."""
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
GRAPHS_BASE = ROOT.parent / "instance" / "139" / "realworld_graphs" / "graphs"
SOLVE = HERE / "solve.py"
DEFAULT_GRAPHS = [
    "inf/inf-road-usa",
    "soc/soc-orkut",
    "soc/soc-livejournal",
    "col/ca-hollywood-2009",
]


def parse_sparse(line: str) -> dict[str, float | int]:
    body = line.removeprefix("SPARSE:")
    out: dict[str, float | int] = {}
    for item in body.split(","):
        if "=" not in item:
            continue
        key, value = item.split("=", 1)
        try:
            out[key] = int(value)
        except ValueError:
            out[key] = float(value)
    return out


def trial(graph: str, k: int, method: str, budget: float, mem: int,
          outer: float) -> dict[str, object]:
    graph_path = GRAPHS_BASE / graph
    cmd = [
        sys.executable, str(SOLVE), str(graph_path),
        "-k", str(k), "-time", str(budget), "-mem", str(mem),
        "--mode", "4",
    ]
    if method == "no-power":
        cmd.append("--no-power")
    wrapped = [
        "/usr/bin/time", "-f", "MEASURE %e %M",
        "timeout", str(outer), *cmd,
    ]
    started = time.monotonic()
    run = subprocess.run(wrapped, capture_output=True, text=True)
    elapsed = time.monotonic() - started

    out = run.stdout
    measure = re.search(r"MEASURE ([0-9.]+) (\d+)", run.stderr)
    peak_kib = int(measure.group(2)) if measure else 0
    status_match = re.search(r"^OUT:(\w+)$", out, re.M)
    if status_match:
        status = status_match.group(1)
    elif run.returncode == 124:
        status = "outer_timeout"
    else:
        status = f"error({run.returncode})"
    answer_match = re.search(r"^ANS:(\d+)$", out, re.M)
    lb_match = re.search(r"^LB:(\d+)$", out, re.M)
    time_match = re.search(r"^TIME:([0-9.]+)$", out, re.M)
    sparse_line = next((line for line in out.splitlines()
                        if line.startswith("SPARSE:")), "")
    stats = parse_sparse(sparse_line) if sparse_line else {}
    return {
        "graph": graph,
        "k": k,
        "method": method,
        "status": status,
        "answer": int(answer_match.group(1)) if answer_match else "",
        "lb": int(lb_match.group(1)) if lb_match else stats.get("lb", ""),
        "wall_s": round(elapsed, 6),
        "self_time_s": float(time_match.group(1)) if time_match else "",
        "peak_kib": peak_kib,
        "pre_peak_kib": stats.get("peak_kib", ""),
        "io_s": stats.get("io", ""),
        "pre_s": stats.get("pre", ""),
        "n": stats.get("n", ""),
        "m": stats.get("m", ""),
        "remaining": stats.get("remaining", ""),
        "edges": stats.get("edges", ""),
        "block_drop": stats.get("block_drop", ""),
        "bfs_drop": stats.get("bfs_drop", ""),
        "local_drop": stats.get("local_drop", ""),
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--budget", type=float, default=1000.0)
    parser.add_argument("--outer", type=float, default=1080.0)
    parser.add_argument("--mem", type=int, default=4096)
    parser.add_argument("--workers", type=int, default=10)
    parser.add_argument("--ks", type=int, nargs="+", default=[2, 3, 4])
    parser.add_argument("--graphs", nargs="+", default=DEFAULT_GRAPHS)
    parser.add_argument("--pairs", nargs="+", default=None,
                        help="restrict to graph:k pairs, e.g. soc/soc-orkut:3")
    parser.add_argument("--output", type=Path,
                        default=HERE / "large139_long.csv")
    args = parser.parse_args()

    if args.pairs:
        pairs = [(item.rsplit(":", 1)[0], int(item.rsplit(":", 1)[1]))
                 for item in args.pairs]
    else:
        pairs = [(g, k) for g in args.graphs for k in args.ks]
    tasks = [(g, k, m) for g, k in pairs for m in ("default", "no-power")]
    fields = [
        "graph", "k", "method", "status", "answer", "lb", "wall_s",
        "self_time_s", "peak_kib", "pre_peak_kib", "io_s", "pre_s",
        "n", "m", "remaining", "edges", "block_drop", "bfs_drop",
        "local_drop",
    ]
    print(f"tasks={len(tasks)} budget={args.budget}s outer={args.outer}s "
          f"mem={args.mem}MiB workers={args.workers}", flush=True)
    accepted = {}
    mismatches = 0
    with args.output.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        handle.flush()
        with ThreadPoolExecutor(max_workers=max(1, args.workers)) as pool:
            futures = {pool.submit(trial, g, k, m, args.budget, args.mem,
                                   args.outer): (g, k, m)
                       for g, k, m in tasks}
            done = 0
            for future in as_completed(futures):
                row = future.result()
                done += 1
                writer.writerow(row)
                handle.flush()
                key = (row["graph"], row["k"])
                if row["status"] == "accept" and row["answer"] != "":
                    val = int(row["answer"])
                    if key in accepted and accepted[key] != val:
                        mismatches += 1
                    accepted[key] = val
                print(f"[{done}/{len(tasks)}] {row['graph']} k={row['k']} "
                      f"{row['method']} {row['status']} ans={row['answer']} "
                      f"lb={row['lb']} wall={row['wall_s']}s "
                      f"rss={row['peak_kib']}KiB pre_rss={row['pre_peak_kib']} "
                      f"rem={row['remaining']}", flush=True)
    print(f"done mismatches={mismatches} csv={args.output}", flush=True)


if __name__ == "__main__":
    main()
