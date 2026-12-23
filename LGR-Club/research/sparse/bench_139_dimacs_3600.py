"""Latest algorithm (sparse + mkcb-no-power) on all 139 + DIMACS graphs.

Budget: 3600s per task, 12 GiB per solver child, 30 worker threads.
Supports resume via --resume CSV.
"""
from __future__ import annotations

import argparse
import csv
import os
import re
import subprocess
import sys
import threading
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
SOLVE = HERE / "solve.py"
G139 = ROOT.parent / "instance" / "139" / "realworld_graphs" / "graphs"
DIMACS = ROOT.parent / "instance" / "DIMACS"

BUDGET = 3600.0
OUTER = 3720.0
MEM_MB = 12288  # 12 GiB
WORKERS = 30

SEM_LARGE = threading.Semaphore(2)   # >100 MiB files
SEM_MEDIUM = threading.Semaphore(2)  # 20-100 MiB files


def collect_graphs() -> list[tuple[str, Path, int]]:
    graphs: list[tuple[str, Path, int]] = []
    for p in G139.rglob("*"):
        if p.is_file():
            try:
                size = p.stat().st_size
            except OSError:
                continue
            graphs.append((f"139/{p.relative_to(G139).as_posix()}", p, size))
    for p in sorted(DIMACS.glob("*.txt")):
        if p.is_file():
            graphs.append((f"DIMACS/{p.name}", p, p.stat().st_size))
    graphs.sort(key=lambda x: (-x[2], x[0]))
    return graphs


def wait_for_memory(min_available_mib: int = 10000) -> None:
    while True:
        try:
            with open("/proc/meminfo") as f:
                for line in f:
                    if line.startswith("MemAvailable:"):
                        if int(line.split()[1]) // 1024 >= min_available_mib:
                            return
                        break
        except OSError:
            return
        time.sleep(2)


def run_one(label: str, path: Path, size: int, k: int,
            budget: float, outer: float, mem: int) -> dict[str, object]:
    env = dict(os.environ)
    env["LGR_KDN"] = "batch"
    cmd = [sys.executable, str(SOLVE), str(path), "-k", str(k),
           "-time", str(budget), "-mem", str(mem), "--no-power"]
    wrapped = ["/usr/bin/time", "-f", "MEASURE %e %M",
               "timeout", str(outer), *cmd]

    def execute():
        started = time.monotonic()
        result = subprocess.run(wrapped, capture_output=True, text=True, env=env)
        return result, time.monotonic() - started

    size_mib = size / (1024 * 1024)
    wait_for_memory(14000)
    run, elapsed = execute()

    out = run.stdout
    status_m = re.search(r"^OUT:(\w+)$", out, re.M)
    status = status_m.group(1) if status_m else (
        "outer_timeout" if run.returncode == 124 else f"error({run.returncode})")
    ans_m = re.search(r"^ANS:(\d+)$", out, re.M)
    lb_m = re.search(r"^LB:(\d+)$", out, re.M)
    measure = re.search(r"MEASURE ([0-9.]+) (\d+)", run.stderr)
    return {
        "graph": label,
        "size_mib": round(size_mib, 3),
        "k": k,
        "config": "sparse_nopower",
        "status": status,
        "answer": int(ans_m.group(1)) if ans_m else "",
        "lb": int(lb_m.group(1)) if lb_m else "",
        "wall_s": round(elapsed, 6),
        "peak_kib": int(measure.group(2)) if measure else 0,
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--budget", type=float, default=BUDGET)
    parser.add_argument("--outer", type=float, default=OUTER)
    parser.add_argument("--mem", type=int, default=MEM_MB)
    parser.add_argument("--workers", type=int, default=WORKERS)
    parser.add_argument("--ks", type=int, nargs="+", default=[2, 3, 4])
    parser.add_argument("--resume", type=Path, default=None)
    parser.add_argument("--output", type=Path,
                        default=HERE / "all_139_dimacs_3600.csv")
    args = parser.parse_args()

    graphs = collect_graphs()
    tasks = [(label, path, size, k)
             for label, path, size in graphs for k in args.ks]
    fields = ["graph", "size_mib", "k", "config", "status", "answer", "lb",
              "wall_s", "peak_kib"]
    existing_rows = []
    done_keys = set()
    if args.resume and args.resume.exists():
        with args.resume.open(newline="") as old:
            for row in csv.DictReader(old):
                existing_rows.append(row)
                done_keys.add((row["graph"], int(row["k"])))
        tasks = [t for t in tasks if (t[0], t[3]) not in done_keys]

    print(f"graphs={len(graphs)} total_tasks={len(graphs)*len(args.ks)} "
          f"remaining={len(tasks)} existing={len(existing_rows)} "
          f"budget={args.budget}s outer={args.outer}s mem={args.mem}MiB "
          f"workers={args.workers} config=sparse_nopower", flush=True)
    with args.output.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows(existing_rows)
        handle.flush()
        with ThreadPoolExecutor(max_workers=max(1, args.workers)) as pool:
            futures = {
                pool.submit(run_one, label, path, size, k, args.budget,
                            args.outer, args.mem): (label, k)
                for label, path, size, k in tasks
            }
            done = 0
            for fut in as_completed(futures):
                row = fut.result()
                done += 1
                writer.writerow(row)
                handle.flush()
                if done % 10 == 0 or done == len(tasks):
                    print(f"[{done}/{len(tasks)}] {row['graph']} k={row['k']} "
                          f"{row['status']} ans={row['answer']} lb={row['lb']} "
                          f"wall={row['wall_s']}s rss={row['peak_kib']}KiB",
                          flush=True)


if __name__ == "__main__":
    main()
