"""Benchmark the latest solver variants on the 115 Facebook graphs."""
from __future__ import annotations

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
FB = ROOT.parent / "instance" / "facebook"
SOLVE = HERE / "solve.py"

CONFIGS = [
    ("new_batch", ["build/bin/mkcb"], {"LGR_KDN": "batch"}),
    ("nopower_batch", ["build/bin/mkcb-no-power"], {"LGR_KDN": "batch"}),
    ("sparse_default", [sys.executable, str(SOLVE)], {"LGR_KDN": "batch"}),
    ("sparse_nopower", [sys.executable, str(SOLVE), "--no-power"],
     {"LGR_KDN": "batch"}),
]

BUDGET = 20.0
OUTER = 30.0
MEM = 30720
HUGE_V = 500000
SEM_HUGE = threading.Semaphore(2)


def read_graphs() -> list[tuple[str, int, int]]:
    rows = []
    with (FB / "batch.csv").open(newline="") as handle:
        for row in csv.DictReader(handle):
            rows.append((row["graph"], int(row["V"]), int(row["E"])))
    return rows


def wait_for_memory(min_available_mib: int = 10000) -> None:
    while True:
        try:
            with open("/proc/meminfo") as f:
                for line in f:
                    if line.startswith("MemAvailable:"):
                        avail = int(line.split()[1]) // 1024
                        if avail >= min_available_mib:
                            return
                        break
        except OSError:
            return
        time.sleep(1)


def run_one(graph: str, vcount: int, ecount: int, k: int, name: str,
            argv: list[str], env_changes: dict[str, str | None]) -> dict[str, object]:
    env = dict(os.environ)
    for key, value in env_changes.items():
        if value is None:
            env.pop(key, None)
        else:
            env[key] = value
    cmd = [*argv, str(FB / graph), "-k", str(k), "-time", str(BUDGET),
           "-mem", str(MEM)]
    if name not in ("sparse_default", "sparse_nopower"):
        cmd.append("-quiet")
    wrapped = ["/usr/bin/time", "-f", "MEASURE %e %M",
               "timeout", str(OUTER), *cmd]

    def execute():
        started = time.monotonic()
        result = subprocess.run(wrapped, capture_output=True, text=True, env=env)
        return result, time.monotonic() - started

    if vcount > HUGE_V:
        with SEM_HUGE:
            wait_for_memory()
            run, elapsed = execute()
    else:
        wait_for_memory()
        run, elapsed = execute()

    out = run.stdout
    status_m = re.search(r"^OUT:(\w+)$", out, re.M)
    status = status_m.group(1) if status_m else (
        "outer_timeout" if run.returncode == 124 else f"error({run.returncode})")
    ans_m = re.search(r"^ANS:(\d+)$", out, re.M)
    lb_m = re.search(r"^LB:(\d+)$", out, re.M)
    measure = re.search(r"MEASURE ([0-9.]+) (\d+)", run.stderr)
    return {
        "graph": graph, "V": vcount, "E": ecount, "k": k,
        "config": name, "status": status,
        "answer": int(ans_m.group(1)) if ans_m else "",
        "lb": int(lb_m.group(1)) if lb_m else "",
        "wall_s": round(elapsed, 6),
        "peak_kib": int(measure.group(2)) if measure else 0,
    }


def main() -> None:
    graphs = read_graphs()
    tasks = [(g, v, e, k, name, argv, env)
             for g, v, e in graphs for k in (2, 3, 4)
             for name, argv, env in CONFIGS]
    out_path = HERE / "facebook_latest_full.csv"
    fields = ["graph", "V", "E", "k", "config", "status", "answer", "lb",
              "wall_s", "peak_kib"]
    print(f"graphs={len(graphs)} tasks={len(tasks)} budget={BUDGET}s "
          f"worker_threads=20", flush=True)
    with out_path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        handle.flush()
        with ThreadPoolExecutor(max_workers=20) as pool:
            futures = {
                pool.submit(run_one, g, v, e, k, name, argv, env):
                    (g, k, name)
                for g, v, e, k, name, argv, env in tasks
            }
            done = 0
            for fut in as_completed(futures):
                row = fut.result()
                done += 1
                writer.writerow(row)
                handle.flush()
                if done % 50 == 0 or done == len(tasks):
                    print(f"[{done}/{len(tasks)}] {row['graph']} k={row['k']} "
                          f"{row['config']} {row['status']} ans={row['answer']} "
                          f"wall={row['wall_s']}s rss={row['peak_kib']}KiB",
                          flush=True)


if __name__ == "__main__":
    main()
