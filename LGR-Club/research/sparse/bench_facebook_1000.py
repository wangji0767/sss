"""1000-second experiment on the 30 largest Facebook graphs with latest configs."""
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
FB = ROOT.parent / "instance" / "facebook"
SOLVE = HERE / "solve.py"

CONFIGS = [
    ("new_batch", ["build/bin/mkcb"], {"LGR_KDN": "batch"}),
    ("nopower_batch", ["build/bin/mkcb-no-power"], {"LGR_KDN": "batch"}),
    ("sparse_default", [sys.executable, str(SOLVE)], {"LGR_KDN": "batch"}),
    ("sparse_nopower", [sys.executable, str(SOLVE), "--no-power"],
     {"LGR_KDN": "batch"}),
]
HUGE_V = 500000
SEM_HUGE_DIRECT = threading.Semaphore(1)
SEM_HUGE_SPARSE = threading.Semaphore(2)


def read_top30() -> list[tuple[str, int, int]]:
    rows = []
    with (FB / "batch.csv").open(newline="") as handle:
        for row in csv.DictReader(handle):
            rows.append((row["graph"], int(row["V"]), int(row["E"])))
    rows.sort(key=lambda x: (-x[1], -x[2], x[0]))
    return rows[:30]


def wait_for_memory(min_available_mib: int = 12000) -> None:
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
        time.sleep(2)


def run_one(graph: str, vcount: int, ecount: int, k: int, name: str,
            argv: list[str], env_changes: dict[str, str | None],
            budget: float, mem: int, outer: float) -> dict[str, object]:
    env = dict(os.environ)
    for key, value in env_changes.items():
        if value is None:
            env.pop(key, None)
        else:
            env[key] = value
    cmd = [*argv, str(FB / graph), "-k", str(k), "-time", str(budget),
           "-mem", str(mem)]
    if name not in ("sparse_default", "sparse_nopower"):
        cmd.append("-quiet")
    wrapped = ["/usr/bin/time", "-f", "MEASURE %e %M",
               "timeout", str(outer), *cmd]

    def execute():
        started = time.monotonic()
        result = subprocess.run(wrapped, capture_output=True, text=True, env=env)
        return result, time.monotonic() - started

    if vcount > HUGE_V:
        if name in ("new_batch", "nopower_batch"):
            with SEM_HUGE_DIRECT:
                wait_for_memory()
                run, elapsed = execute()
        else:
            with SEM_HUGE_SPARSE:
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
    parser = argparse.ArgumentParser()
    parser.add_argument("--budget", type=float, default=1000.0)
    parser.add_argument("--outer", type=float, default=1080.0)
    parser.add_argument("--mem", type=int, default=30720)
    parser.add_argument("--workers", type=int, default=20)
    parser.add_argument("--resume", type=Path, default=None)
    parser.add_argument("--output", type=Path,
                        default=HERE / "facebook_1000.csv")
    args = parser.parse_args()
    graphs = read_top30()
    tasks = [(g, v, e, k, name, argv, env)
             for g, v, e in graphs for k in (2, 3, 4)
             for name, argv, env in CONFIGS]
    fields = ["graph", "V", "E", "k", "config", "status", "answer", "lb",
              "wall_s", "peak_kib"]
    existing_rows = []
    done_keys = set()
    if args.resume and args.resume.exists():
        with args.resume.open(newline="") as old:
            for row in csv.DictReader(old):
                if str(row.get("status", "")).startswith("error"):
                    continue
                existing_rows.append(row)
                done_keys.add((row["graph"], int(row["k"]), row["config"]))
        tasks = [t for t in tasks if (t[0], t[3], t[4]) not in done_keys]
    print(f"graphs={len(graphs)} total_tasks={len(graphs)*12} "
          f"remaining={len(tasks)} existing={len(existing_rows)} "
          f"budget={args.budget}s outer={args.outer}s mem={args.mem}MiB "
          f"workers={args.workers}", flush=True)
    with args.output.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows(existing_rows)
        handle.flush()
        with ThreadPoolExecutor(max_workers=max(1, args.workers)) as pool:
            futures = {
                pool.submit(run_one, g, v, e, k, name, argv, env,
                            args.budget, args.mem, args.outer):
                    (g, k, name)
                for g, v, e, k, name, argv, env in tasks
            }
            done = 0
            for fut in as_completed(futures):
                row = fut.result()
                done += 1
                writer.writerow(row)
                handle.flush()
                if done % 10 == 0 or done == len(tasks):
                    print(f"[{done}/{len(tasks)}] {row['graph']} k={row['k']} "
                          f"{row['config']} {row['status']} ans={row['answer']} "
                          f"wall={row['wall_s']}s rss={row['peak_kib']}KiB",
                          flush=True)


if __name__ == "__main__":
    main()
