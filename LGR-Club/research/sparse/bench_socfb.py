"""Test the socfb graph family: original frozen baseline vs latest algorithms."""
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
FB = ROOT.parent / "instance" / "139" / "realworld_graphs" / "graphs" / "fb"
SOLVE = HERE / "solve.py"

MODERATE = [
    "socfb-MIT", "socfb-CMU", "socfb-Duke14", "socfb-Stanford3",
    "socfb-UCSB37", "socfb-UConn", "socfb-UCLA", "socfb-Berkeley13",
    "socfb-Wisconsin87", "socfb-Indiana", "socfb-UIllinois", "socfb-UF",
    "socfb-Texas84", "socfb-Penn94", "socfb-OR",
]
HUGE = ["socfb-B-anon", "socfb-A-anon", "socfb-uci-uni"]

CONFIGS = [
    ("frozen_loss", ["build/loss/bench"], {"LGR_KDN": None, "LOSS_GAP": None,
                                           "LOSS_DEPTH": None, "LOSS_DOMAIN": None}),
    ("new_batch", ["build/bin/mkcb"], {"LGR_KDN": "batch"}),
    ("nopower_batch", ["build/bin/mkcb-no-power"], {"LGR_KDN": "batch"}),
    ("sparse_default", [sys.executable, str(SOLVE)], {"LGR_KDN": "batch"}),
    ("sparse_nopower", [sys.executable, str(SOLVE), "--no-power"],
     {"LGR_KDN": "batch"}),
]

# Memory guards: 20 worker threads maximum, but old baseline / huge graphs
# have lower concurrent-process limits to keep total RSS bounded.
SEM_FROZEN_MODERATE = threading.Semaphore(2)
SEM_FROZEN_MOD_HIGH = threading.Semaphore(1)
SEM_FROZEN_HUGE = threading.Semaphore(1)
SEM_HUGE = threading.Semaphore(2)


def wait_for_memory(min_available_mib: int = 10000) -> None:
    while True:
        try:
            info = {}
            with open('/proc/meminfo') as f:
                for line in f:
                    key, value = line.split(':', 1)
                    if key == 'MemAvailable':
                        info[key] = int(value.split()[0]) // 1024
                        break
            if info.get('MemAvailable', min_available_mib) >= min_available_mib:
                return
        except OSError:
            return
        time.sleep(2)


def run_one(graph: str, k: int, name: str, argv: list[str],
            env_changes: dict[str, str | None], budget: float, mem: int,
            outer: float, huge: bool) -> dict[str, object]:
    env = dict(os.environ)
    for key, value in env_changes.items():
        if value is None:
            env.pop(key, None)
        else:
            env[key] = value
    path = FB / graph
    cmd = [*argv, str(path), "-k", str(k), "-time", str(budget),
           "-mem", str(mem)]
    if name not in ("sparse_default", "sparse_nopower"):
        cmd.append("-quiet")
    wrapped = ["/usr/bin/time", "-f", "MEASURE %e %M",
               "timeout", str(outer), *cmd]
    def execute():
        started = time.monotonic()
        result = subprocess.run(wrapped, capture_output=True, text=True, env=env)
        return result, time.monotonic() - started
    if huge:
        if name == "frozen_loss":
            with SEM_FROZEN_HUGE:
                wait_for_memory()
                run, elapsed = execute()
        else:
            with SEM_HUGE:
                wait_for_memory()
                run, elapsed = execute()
    elif name == "frozen_loss":
        sem = SEM_FROZEN_MOD_HIGH if k >= 3 else SEM_FROZEN_MODERATE
        with sem:
            wait_for_memory()
            run, elapsed = execute()
    else:
        wait_for_memory()
        run, elapsed = execute()
    out = run.stdout
    status_m = re.search(r"^OUT:(\w+)$", out, re.M)
    if status_m:
        status = status_m.group(1)
    elif run.returncode == 124:
        status = "outer_timeout"
    else:
        status = f"error({run.returncode})"
    ans_m = re.search(r"^ANS:(\d+)$", out, re.M)
    lb_m = re.search(r"^LB:(\d+)$", out, re.M)
    measure = re.search(r"MEASURE ([0-9.]+) (\d+)", run.stderr)
    return {
        "graph": graph, "k": k, "config": name, "status": status,
        "answer": int(ans_m.group(1)) if ans_m else "",
        "lb": int(lb_m.group(1)) if lb_m else "",
        "wall_s": round(elapsed, 6),
        "peak_kib": int(measure.group(2)) if measure else 0,
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--budget", type=float, default=20.0)
    parser.add_argument("--outer", type=float, default=30.0)
    parser.add_argument("--mem", type=int, default=30720)
    parser.add_argument("--workers", type=int, default=20)
    parser.add_argument("--ks", type=int, nargs="+", default=[2, 3, 4])
    parser.add_argument("--resume", type=Path, default=None)
    parser.add_argument("--output", type=Path,
                        default=HERE / "socfb_compare.csv")
    args = parser.parse_args()
    fields = ["graph", "k", "config", "status", "answer", "lb",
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

    def make_tasks(graphs: list[str]):
        return [(g, k, name, argv, env, g in HUGE)
                for g in graphs for k in args.ks
                for name, argv, env in CONFIGS]

    all_tasks = make_tasks(MODERATE + HUGE)
    if done_keys:
        all_tasks = [t for t in all_tasks
                     if (t[0], t[1], t[2]) not in done_keys]
    print(f"graphs={len(MODERATE)+len(HUGE)} tasks={len(all_tasks)} "
          f"existing={len(existing_rows)} "
          f"budget={args.budget}s outer={args.outer}s mem={args.mem}MiB "
          f"worker_threads={args.workers} "
          f"guards=frozen_mod2,high1,huge2,frozen_huge1", flush=True)
    answers: dict[tuple[str, int], set[int]] = {}
    with args.output.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows(existing_rows)
        handle.flush()
        # Run moderate first; huge graphs use semaphore guards inside workers.
        with ThreadPoolExecutor(max_workers=max(1, args.workers)) as pool:
            futures = {
                pool.submit(run_one, g, k, name, argv, env, args.budget,
                            args.mem, args.outer, huge): (g, k, name)
                for g, k, name, argv, env, huge in all_tasks
            }
            done = 0
            for future in as_completed(futures):
                row = future.result()
                done += 1
                writer.writerow(row)
                handle.flush()
                if row["status"] == "accept" and row["answer"] != "":
                    answers.setdefault((row["graph"], row["k"]), set()).add(
                        int(row["answer"]))
                if done % 10 == 0 or done == len(all_tasks):
                    print(f"[{done}/{len(all_tasks)}] {row['graph']} "
                          f"k={row['k']} {row['config']} {row['status']} "
                          f"ans={row['answer']} wall={row['wall_s']}s "
                          f"rss={row['peak_kib']}KiB", flush=True)
    bad = {k: v for k, v in answers.items() if len(v) > 1}
    print(f"done mismatches={bad} csv={args.output}", flush=True)


if __name__ == "__main__":
    main()
