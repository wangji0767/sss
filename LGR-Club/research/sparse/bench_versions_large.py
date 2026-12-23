"""Parameter/version matrix on large 139 graphs."""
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
SOLVE = HERE / "solve.py"

CONFIGS = [
    ("frozen_loss", ["build/loss/bench"], {"LGR_KDN": None, "LOSS_GAP": None,
                                           "LOSS_DEPTH": None, "LOSS_DOMAIN": None}),
    ("legacy_orig", ["build/bin/mkcb-legacy-bnb"], {"LGR_KDN": "original"}),
    ("legacy_batch", ["build/bin/mkcb-legacy-bnb"], {"LGR_KDN": "batch"}),
    ("legacy_cone", ["build/bin/mkcb-legacy-bnb"], {"LGR_KDN": "cone"}),
    ("legacy_bfs", ["build/bin/mkcb-legacy-bnb"], {"LGR_KDN": "bfs"}),
    ("new_orig", ["build/bin/mkcb"], {"LGR_KDN": "original"}),
    ("new_batch", ["build/bin/mkcb"], {"LGR_KDN": "batch"}),
    ("new_cone", ["build/bin/mkcb"], {"LGR_KDN": "cone"}),
    ("new_bfs", ["build/bin/mkcb"], {"LGR_KDN": "bfs"}),
    ("nopower_batch", ["build/bin/mkcb-no-power"], {"LGR_KDN": "batch"}),
    ("nopower_cone", ["build/bin/mkcb-no-power"], {"LGR_KDN": "cone"}),
    ("nopower_bfs", ["build/bin/mkcb-no-power"], {"LGR_KDN": "bfs"}),
    ("sparse_default", [sys.executable, str(SOLVE)], {"LGR_KDN": "batch"}),
    ("sparse_nopower", [sys.executable, str(SOLVE), "--no-power"],
     {"LGR_KDN": "batch"}),
]

DEFAULT_CASES = [
    ("col/ca-dblp-2012", 2),
    ("col/ca-citeseer", 2),
    ("soc/soc-youtube", 2),
    ("inf/inf-roadNet-CA", 2),
]


def run_one(graph: str, k: int, name: str, argv: list[str],
            env_changes: dict[str, str | None], budget: float, mem: int,
            outer: float) -> dict[str, object]:
    env = dict(os.environ)
    for key, value in env_changes.items():
        if value is None:
            env.pop(key, None)
        else:
            env[key] = value
    path = G139 / graph
    cmd = [*argv, str(path), "-k", str(k), "-time", str(budget),
           "-mem", str(mem)]
    if name not in ("sparse_default", "sparse_nopower"):
        cmd.append("-quiet")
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
    time_m = re.search(r"^TIME:([0-9.]+)$", out, re.M)
    measure = re.search(r"MEASURE ([0-9.]+) (\d+)", run.stderr)
    sparse_line = next((line for line in out.splitlines()
                        if line.startswith("SPARSE:")), "")
    pre_peak = ""
    if sparse_line:
        m = re.search(r"peak_kib=(\d+)", sparse_line)
        if m:
            pre_peak = int(m.group(1))
    return {
        "graph": graph, "k": k, "config": name, "status": status,
        "answer": int(ans_m.group(1)) if ans_m else "",
        "wall_s": round(elapsed, 6),
        "self_time_s": float(time_m.group(1)) if time_m else "",
        "peak_kib": int(measure.group(2)) if measure else 0,
        "pre_peak_kib": pre_peak,
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--budget", type=float, default=30.0)
    parser.add_argument("--outer", type=float, default=45.0)
    parser.add_argument("--mem", type=int, default=30720)
    parser.add_argument("--workers", type=int, default=2)
    parser.add_argument("--output", type=Path,
                        default=HERE / "version_param_large.csv")
    args = parser.parse_args()
    tasks = [(g, k, name, argv, env) for g, k in DEFAULT_CASES
             for name, argv, env in CONFIGS]
    fields = ["graph", "k", "config", "status", "answer", "wall_s",
              "self_time_s", "peak_kib", "pre_peak_kib"]
    answers: dict[tuple[str, int], set[int]] = {}
    print(f"tasks={len(tasks)} budget={args.budget}s outer={args.outer}s "
          f"mem={args.mem}MiB workers={args.workers}", flush=True)
    with args.output.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        handle.flush()
        with ThreadPoolExecutor(max_workers=max(1, args.workers)) as pool:
            futures = {
                pool.submit(run_one, g, k, name, argv, env, args.budget,
                            args.mem, args.outer): (g, k, name)
                for g, k, name, argv, env in tasks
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
                print(f"[{done}/{len(tasks)}] {row['graph']} k={row['k']} "
                      f"{row['config']} {row['status']} ans={row['answer']} "
                      f"wall={row['wall_s']}s rss={row['peak_kib']}KiB",
                      flush=True)
    bad = {k: v for k, v in answers.items() if len(v) > 1}
    print(f"done mismatches={bad} csv={args.output}", flush=True)


if __name__ == "__main__":
    main()
