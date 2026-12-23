"""30-graph 139 benchmark: frozen baseline vs latest direct/sparse pipelines."""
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

GRAPHS = [
    "col/ca-dblp-2012",
    "soc/soc-gowalla",
    "fb/socfb-Berkeley13",
    "fb/socfb-Wisconsin87",
    "col/ca-MathSciNet",
    "fb/socfb-OR",
    "col/ca-citeseer",
    "fb/socfb-UCLA",
    "col/ca-dblp-2010",
    "soc/soc-twitter-follows",
    "tec/tech-RL-caida",
    "fb/socfb-UConn",
    "fb/socfb-Stanford3",
    "tem/scc_fb-messages",
    "fb/socfb-Duke14",
    "fb/socfb-UCSB37",
    "tem/scc_twitter-copen",
    "int/ia-wiki-Talk",
    "soc/soc-slashdot",
    "web/web-sk-2005",
    "soc/soc-douban",
    "fb/socfb-MIT",
    "fb/socfb-CMU",
    "soc/soc-brightkite",
    "col/ca-AstroPh",
    "int/ia-enron-large",
    "tem/scc_infect-dublin",
    "tec/tech-p2p-gnutella",
    "rec/rec-amazon",
    "col/ca-HepPh",
]

CONFIGS = [
    ("frozen_loss", ["build/loss/bench"], {"LGR_KDN": None, "LOSS_GAP": None,
                                           "LOSS_DEPTH": None, "LOSS_DOMAIN": None}),
    ("new_batch", ["build/bin/mkcb"], {"LGR_KDN": "batch"}),
    ("nopower_batch", ["build/bin/mkcb-no-power"], {"LGR_KDN": "batch"}),
    ("sparse_default", [sys.executable, str(SOLVE)], {"LGR_KDN": "batch"}),
    ("sparse_nopower", [sys.executable, str(SOLVE), "--no-power"],
     {"LGR_KDN": "batch"}),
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
    parser.add_argument("--workers", type=int, default=10)
    parser.add_argument("--ks", type=int, nargs="+", default=[2, 3, 4])
    parser.add_argument("--output", type=Path,
                        default=HERE / "bench139_30.csv")
    args = parser.parse_args()
    tasks = [(g, k, name, argv, env) for g in GRAPHS for k in args.ks
             for name, argv, env in CONFIGS]
    fields = ["graph", "k", "config", "status", "answer", "lb",
              "wall_s", "peak_kib"]
    print(f"graphs={len(GRAPHS)} tasks={len(tasks)} budget={args.budget}s "
          f"outer={args.outer}s mem={args.mem}MiB workers={args.workers}",
          flush=True)
    answers: dict[tuple[str, int], set[int]] = {}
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
                if done % 10 == 0 or done == len(tasks):
                    print(f"[{done}/{len(tasks)}] {row['graph']} k={row['k']} "
                          f"{row['config']} {row['status']} ans={row['answer']} "
                          f"wall={row['wall_s']}s rss={row['peak_kib']}KiB",
                          flush=True)
    bad = {k: v for k, v in answers.items() if len(v) > 1}
    print(f"done mismatches={bad} csv={args.output}", flush=True)


if __name__ == "__main__":
    main()
