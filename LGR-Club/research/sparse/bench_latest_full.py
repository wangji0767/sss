"""Current-version comparison on standard DIMACS cases (small plus selected medium)."""
from __future__ import annotations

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
DIMACS = ROOT.parent / "instance" / "DIMACS"
G139 = ROOT.parent / "instance" / "139" / "realworld_graphs" / "graphs"
SOLVE = HERE / "solve.py"

SMALL = ["adjnoun", "dolphins", "football", "jazz", "karate", "lesmis", "polbooks"]
CASES = [(DIMACS / f"{name}.txt", k) for name in SMALL for k in (2, 3, 4)]
CASES += [
    (DIMACS / "polblogs.txt", 4),
    (DIMACS / "data.txt", 3),
    (G139 / "col" / "ca-HepPh", 3),
]

CONFIGS = [
    ("frozen_loss", ["build/loss/bench"],
     {"LGR_KDN": None, "LOSS_GAP": None, "LOSS_DEPTH": None, "LOSS_DOMAIN": None}),
    ("new_batch", ["build/bin/mkcb"], {"LGR_KDN": "batch"}),
    ("nopower_batch", ["build/bin/mkcb-no-power"], {"LGR_KDN": "batch"}),
    ("sparse_default", [sys.executable, str(SOLVE)], {"LGR_KDN": "batch"}),
    ("sparse_nopower", [sys.executable, str(SOLVE), "--no-power"],
     {"LGR_KDN": "batch"}),
]
BUDGET = 30.0
OUTER = 45.0
MEM = 30720


def run_one(path: Path, k: int, name: str, argv: list[str],
            env_changes: dict[str, str | None]) -> dict[str, object]:
    env = dict(os.environ)
    for key, value in env_changes.items():
        if value is None:
            env.pop(key, None)
        else:
            env[key] = value
    cmd = [*argv, str(path), "-k", str(k), "-time", str(BUDGET),
           "-mem", str(MEM)]
    if name not in ("sparse_default", "sparse_nopower"):
        cmd.append("-quiet")
    wrapped = ["/usr/bin/time", "-f", "MEASURE %e %M",
               "timeout", str(OUTER), *cmd]
    started = time.monotonic()
    run = subprocess.run(wrapped, capture_output=True, text=True, env=env)
    elapsed = time.monotonic() - started
    out = run.stdout
    status_m = re.search(r"^OUT:(\w+)$", out, re.M)
    status = status_m.group(1) if status_m else (
        "outer_timeout" if run.returncode == 124 else f"error({run.returncode})")
    ans_m = re.search(r"^ANS:(\d+)$", out, re.M)
    lb_m = re.search(r"^LB:(\d+)$", out, re.M)
    measure = re.search(r"MEASURE ([0-9.]+) (\d+)", run.stderr)
    return {
        "graph": path.name, "k": k, "config": name, "status": status,
        "answer": int(ans_m.group(1)) if ans_m else "",
        "lb": int(lb_m.group(1)) if lb_m else "",
        "wall_s": round(elapsed, 6),
        "peak_kib": int(measure.group(2)) if measure else 0,
    }


def main() -> None:
    tasks = [(p, k, name, argv, env) for p, k in CASES
             for name, argv, env in CONFIGS]
    out_path = HERE / "latest_full_compare.csv"
    fields = ["graph", "k", "config", "status", "answer", "lb",
              "wall_s", "peak_kib"]
    with out_path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        with ThreadPoolExecutor(max_workers=10) as pool:
            futures = {pool.submit(run_one, p, k, name, argv, env):
                       (p, k, name) for p, k, name, argv, env in tasks}
            done = 0
            for fut in as_completed(futures):
                row = fut.result()
                done += 1
                writer.writerow(row)
                handle.flush()
                print(f"[{done}/{len(tasks)}] {row['graph']} k={row['k']} "
                      f"{row['config']} {row['status']} ans={row['answer']} "
                      f"wall={row['wall_s']}s rss={row['peak_kib']}KiB",
                      flush=True)


if __name__ == "__main__":
    main()
