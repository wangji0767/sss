"""Re-test the 15 moderate socfb graphs at k=2 with the latest algorithm."""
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
FB = ROOT.parent / "instance" / "139" / "realworld_graphs" / "graphs" / "fb"
SOLVE = HERE / "solve.py"
GRAPHS = [
    "socfb-MIT", "socfb-CMU", "socfb-Duke14", "socfb-Stanford3",
    "socfb-UCSB37", "socfb-UConn", "socfb-UCLA", "socfb-Berkeley13",
    "socfb-Wisconsin87", "socfb-Indiana", "socfb-UIllinois", "socfb-UF",
    "socfb-Texas84", "socfb-Penn94", "socfb-OR",
]
CONFIGS = [
    ("new_batch", ["build/bin/mkcb"], {"LGR_KDN": "batch"}),
    ("nopower_batch", ["build/bin/mkcb-no-power"], {"LGR_KDN": "batch"}),
    ("sparse_default", [sys.executable, str(SOLVE)], {"LGR_KDN": "batch"}),
    ("sparse_nopower", [sys.executable, str(SOLVE), "--no-power"],
     {"LGR_KDN": "batch"}),
]
BUDGET = 60.0
OUTER = 75.0
MEM = 30720


def run_one(graph: str, name: str, argv: list[str],
            env_changes: dict[str, str]) -> dict[str, object]:
    env = dict(os.environ)
    for key, value in env_changes.items():
        if value is None:
            env.pop(key, None)
        else:
            env[key] = value
    cmd = [*argv, str(FB / graph), "-k", "2", "-time", str(BUDGET),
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
        "graph": graph, "k": 2, "config": name, "status": status,
        "answer": int(ans_m.group(1)) if ans_m else "",
        "lb": int(lb_m.group(1)) if lb_m else "",
        "wall_s": round(elapsed, 6),
        "peak_kib": int(measure.group(2)) if measure else 0,
    }


def main() -> None:
    tasks = [(g, name, argv, env) for g in GRAPHS for name, argv, env in CONFIGS]
    out_path = HERE / "socfb_latest_k2.csv"
    with out_path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=[
            "graph", "k", "config", "status", "answer", "lb",
            "wall_s", "peak_kib"])
        writer.writeheader()
        with ThreadPoolExecutor(max_workers=20) as pool:
            futures = {pool.submit(run_one, g, name, argv, env): (g, name)
                       for g, name, argv, env in tasks}
            done = 0
            for fut in as_completed(futures):
                row = fut.result()
                done += 1
                writer.writerow(row)
                handle.flush()
                print(f"[{done}/{len(tasks)}] {row['graph']} {row['config']} "
                      f"{row['status']} ans={row['answer']} "
                      f"wall={row['wall_s']}s rss={row['peak_kib']}KiB",
                      flush=True)


if __name__ == "__main__":
    main()
