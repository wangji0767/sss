"""Paired DIMACS comparison: original mkcb vs sparse preprocessing pipeline.

Both methods receive the same solver time/memory limits. The outer timeout and
virtual-memory cap are applied by this script so preprocessing/IO overhead is
included in the measured wall time.
"""
from __future__ import annotations

import argparse
import csv
import re
import resource
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
DIMACS = ROOT.parent / "instance" / "DIMACS"
SOLVER = ROOT / "build" / "bin" / "mkcb"
SOLVE_PY = HERE / "solve.py"


def build_command(graph: Path, k: int, method: str, budget: float, mem: int) -> list[str]:
    if method == "original":
        cmd = [str(SOLVER), str(graph), "-k", str(k), "-time", str(budget),
               "-mem", str(mem), "-quiet"]
    else:
        cmd = [sys.executable, str(SOLVE_PY), str(graph), "-k", str(k),
               "-time", str(budget), "-mem", str(mem), "--mode", "4"]
    return cmd


def trial(graph: Path, k: int, method: str, budget: float, outer: float,
          mem: int) -> list[object]:
    limit = mem * 2**20

    def cap_memory() -> None:
        _, hard = resource.getrlimit(resource.RLIMIT_AS)
        value = min(hard, limit) if hard >= 0 else limit
        resource.setrlimit(resource.RLIMIT_AS, (value, hard))

    cmd = [
        "/usr/bin/time", "-f", "MEASURE %e %M",
        "timeout", str(outer),
        *build_command(graph, k, method, budget, mem),
    ]
    started = time.monotonic()
    run = subprocess.run(cmd, capture_output=True, text=True, preexec_fn=cap_memory)
    elapsed = time.monotonic() - started

    measure = re.search(r"MEASURE ([0-9.]+) (\d+)", run.stderr)
    wall = elapsed
    peak = int(measure.group(2)) if measure else 0

    status_match = re.search(r"^OUT:(\w+)$", run.stdout, re.M)
    answer_match = re.search(r"^ANS:(\d+)$", run.stdout, re.M)
    if status_match:
        status = status_match.group(1)
    elif run.returncode == 124:
        status = "timeout"
    else:
        status = f"error({run.returncode})"
    answer = int(answer_match.group(1)) if answer_match else ""

    return [graph.name, k, method, status, answer, round(wall, 6), peak]


def graph_list() -> list[Path]:
    graphs = sorted(DIMACS.glob("*.txt"))
    if not graphs:
        raise SystemExit(f"no .txt graphs under {DIMACS}")
    return graphs


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--time", type=float, default=5.0, dest="budget")
    parser.add_argument("--outer", type=float, default=8.0)
    parser.add_argument("--mem", type=int, default=2048)
    parser.add_argument("--repeats", type=int, default=3)
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--k", type=int, nargs="+", default=[2, 3, 4])
    parser.add_argument("--output", type=Path,
                        default=HERE / "dimacs_k234.csv")
    args = parser.parse_args()

    graphs = graph_list()
    cases = [(g, k) for k in args.k for g in graphs]
    print(f"graphs={len(graphs)} k={args.k} cases={len(cases)} "
          f"budget={args.budget}s outer={args.outer}s mem={args.mem}MiB "
          f"repeats={args.repeats}", flush=True)

    def run_case(index: int, graph: Path, k: int) -> dict[str, object]:
        output_rows: list[list[object]] = []
        rep_count = 0
        for rep in range(args.repeats):
            order = ["original", "sparse"] if rep % 2 == 0 else ["sparse", "original"]
            rows = [trial(graph, k, method, args.budget, args.outer, args.mem)
                    for method in order]
            output_rows.extend(rows)
            rep_count += 1
            if not all(r[3] == "accept" for r in rows):
                break
        answers = {r[4] for r in output_rows if r[3] == "accept"}
        return {"index": index, "graph": graph.name, "k": k, "rows": output_rows,
                "rep_count": rep_count, "mismatch": len(answers) > 1}

    accepted_pairs = 0
    mismatches = 0
    with args.output.open("w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["graph", "k", "method", "status", "answer",
                         "wall_s", "peak_kib"])
        handle.flush()
        with ThreadPoolExecutor(max_workers=max(1, args.workers)) as pool:
            futures = [pool.submit(run_case, index, graph, k)
                       for index, (graph, k) in enumerate(cases, start=1)]
            for future in as_completed(futures):
                result = future.result()
                writer.writerows(result["rows"])
                handle.flush()
                last_rep = result["rows"]
                if len(last_rep) > 2:
                    last_rep = last_rep[-2:]
                print(f"[{result['index']}/{len(cases)}] {result['graph']} "
                      f"k={result['k']} reps={result['rep_count']} " +
                      " | ".join(f"last {r[2]}:{r[3]} ans={r[4]} "
                                 f"wall={r[5]}s rss={r[6]}KiB"
                                 for r in last_rep), flush=True)
                if result["mismatch"]:
                    mismatches += 1
                    print(f"WARNING: answer mismatch on {result['graph']} "
                          f"k={result['k']}", flush=True)
                if all(r[3] == "accept" for r in result["rows"]):
                    accepted_pairs += 1

    print(f"done: all_accept_cases={accepted_pairs} mismatches={mismatches} "
          f"csv={args.output}", flush=True)


def progress(cases: list[tuple[Path, int]], graph: Path, k: int) -> str:
    index = next((i for i, (g, kk) in enumerate(cases)
                  if g == graph and kk == k), -1) + 1
    return f"{index}/{len(cases)}"


if __name__ == "__main__":
    main()
