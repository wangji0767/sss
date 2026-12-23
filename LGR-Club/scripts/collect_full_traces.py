from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import os
import re
import signal
import subprocess
import time
from collections import Counter, deque
from pathlib import Path


DEFAULT_GRAPHS_ROOT = Path("data/graphs")
FIELDS = [
    "graph", "k", "trace", "status", "outcome", "exit_code", "wall_seconds",
    "checked", "deleted", "remaining_vertices", "remaining_edges", "reduction_seconds",
    "trace_terminal", "time_limit_seconds", "raw_output",
]


def field(text: str, name: str) -> str:
    match = re.search(rf"^{re.escape(name)}:([^\n]+)", text, re.MULTILINE)
    return match.group(1).strip() if match else ""


def critical(text: str) -> dict[str, str]:
    return dict(part.split("=", 1) for part in field(text, "CRITICAL").split(",") if "=" in part)


def trace_path(traces_dir: Path, graph_name: str, k: int) -> Path:
    key = f"{graph_name}:{k}".encode()
    return traces_dir / f"{hashlib.sha256(key).hexdigest()[:20]}_k{k}.trace"


def trace_terminal_kind(path: Path) -> str:
    if not path.is_file():
        return "missing"
    with path.open("rb") as stream:
        stream.seek(0, os.SEEK_END)
        stream.seek(max(0, stream.tell() - 8192))
        lines = [line.strip() for line in stream.read().splitlines() if line.strip()]
    if not lines:
        return "empty"
    if lines[-1].startswith(b"END,"):
        return "end"
    if lines[-1].startswith(b"TIMEOUT,"):
        return "timeout"
    return "partial"


def classify(outcome: str, exit_code: int, externally_timed_out: bool, interrupted: bool) -> str:
    if outcome == "preprocess" and exit_code == 0:
        return "completed"
    if externally_timed_out or outcome == "time_out" or exit_code == 124:
        return "tle"
    if outcome == "mem_out" or exit_code == -9:
        return "mle"
    if interrupted:
        return "interrupted"
    return "error"


def append_row(stream, row: dict[str, str]) -> None:
    writer = csv.DictWriter(stream, fieldnames=FIELDS)
    writer.writerow(row)
    stream.flush()
    os.fsync(stream.fileno())


def completed_jobs(manifest: Path) -> set[tuple[str, str]]:
    if not manifest.is_file():
        return set()
    with manifest.open(newline="", encoding="utf-8") as stream:
        return {(row["graph"], row["k"]) for row in csv.DictReader(stream)
                if row.get("status") in {"completed", "tle", "mle"}}


def make_row(job, graph_name: str, output: str, exit_code: int, started: float,
             manifest_dir: Path,
             externally_timed_out: bool = False, interrupted: bool = False) -> dict[str, str]:
    graph, k, time_limit, trace = job
    outcome = field(output, "OUT") or "unknown"
    reduction = critical(output)
    return {
        "graph": graph_name, "k": str(k),
        "trace": trace.relative_to(manifest_dir).as_posix(),
        "status": classify(outcome, exit_code, externally_timed_out, interrupted),
        "outcome": outcome, "exit_code": str(exit_code),
        "wall_seconds": f"{time.monotonic() - started:.6f}",
        "checked": reduction.get("checked", ""), "deleted": reduction.get("deleted", ""),
        "remaining_vertices": reduction.get("remaining_vertices", ""),
        "remaining_edges": reduction.get("remaining_edges", ""),
        "reduction_seconds": reduction.get("time", ""),
        "trace_terminal": trace_terminal_kind(trace),
        "time_limit_seconds": str(time_limit),
        "raw_output": output.replace("\n", " | "),
    }


def terminate(process: subprocess.Popen[str]) -> None:
    if process.poll() is None:
        os.killpg(process.pid, signal.SIGTERM)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--graphs-root", type=Path, default=DEFAULT_GRAPHS_ROOT)
    parser.add_argument("--instances-csv", type=Path,
                        help="optional CSV with graph and k columns; graph matches a filename under graphs-root")
    parser.add_argument("--solver", type=Path, default=Path("build/bin/mkcb"))
    parser.add_argument("--out-dir", type=Path, default=Path("experiments/converted_real_graphs_v2_full_traces"))
    parser.add_argument("--ks", default="2,3,4")
    parser.add_argument("--time", type=int, default=1500)
    parser.add_argument("--mem", type=int, default=30720)
    parser.add_argument("--workers", type=int, default=30)
    parser.add_argument("--cores", default="",
                        help="optional comma-separated CPU ids; workers are pinned round-robin")
    parser.add_argument("--grace-seconds", type=int, default=90)
    parser.add_argument("--no-resume", action="store_true")
    args = parser.parse_args()

    graph_root_argument = args.graphs_root
    if not args.solver.is_file():
        raise SystemExit("solver executable not found")
    if not args.graphs_root.is_dir():
        raise SystemExit("graphs root not found")
    if args.workers < 1:
        raise SystemExit("--workers must be positive")
    if args.time < 1 or args.mem < 1:
        raise SystemExit("--time and --mem must be positive")
    if args.grace_seconds < 0:
        raise SystemExit("--grace-seconds must be non-negative")
    cores = [int(value) for value in args.cores.split(",") if value.strip()]
    if cores and len(cores) < args.workers:
        raise SystemExit("--cores must provide at least --workers CPU ids")
    ks = [int(value) for value in args.ks.split(",") if value.strip()]
    if not ks or any(k < 2 for k in ks):
        raise SystemExit("--ks must contain integers greater than or equal to 2")

    graphs = sorted(path for path in args.graphs_root.rglob("*") if path.is_file())
    if not graphs:
        raise SystemExit("graphs root contains no files")
    def graph_name(graph: Path) -> str:
        relative = graph.relative_to(args.graphs_root).as_posix()
        encoded_absolute = relative.lower().startswith(("__home__", "__users__"))
        if encoded_absolute:
            return f"graph-{hashlib.sha256(relative.encode()).hexdigest()[:12]}"
        return (relative if graph_root_argument.is_absolute()
                else (graph_root_argument / relative).as_posix())
    selected_jobs: list[tuple[Path, int, int]]
    if args.instances_csv:
        by_name = {path.name: path for path in graphs}
        with args.instances_csv.open(newline="", encoding="utf-8") as stream:
            requested = list(csv.DictReader(stream))
        missing = sorted({row["graph"] for row in requested if row["graph"] not in by_name})
        if missing:
            raise SystemExit("one or more graph files requested by the instances CSV were not found")
        selected_jobs = []
        for row in requested:
            time_limit = args.time
            k = int(row["k"])
            if k < 2:
                raise SystemExit("instances CSV contains a k value below 2")
            if row.get("time_seconds", "").strip():
                time_limit = math.ceil(float(row["time_seconds"]))
                if time_limit < 1:
                    raise SystemExit("instances CSV contains a non-positive time_seconds value")
            selected_jobs.append((by_name[row["graph"]], k, time_limit))
        graphs = sorted({graph for graph, _k, _time in selected_jobs})
    else:
        selected_jobs = [(graph, k, args.time) for graph in graphs for k in ks]
    args.out_dir.mkdir(parents=True, exist_ok=True)
    traces_dir = args.out_dir / "traces"
    traces_dir.mkdir(exist_ok=True)
    manifest = args.out_dir / "manifest.csv"
    seen = set() if args.no_resume else completed_jobs(manifest)
    jobs = deque((graph, k, time_limit, trace_path(traces_dir, graph_name(graph), k))
                 for graph, k, time_limit in selected_jobs
                 if (graph_name(graph), str(k)) not in seen)
    total, skipped = len(jobs) + len(seen), len(seen)
    active: dict[int, tuple[subprocess.Popen[str], tuple[Path, int, int, Path], float, int | None]] = {}
    stopping = False

    def request_stop(_signum, _frame) -> None:
        nonlocal stopping
        stopping = True

    signal.signal(signal.SIGINT, request_stop)
    signal.signal(signal.SIGTERM, request_stop)
    needs_header = not manifest.is_file() or manifest.stat().st_size == 0
    with manifest.open("a", newline="", encoding="utf-8") as stream:
        if needs_header:
            csv.DictWriter(stream, fieldnames=FIELDS).writeheader()
            stream.flush()
        while jobs or active:
            while jobs and len(active) < args.workers and not stopping:
                job = jobs.popleft()
                graph, k, time_limit, trace = job
                occupied = {core for _process, _job, _started, core in active.values() if core is not None}
                core = next((candidate for candidate in cores if candidate not in occupied), None)
                command = (["taskset", "-c", str(core)] if core is not None else []) + [
                    str(args.solver), str(graph), "-k", str(k), "-time", str(time_limit),
                    "-reduction-time", str(time_limit), "-mem", str(args.mem),
                    "-reduction", "full", "-preprocess-only", "-critical-trace-file", str(trace),
                ]
                process = subprocess.Popen(command, text=True, stdout=subprocess.PIPE,
                                           stderr=subprocess.STDOUT, start_new_session=True)
                active[process.pid] = (process, job, time.monotonic(), core)

            if stopping:
                for process, _job, _started, _core in active.values():
                    terminate(process)

            finished = []
            now = time.monotonic()
            for pid, (process, job, started, _core) in active.items():
                timed_out = not stopping and now - started > job[2] + args.grace_seconds
                if timed_out:
                    terminate(process)
                if process.poll() is not None:
                    output, _ = process.communicate()
                    row = make_row(job, graph_name(job[0]), output, process.returncode, started,
                                   manifest.parent, timed_out, stopping)
                    append_row(stream, row)
                    finished.append(pid)
                    print(f"{total - len(jobs) - len(active) + 1}/{total} {row['status']} "
                          f"k={row['k']} {Path(row['graph']).name}", flush=True)
            for pid in finished:
                del active[pid]
            if stopping and not active:
                break
            time.sleep(0.2)

    status_counts = Counter()
    with manifest.open(newline="", encoding="utf-8") as stream:
        for row in csv.DictReader(stream):
            status_counts[row["status"]] += 1
    summary = {
        "graphs": len(graphs), "jobs": total, "skipped_prior_terminal_jobs": skipped,
        "ks": ks, "workers": args.workers, "default_time_seconds": args.time,
        "cores": cores,
        "memory_mb_per_process": args.mem, "stopped_by_signal": stopping,
        "status_counts": dict(sorted(status_counts.items())),
    }
    (args.out_dir / "summary.json").write_text(
        json.dumps(summary, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    if stopping:
        print("Stopped by signal. Completed, TLE, and MLE rows are preserved in manifest.csv.", flush=True)


if __name__ == "__main__":
    try:
        main()
    except (KeyboardInterrupt, SystemExit):
        raise
    except Exception as exc:
        raise SystemExit(f"error: {type(exc).__name__}") from None
