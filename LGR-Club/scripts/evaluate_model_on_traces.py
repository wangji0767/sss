from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import re
from pathlib import Path, PureWindowsPath


def public_reference(value: str) -> str:
    path = Path(value)
    windows_path = PureWindowsPath(value)
    filename = windows_path.name if "\\" in value else path.name
    if (path.is_absolute() or windows_path.is_absolute() or
            filename.lower().startswith(("__home__", "__users__"))):
        return f"artifact-{hashlib.sha256(value.encode()).hexdigest()[:12]}"
    return path.as_posix()


def load_model(path: Path) -> tuple[str, dict[int, tuple[list[float], list[float]]]]:
    lines = path.read_text(encoding="utf-8").splitlines()
    if not lines:
        raise ValueError(f"empty model file: {path}")
    header = lines[0]
    biased = header in {
        "RABNB_COMPACT_ADVANTAGE_V31_BIAS_SPLIT_LOG_RETENTION_DENSITY",
        "RABNB_COMPACT_ADVANTAGE_V32_MONOTONE_TOLERANCE_SPLIT_LOG_RETENTION_DENSITY",
    }
    model = {}
    for line in lines[1:]:
        fields = line.split()
        values = [float(value) for value in fields[1:]]
        expected = 10 if biased else 8
        if len(values) != expected:
            raise ValueError(f"invalid model row: {line}")
        split = 5 if biased else 4
        model[int(fields[0])] = (values[:split], values[split:])
    return header, model


def dot(weights: list[float], features: list[float]) -> float:
    return sum(weight * feature for weight, feature in zip(weights[:4], features)) + (
        weights[4] if len(weights) == 5 else 0.0)


def resolve_trace_path(manifest: Path, path: Path, root: Path) -> Path:
    if path.is_absolute():
        return path
    candidates = [manifest.parent / path, root / path]
    candidates.extend(parent / path for parent in manifest.parents)
    return next((candidate for candidate in candidates if candidate.is_file()), candidates[0])


def completed(manifest: Path, root: Path) -> list[dict[str, str]]:
    selected = {}
    with manifest.open(newline="", encoding="utf-8") as stream:
        for row in csv.DictReader(stream):
            if row.get("status") == "completed" and row.get("trace_terminal") == "end":
                selected[(row["graph"], row["k"])] = row
    for row in selected.values():
        row["trace"] = str(resolve_trace_path(manifest, Path(row["trace"]), root))
    return list(selected.values())


def graph_split(graph: str, seed: int) -> str:
    bucket = int.from_bytes(hashlib.sha256(f"{seed}:{graph}".encode()).digest()[:8], "big") % 100
    return "train" if bucket < 70 else "validation" if bucket < 85 else "test"


def has_check(trace_path: str) -> bool:
    lines = Path(trace_path).read_text(encoding="utf-8").splitlines()
    return len(lines) >= 3 and lines[-1].startswith("END,") and int(lines[-1].split(",")[1]) > 0


def simulate(row: dict[str, str], header: str,
             weights: tuple[list[float], list[float]]) -> dict[str, str]:
    lines = Path(row["trace"]).read_text(encoding="utf-8").splitlines()
    meta, end = lines[1].split(","), lines[-1].split(",")
    initial_vertices, initial_edges = int(meta[2]), int(meta[3])
    bound_match = re.search(r"ANS:(\d+)", row.get("raw_output", ""))
    best_bound = int(bound_match.group(1)) if bound_match else None
    full_checked, full_deleted = int(end[1]), int(end[2])
    stop_weights, continue_weights = weights
    deleted = failures = gap = successes_since_failure = 0
    fatigue = unit_penalty = 0.0
    stopped = False
    learned_checked, learned_deleted = full_checked, full_deleted
    remaining_vertices, remaining_edges = int(end[4]), int(end[5])
    for line in lines[2:-1]:
        fields = line.split(",")
        if fields[0] != "CHECK":
            continue
        checked, deleted_now = int(fields[1]), int(fields[3])
        remaining_vertices, remaining_edges = int(fields[5]), int(fields[6])
        neighborhood_sum = int(fields[7])
        next_candidate_size = int(fields[8])
        if deleted_now:
            deleted += 1
            gap = 0
            fatigue *= 0.1
            unit_penalty = max(0.0, unit_penalty - 1.0)
            successes_since_failure += 1
            recent_yield = successes_since_failure / (successes_since_failure + 1.0)
        else:
            failures += 1
            gap += 1
            fatigue = 0.9 * fatigue + 1.0
            unit_penalty += 1.0
            recent_yield = successes_since_failure / (successes_since_failure + 1.0)
            successes_since_failure = 0
        deletion_ratio = deleted / checked
        remaining_fraction = remaining_vertices / initial_vertices if initial_vertices else 0.0
        density = (neighborhood_sum / (remaining_vertices * remaining_vertices)
                   if remaining_vertices else 0.0)
        if header in {"RABNB_COMPACT_Q_V23_CANDIDATE_BOUND_SLACK_DENSITY",
                      "RABNB_COMPACT_Q_V24_CANDIDATE_BOUND_GUARDED_DENSITY"}:
            if best_bound is None:
                raise ValueError(f"V23 needs ANS: bound in manifest for {row['graph']}")
            denominator = best_bound + next_candidate_size
            candidate_slack = ((best_bound - next_candidate_size) / denominator
                               if denominator else 0.0)
            features = [gap / (1.0 + gap), deletion_ratio, candidate_slack, density]
        elif header == "RABNB_COMPACT_Q_V22_RECENT_YIELD_DENSITY":
            features = [gap / (1.0 + gap), deletion_ratio, recent_yield, density]
        elif header == "RABNB_COMPACT_Q_V21_RELATIVE_NEXT_CANDIDATE_DENSITY":
            average_k_neighborhood = neighborhood_sum / remaining_vertices if remaining_vertices else 0.0
            relative_next = (next_candidate_size / (next_candidate_size + average_k_neighborhood)
                             if next_candidate_size + average_k_neighborhood else 0.0)
            features = [gap / (1.0 + gap), deletion_ratio, relative_next, density]
        elif header == "RABNB_COMPACT_Q_V20_NO_REMAINING_FRACTION_DENSITY":
            features = [gap / (1.0 + gap), deletion_ratio, 0.0, density]
        elif header == "RABNB_COMPACT_Q_V19_INITIAL_SIZE_SCALED_GAP_DENSITY":
            penalty = gap / (gap + initial_vertices) if gap + initial_vertices else 0.0
            features = [penalty, deletion_ratio, remaining_fraction, density]
        elif header == "RABNB_COMPACT_Q_V18_DELETED_SCALED_GAP_DENSITY":
            penalty = gap / (gap + deleted) if gap + deleted else 0.0
            features = [penalty, deletion_ratio, remaining_fraction, density]
        elif header == "RABNB_COMPACT_Q_V17_NEXT_CANDIDATE_FAILURE_ONLY_DENSITY":
            if deleted_now:
                continue
            penalty = gap / (gap + remaining_vertices) if gap + remaining_vertices else 0.0
            average_k_neighborhood = neighborhood_sum / remaining_vertices if remaining_vertices else 0.0
            relative_next = (next_candidate_size / (next_candidate_size + average_k_neighborhood)
                             if next_candidate_size + average_k_neighborhood else 0.0)
            features = [penalty, recent_yield, relative_next, density]
        elif header == "RABNB_COMPACT_Q_V16_RECENT_YIELD_FAILURE_ONLY_DENSITY":
            if deleted_now:
                continue
            penalty = gap / (gap + remaining_vertices) if gap + remaining_vertices else 0.0
            features = [penalty, recent_yield, remaining_fraction, density]
        elif header in {"RABNB_COMPACT_Q_V15_ADVANTAGE_FAILURE_ONLY_SCALED_DENSITY",
                      "RABNB_COMPACT_Q_V14_COMBINED_FAILURE_ONLY_SCALED_DENSITY",
                      "RABNB_COMPACT_Q_V13_FAILURE_ONLY_SCALED_DENSITY"}:
            if deleted_now:
                continue
            penalty = gap / (gap + remaining_vertices) if gap + remaining_vertices else 0.0
            features = [penalty, deletion_ratio, remaining_fraction, density]
        elif header in {"RABNB_COMPACT_ADVANTAGE_V32_MONOTONE_TOLERANCE_SPLIT_LOG_RETENTION_DENSITY",
                        "RABNB_COMPACT_ADVANTAGE_V31_BIAS_SPLIT_LOG_RETENTION_DENSITY",
                        "RABNB_COMPACT_ADVANTAGE_V30_SPLIT_LOG_RETENTION_DENSITY",
                        "RABNB_COMPACT_ADVANTAGE_V29_SPLIT_NET_BENEFIT_DENSITY",
                        "RABNB_COMPACT_ADVANTAGE_V28_SPLIT_SOFT90_DENSITY",
                        "RABNB_COMPACT_Q_V27_POLICY_LEVEL_LOG_RETENTION_DENSITY",
                        "RABNB_COMPACT_Q_V26_POLICY_LEVEL_NET_BENEFIT_DENSITY",
                        "RABNB_COMPACT_Q_V25_POLICY_LEVEL_SOFT90_DENSITY",
                        "RABNB_COMPACT_Q_V12_BALANCED_SOFT90_DENSITY",
                        "RABNB_COMPACT_Q_V11_RESET_SOFT90_DENSITY"}:
            features = [gap / (1.0 + gap), deletion_ratio, remaining_fraction, density]
        elif header == "RABNB_COMPACT_Q_V10_SOFT90_DENSITY":
            features = [unit_penalty / (1.0 + unit_penalty), deletion_ratio, remaining_fraction, density]
        elif header == "RABNB_COMPACT_Q_V9_STOP90_DENSITY":
            features = [fatigue / (1.0 + fatigue), deletion_ratio, remaining_fraction, density]
        elif header == "RABNB_COMPACT_Q_V8_EVENT_DENSITY":
            average_degree = 2.0 * remaining_edges / remaining_vertices if remaining_vertices else 0.0
            features = [1.0 / (1.0 + gap), deletion_ratio, remaining_fraction, math.log1p(average_degree)]
        else:
            raise ValueError(f"unsupported model header: {header}")
        next_is_guaranteed_removable = (header == "RABNB_COMPACT_Q_V24_CANDIDATE_BOUND_GUARDED_DENSITY" and
                                        next_candidate_size > 0 and next_candidate_size <= best_bound)
        if not next_is_guaranteed_removable and dot(stop_weights, features) > dot(continue_weights, features):
            stopped = True
            learned_checked, learned_deleted = checked, deleted
            break
    deletion_fraction = learned_deleted / full_deleted if full_deleted else 1.0
    check_saving = (full_checked - learned_checked) / max(1, full_checked)
    return {
        "graph": public_reference(row["graph"]), "k": row["k"],
        "trace": public_reference(row["trace"]),
        "full_checked": str(full_checked), "learned_checked": str(learned_checked),
        "check_saving_fraction": f"{check_saving:.9f}",
        "full_deleted": str(full_deleted), "learned_deleted": str(learned_deleted),
        "deletion_fraction": f"{deletion_fraction:.9f}",
        "remaining_vertices": str(remaining_vertices), "remaining_edges": str(remaining_edges),
        "stopped": "1" if stopped else "0",
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--manifest", type=Path, action="append", required=True,
                        help="trace manifest; repeat to evaluate a merged dataset")
    parser.add_argument("--model", type=Path, required=True)
    parser.add_argument("--out-dir", type=Path, required=True)
    parser.add_argument("--split", choices=("all", "train", "validation", "test"), default="all")
    parser.add_argument("--split-seed", type=int, default=20260718)
    parser.add_argument(
        "--nontrivial-only",
        action="store_true",
        help="exclude completed traces with zero full CHECK events",
    )
    parser.add_argument(
        "--stopped-only",
        action="store_true",
        help="write only traces where the model chose STOP",
    )
    parser.add_argument(
        "--compact-csv",
        action="store_true",
        help="also write results_compact.csv with the evaluation columns used for comparison",
    )
    args = parser.parse_args()
    header, model = load_model(args.model)
    selected_by_identity = {}
    for manifest in args.manifest:
        for row in completed(manifest, Path.cwd()):
            selected_by_identity[(row["graph"], row["k"])] = row
    selected = list(selected_by_identity.values())
    if args.split != "all":
        selected = [row for row in selected if graph_split(row["graph"], args.split_seed) == args.split]
    if args.nontrivial_only:
        selected = [row for row in selected if has_check(row["trace"])]
    rows = [simulate(row, header, model[int(row["k"])]) for row in selected]
    if args.stopped_only:
        rows = [row for row in rows if row["stopped"] == "1"]
    if not rows:
        raise SystemExit("no traces selected")
    rows.sort(key=lambda row: (row["graph"], int(row["k"])))
    args.out_dir.mkdir(parents=True, exist_ok=True)
    with (args.out_dir / "pairs.csv").open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    if args.compact_csv:
        compact_fields = [
            "graph", "k", "full_checked", "learned_checked", "check_saving_fraction",
            "full_deleted", "learned_deleted", "deletion_fraction", "stopped",
        ]
        with (args.out_dir / "results_compact.csv").open("w", newline="", encoding="utf-8") as stream:
            writer = csv.DictWriter(stream, fieldnames=compact_fields, extrasaction="ignore")
            writer.writeheader()
            writer.writerows(rows)
    summary = {"model": "model.txt", "header": header,
               "manifests": [f"manifest-{index}.csv"
                             for index, _ in enumerate(args.manifest, 1)],
               "pairs": len(rows), "by_k": {}}
    for k in (2, 3, 4):
        subset = [row for row in rows if row["k"] == str(k)]
        full_checks = sum(int(row["full_checked"]) for row in subset)
        learned_checks = sum(int(row["learned_checked"]) for row in subset)
        full_deleted = sum(int(row["full_deleted"]) for row in subset)
        learned_deleted = sum(int(row["learned_deleted"]) for row in subset)
        summary["by_k"][str(k)] = {
            "traces": len(subset), "stopped": sum(row["stopped"] == "1" for row in subset),
            "at_least_90_percent_deletion": sum(float(row["deletion_fraction"]) >= 0.9 for row in subset),
            "macro_deletion_fraction": sum(float(row["deletion_fraction"]) for row in subset) / max(1, len(subset)),
            "macro_check_saving_fraction": sum(float(row["check_saving_fraction"]) for row in subset) / max(1, len(subset)),
            "micro_deletion_fraction": learned_deleted / max(1, full_deleted),
            "micro_check_saving_fraction": (full_checks - learned_checks) / max(1, full_checks),
        }
    (args.out_dir / "summary.json").write_text(
        json.dumps(summary, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    print(json.dumps(summary, indent=2, sort_keys=True))


if __name__ == "__main__":
    try:
        main()
    except (KeyboardInterrupt, SystemExit):
        raise
    except Exception as exc:
        raise SystemExit(f"error: {type(exc).__name__}") from None
