from __future__ import annotations

import argparse
import csv
import hashlib
import json
import re
from dataclasses import dataclass
from pathlib import Path

import numpy as np


VARIANTS = {
    "v12-candidate-bound-guard": {
        "header": "RABNB_COMPACT_Q_V24_CANDIDATE_BOUND_GUARDED_DENSITY",
        "feature": "consecutive_failures / (1 + consecutive_failures)",
        "failure_scale": "unit",
        "third_feature": "candidate_bound_slack",
        "candidate_bound_guard": True,
    },
    "v12-candidate-bound-slack": {
        "header": "RABNB_COMPACT_Q_V23_CANDIDATE_BOUND_SLACK_DENSITY",
        "feature": "consecutive_failures / (1 + consecutive_failures)",
        "failure_scale": "unit",
        "third_feature": "candidate_bound_slack",
    },
    "v12-recent-yield": {
        "header": "RABNB_COMPACT_Q_V22_RECENT_YIELD_DENSITY",
        "feature": "consecutive_failures / (1 + consecutive_failures)",
        "failure_scale": "unit",
        "third_feature": "recent_yield",
    },
    "v12-relative-next": {
        "header": "RABNB_COMPACT_Q_V21_RELATIVE_NEXT_CANDIDATE_DENSITY",
        "feature": "consecutive_failures / (1 + consecutive_failures)",
        "failure_scale": "unit",
        "third_feature": "relative_next",
    },
    "v12-no-remaining": {
        "header": "RABNB_COMPACT_Q_V20_NO_REMAINING_FRACTION_DENSITY",
        "feature": "consecutive_failures / (1 + consecutive_failures)",
        "failure_scale": "unit",
        "third_feature": "zero",
    },
    "deleted": {
        "header": "RABNB_COMPACT_Q_V18_DELETED_SCALED_GAP_DENSITY",
        "feature": "consecutive_failures / (consecutive_failures + successful_deletions)",
        "failure_scale": "deleted",
        "third_feature": "remaining_fraction",
    },
    "initial-size": {
        "header": "RABNB_COMPACT_Q_V19_INITIAL_SIZE_SCALED_GAP_DENSITY",
        "feature": "consecutive_failures / (consecutive_failures + initial_vertices)",
        "failure_scale": "initial_vertices",
        "third_feature": "remaining_fraction",
    },
}
FEATURE_NAMES = [
    "scale_aware_consecutive_failure_fraction",
    "cumulative_deletion_ratio",
    "remaining_vertex_fraction",
    "k_neighborhood_density",
]


@dataclass
class Trace:
    graph: str
    k: int
    features: np.ndarray
    deleted: np.ndarray
    checked: np.ndarray
    total_checks: int
    full_deleted: float
    stop_target: np.ndarray
    continue_target: np.ndarray


def fold_index(graph: str, seed: int) -> int:
    return int.from_bytes(hashlib.sha256(f"{seed}:{graph}".encode()).digest()[:8], "big") % 5


def failure_feature(variant: dict[str, object], gap: int, deleted: int, initial_vertices: int) -> float:
    scale_kind = variant["failure_scale"]
    if scale_kind == "unit":
        return gap / (1.0 + gap)
    scale = deleted if scale_kind == "deleted" else initial_vertices
    return gap / (gap + scale) if gap + scale else 0.0


def read_trace(path: Path, graph: str, k: int, variant: dict[str, object], penalty_weight: float,
               best_bound: int | None) -> Trace | None:
    try:
        lines = path.read_text(encoding="utf-8").splitlines()
    except OSError:
        return None
    if len(lines) < 3 or lines[0] != "RABNB_CRITICAL_TRACE_V3" or not lines[-1].startswith("END,"):
        return None
    meta = lines[1].split(",")
    if len(meta) != 5 or meta[0] != "META" or int(meta[1]) != k:
        return None
    if variant["third_feature"] == "candidate_bound_slack" and best_bound is None:
        return None
    initial_vertices = int(meta[2])
    features: list[list[float]] = []
    decision_deleted: list[int] = []
    decision_checked: list[int] = []
    gap = deleted_total = successes_since_failure = 0
    recent_yield = 0.0
    for line in lines[2:-1]:
        fields = line.split(",")
        if len(fields) != 9 or fields[0] != "CHECK":
            continue
        checked = int(fields[1])
        deleted_now = int(fields[3])
        remaining_vertices = int(fields[5])
        neighborhood_sum = int(fields[7])
        next_candidate_size = int(fields[8])
        if deleted_now:
            deleted_total += 1
            gap = 0
            successes_since_failure += 1
            recent_yield = successes_since_failure / (successes_since_failure + 1.0)
        else:
            gap += 1
            recent_yield = successes_since_failure / (successes_since_failure + 1.0)
            successes_since_failure = 0
        deletion_ratio = deleted_total / checked if checked else 0.0
        remaining_fraction = remaining_vertices / initial_vertices if initial_vertices else 0.0
        density = (neighborhood_sum / (remaining_vertices * remaining_vertices)
                   if remaining_vertices else 0.0)
        average_k_neighborhood = neighborhood_sum / remaining_vertices if remaining_vertices else 0.0
        relative_next = (next_candidate_size / (next_candidate_size + average_k_neighborhood)
                         if next_candidate_size + average_k_neighborhood else 0.0)
        denominator = best_bound + next_candidate_size if best_bound is not None else 0
        candidate_bound_slack = ((best_bound - next_candidate_size) / denominator
                                 if denominator else 0.0)
        third_feature = variant["third_feature"]
        third_value = (remaining_fraction if third_feature == "remaining_fraction" else
                       relative_next if third_feature == "relative_next" else
                       candidate_bound_slack if third_feature == "candidate_bound_slack" else
                       recent_yield if third_feature == "recent_yield" else 0.0)
        if (variant.get("candidate_bound_guard", False) and next_candidate_size > 0 and
                best_bound is not None and next_candidate_size <= best_bound):
            continue
        features.append([
            failure_feature(variant, gap, deleted_total, initial_vertices),
            deletion_ratio,
            third_value,
            density,
        ])
        decision_deleted.append(deleted_total)
        decision_checked.append(checked)
    if not decision_checked:
        return None
    total_checks = int(lines[-1].split(",")[1])
    full_deleted = float(lines[-1].split(",")[2])
    deleted = np.asarray(decision_deleted, dtype=np.float64)
    checked = np.asarray(decision_checked, dtype=np.float64)
    deletion_fraction = deleted / full_deleted if full_deleted else np.ones(len(deleted), dtype=np.float64)
    saved_fraction = (total_checks - checked) / max(1, total_checks)
    stop_target = saved_fraction - penalty_weight * np.maximum(0.0, 0.9 - deletion_fraction)
    continue_target = np.zeros(len(checked), dtype=np.float64)
    value = max(stop_target[-1], continue_target[-1])
    for index in range(len(checked) - 2, -1, -1):
        continue_target[index] = value
        value = max(stop_target[index], continue_target[index])
    return Trace(graph, k, np.asarray(features, dtype=np.float64), deleted, checked,
                 total_checks, full_deleted, stop_target, continue_target)


def resolve_trace_path(manifest: Path, path: Path, root: Path) -> Path:
    if path.is_absolute():
        return path
    candidates = [manifest.parent / path, root / path]
    candidates.extend(parent / path for parent in manifest.parents)
    return next((candidate for candidate in candidates if candidate.is_file()), candidates[0])


def completed_traces(manifest: Path, root: Path) -> list[tuple[str, int, Path, int | None]]:
    selected: dict[tuple[str, int], tuple[Path, int | None]] = {}
    with manifest.open(newline="", encoding="utf-8") as stream:
        for row in csv.DictReader(stream):
            if row.get("status") != "completed" or row.get("trace_terminal") != "end":
                continue
            path = resolve_trace_path(manifest, Path(row["trace"]), root)
            bound_match = re.search(r"ANS:(\d+)", row.get("raw_output", ""))
            best_bound = int(bound_match.group(1)) if bound_match else None
            selected[(row["graph"], int(row["k"]))] = (path, best_bound)
    return [(graph, k, path, best_bound) for (graph, k), (path, best_bound) in selected.items()]


def pack(traces: list[Trace]) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    weights = []
    for trace in traces:
        boundary = int(np.searchsorted(trace.deleted, 0.9 * trace.full_deleted, side="left"))
        segments = [(0, boundary), (boundary, len(trace.features))]
        nonempty = [(start, end) for start, end in segments if start < end]
        state_weights = np.empty(len(trace.features), dtype=np.float64)
        for start, end in nonempty:
            state_weights[start:end] = 1.0 / (len(nonempty) * (end - start))
        weights.append(state_weights)
    return (
        np.concatenate([trace.features for trace in traces]),
        np.concatenate([trace.stop_target for trace in traces]),
        np.concatenate([trace.continue_target for trace in traces]),
        np.concatenate(weights) / len(traces),
    )


def weighted_fit(x: np.ndarray, y: np.ndarray, weights: np.ndarray) -> np.ndarray:
    return np.linalg.pinv(x.T @ (weights[:, None] * x)) @ (x.T @ (weights * y))


def evaluate(traces: list[Trace], stop: np.ndarray, cont: np.ndarray,
             penalty_weight: float) -> dict[str, float | int]:
    saved, ratios, utilities = [], [], []
    for trace in traces:
        decisions = trace.features @ stop > trace.features @ cont
        if np.any(decisions):
            index = int(np.argmax(decisions))
            saved_fraction = (trace.total_checks - trace.checked[index]) / max(1, trace.total_checks)
            deletion_fraction = trace.deleted[index] / trace.full_deleted if trace.full_deleted else 1.0
        else:
            saved_fraction, deletion_fraction = 0.0, 1.0
        saved.append(saved_fraction)
        ratios.append(deletion_fraction)
        utilities.append(saved_fraction - penalty_weight * max(0.0, 0.9 - deletion_fraction))
    return {
        "traces": len(traces),
        "constraint_rate": sum(ratio >= 0.9 for ratio in ratios) / max(1, len(ratios)),
        "mean_saved_check_fraction": float(np.mean(saved)) if saved else 0.0,
        "mean_deletion_fraction": float(np.mean(ratios)) if ratios else 0.0,
        "mean_shortfall_below_90": float(np.mean([max(0.0, 0.9 - ratio) for ratio in ratios])) if ratios else 0.0,
        "mean_utility": float(np.mean(utilities)) if utilities else 0.0,
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--manifest", type=Path, required=True)
    parser.add_argument("--variant", choices=VARIANTS, required=True)
    parser.add_argument("--out-dir", type=Path, required=True)
    parser.add_argument("--seed", type=int, default=20260718)
    parser.add_argument("--penalty-weight", type=float, default=2.0)
    args = parser.parse_args()
    variant = VARIANTS[args.variant]
    entries = completed_traces(args.manifest, Path.cwd())
    traces = [trace for graph, k, path, best_bound in entries
              if (trace := read_trace(path, graph, k, variant, args.penalty_weight, best_bound)) is not None]
    if not traces:
        raise SystemExit("no completed V3 traces found")
    args.out_dir.mkdir(parents=True, exist_ok=True)
    feature_names = [
        FEATURE_NAMES[0], FEATURE_NAMES[1],
        "remaining_vertex_fraction" if variant["third_feature"] == "remaining_fraction"
        else "next_candidate_relative_k_neighborhood" if variant["third_feature"] == "relative_next"
        else "next_candidate_bound_slack" if variant["third_feature"] == "candidate_bound_slack"
        else "recent_inter_failure_deletion_yield" if variant["third_feature"] == "recent_yield"
        else None,
        FEATURE_NAMES[3],
    ]
    feature_names = [name for name in feature_names if name is not None]
    report: dict[str, object] = {
        "header": variant["header"], "feature_names": feature_names,
        "density_definition": "sum_closed_k_neighborhood_sizes / remaining_vertices^2; zero when remaining_vertices = 0",
        "first_feature": variant["feature"], "penalty_weight": args.penalty_weight,
        "soft_target": "saved_check_fraction - penalty_weight * max(0, 0.9 - deletion_fraction)",
        "state_weighting": "each trace has equal weight; states before and at/after the 90% oracle boundary split it equally",
        "optimizer": "two closed-form weighted linear Q regressions using the Moore-Penrose pseudoinverse",
        "decision_states": ("every CHECK except states protected by the exact candidate-bound guard"
                            if variant.get("candidate_bound_guard", False)
                            else "every CHECK event, matching V12"),
        "candidate_bound_guard": bool(variant.get("candidate_bound_guard", False)),
        "seed": args.seed,
        "manifest": "manifest.csv", "models": {},
    }
    model_rows = []
    for k in (2, 3, 4):
        k_traces = [trace for trace in traces if trace.k == k]
        folds = []
        for fold in range(5):
            train = [trace for trace in k_traces if fold_index(trace.graph, args.seed) != fold]
            validation = [trace for trace in k_traces if fold_index(trace.graph, args.seed) == fold]
            if not train or not validation:
                raise SystemExit(f"k={k}, fold={fold} is empty")
            x, y_stop, y_cont, weights = pack(train)
            stop, cont = weighted_fit(x, y_stop, weights), weighted_fit(x, y_cont, weights)
            folds.append({"fold": fold, "validation": evaluate(validation, stop, cont, args.penalty_weight)})
        x, y_stop, y_cont, weights = pack(k_traces)
        stop, cont = weighted_fit(x, y_stop, weights), weighted_fit(x, y_cont, weights)
        model_rows.append((k, stop, cont))
        report["models"][str(k)] = {
            "cross_validation_folds": folds,
            "stop_weights": stop.tolist(), "continue_weights": cont.tolist(),
            "all_training_traces": evaluate(k_traces, stop, cont, args.penalty_weight),
        }
    with (args.out_dir / "model.txt").open("w", encoding="utf-8") as stream:
        stream.write(variant["header"] + "\n")
        for k, stop, cont in model_rows:
            stream.write(str(k) + "".join(f" {value:.17g}" for value in [*stop, *cont]) + "\n")
    (args.out_dir / "training_report.json").write_text(json.dumps(report, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(json.dumps(report, indent=2, sort_keys=True))


if __name__ == "__main__":
    try:
        main()
    except (KeyboardInterrupt, SystemExit):
        raise
    except Exception as exc:
        raise SystemExit(f"error: {type(exc).__name__}") from None
