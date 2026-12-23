from __future__ import annotations

import argparse
import hashlib
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import differential_evolution

from train_compact_q_scaled_gap_density import completed_traces, read_trace


HEADERS = {
    "soft90": "RABNB_COMPACT_Q_V25_POLICY_LEVEL_SOFT90_DENSITY",
    "net-benefit": "RABNB_COMPACT_Q_V26_POLICY_LEVEL_NET_BENEFIT_DENSITY",
    "log-retention": "RABNB_COMPACT_Q_V27_POLICY_LEVEL_LOG_RETENTION_DENSITY",
}
SPLIT_HEADERS = {
    "soft90": "RABNB_COMPACT_ADVANTAGE_V28_SPLIT_SOFT90_DENSITY",
    "net-benefit": "RABNB_COMPACT_ADVANTAGE_V29_SPLIT_NET_BENEFIT_DENSITY",
    "log-retention": "RABNB_COMPACT_ADVANTAGE_V30_SPLIT_LOG_RETENTION_DENSITY",
}
BIAS_SPLIT_HEADERS = {
    "log-retention": "RABNB_COMPACT_ADVANTAGE_V31_BIAS_SPLIT_LOG_RETENTION_DENSITY",
}
MONOTONE_TOLERANCE_HEADERS = {
    "log-retention": "RABNB_COMPACT_ADVANTAGE_V32_MONOTONE_TOLERANCE_SPLIT_LOG_RETENTION_DENSITY",
}
FEATURE_NAMES = [
    "normalized_consecutive_failures",
    "cumulative_deletion_ratio",
    "remaining_vertex_fraction",
    "k_neighborhood_density",
]
V12_VARIANT = {"failure_scale": "unit", "third_feature": "remaining_fraction"}


def trace_outcome(trace, advantage: np.ndarray, reward: str,
                  penalty_weight: float) -> tuple[float, float, float]:
    scores = trace.features @ advantage[:4]
    if len(advantage) == 5:
        scores = scores + advantage[4]
    decisions = scores > 0.0
    if np.any(decisions):
        index = int(np.argmax(decisions))
        deletion_fraction = trace.deleted[index] / trace.full_deleted if trace.full_deleted else 1.0
        saved_fraction = (trace.total_checks - trace.checked[index]) / max(1, trace.total_checks)
    else:
        deletion_fraction, saved_fraction = 1.0, 0.0
    if reward == "log-retention":
        utility = (deletion_fraction * saved_fraction +
                   math.log(max(deletion_fraction, np.finfo(np.float64).tiny)))
    elif reward == "net-benefit":
        utility = deletion_fraction * saved_fraction - (1.0 - deletion_fraction)
    else:
        utility = saved_fraction - penalty_weight * max(0.0, 0.9 - deletion_fraction)
    return utility, deletion_fraction, saved_fraction


def evaluate(traces, advantage: np.ndarray, reward: str,
             penalty_weight: float) -> dict[str, float | int]:
    outcomes = [trace_outcome(trace, advantage, reward, penalty_weight) for trace in traces]
    utilities = [outcome[0] for outcome in outcomes]
    deletion = [outcome[1] for outcome in outcomes]
    saved = [outcome[2] for outcome in outcomes]
    return {
        "traces": len(traces),
        "at_least_90_percent_deletion": int(sum(value >= 0.9 for value in deletion)),
        "mean_deletion_fraction": float(np.mean(deletion)),
        "mean_saved_check_fraction": float(np.mean(saved)),
        "mean_shortfall_below_90": float(np.mean([max(0.0, 0.9 - value) for value in deletion])),
        "mean_utility": float(np.mean(utilities)),
    }


def optimize(traces, reward: str, penalty_weight: float, seed: int, max_iterations: int,
             population_size: int, initial: np.ndarray,
             monotone_tolerance: bool = False) -> tuple[np.ndarray, dict[str, object]]:
    evaluations = 0

    def objective(advantage: np.ndarray) -> float:
        nonlocal evaluations
        evaluations += 1
        return -sum(trace_outcome(trace, advantage, reward, penalty_weight)[0]
                    for trace in traces) / len(traces)

    bounds = ([(0.0, 1.0), (-1.0, 0.0), (-1.0, 0.0), (-1.0, 1.0), (-1.0, 1.0)]
              if monotone_tolerance else [(-1.0, 1.0)] * len(initial))
    result = differential_evolution(
        objective,
        bounds=bounds,
        seed=seed,
        maxiter=max_iterations,
        popsize=population_size,
        polish=False,
        updating="immediate",
        workers=1,
        x0=np.clip(initial, -1.0, 1.0),
        tol=1e-6,
        atol=1e-8,
    )
    advantage = np.asarray(result.x, dtype=np.float64)
    scale = np.max(np.abs(advantage))
    if scale:
        advantage /= scale
    details = {
        "evaluations": evaluations,
        "iterations": int(result.nit),
        "optimizer_objective": float(-result.fun),
        "scipy_converged": bool(result.success),
        "budget_exhausted": int(result.nit) >= max_iterations,
        "message": str(result.message),
    }
    return advantage, details


def graph_split(graph: str, seed: int) -> str:
    bucket = int.from_bytes(hashlib.sha256(f"{seed}:{graph}".encode()).digest()[:8], "big") % 100
    if bucket < 70:
        return "train"
    if bucket < 85:
        return "validation"
    return "test"


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--manifest", type=Path, action="append", required=True,
                        help="trace manifest; repeat to merge independently collected datasets")
    parser.add_argument("--baseline-model", type=Path, required=True)
    parser.add_argument("--out-dir", type=Path, required=True)
    parser.add_argument("--penalty-weight", type=float, default=2.0)
    parser.add_argument("--reward", choices=HEADERS, default="soft90")
    parser.add_argument("--seed", type=int, default=20260718)
    parser.add_argument("--max-iterations", type=int, default=80)
    parser.add_argument("--population-size", type=int, default=12)
    parser.add_argument("--restarts", type=int, default=3)
    parser.add_argument("--with-bias", action="store_true",
                        help="fit a fifth intercept parameter in the STOP advantage")
    parser.add_argument("--monotone-tolerance", action="store_true",
                        help="with bias, constrain deletion and remaining-fraction STOP advantages "
                             "to be non-positive and retain only candidates no worse than V30 on validation")
    parser.add_argument("--legacy-all-data", action="store_true",
                        help="reproduce V25-V27 without train/validation/test separation")
    args = parser.parse_args()

    baseline_rows = {}
    for line in args.baseline_model.read_text(encoding="utf-8").splitlines()[1:]:
        fields = line.split()
        values = np.asarray([float(value) for value in fields[1:]], dtype=np.float64)
        baseline_rows[int(fields[0])] = values[:4] - values[4:]
    if args.with_bias and args.reward not in BIAS_SPLIT_HEADERS:
        raise SystemExit("the biased V31 serialization currently supports --reward log-retention only")
    if args.monotone_tolerance and not args.with_bias:
        raise SystemExit("--monotone-tolerance requires --with-bias")
    entries = []
    seen_entries = set()
    for manifest in args.manifest:
        for entry in completed_traces(manifest, Path.cwd()):
            identity = (entry[0], entry[1])
            if identity not in seen_entries:
                entries.append(entry)
                seen_entries.add(identity)
    traces = [trace for graph, k, path, bound in entries
              if (trace := read_trace(path, graph, k, V12_VARIANT,
                                      args.penalty_weight, bound)) is not None]
    if not traces:
        raise SystemExit("no completed V3 traces found")

    header = (HEADERS[args.reward] if args.legacy_all_data else
              MONOTONE_TOLERANCE_HEADERS[args.reward] if args.monotone_tolerance else
              BIAS_SPLIT_HEADERS[args.reward] if args.with_bias else SPLIT_HEADERS[args.reward])
    report: dict[str, object] = {
        "header": header,
        "feature_names": FEATURE_NAMES,
        "manifests": [f"manifest-{index}.csv" for index, _ in enumerate(args.manifest, 1)],
        "penalty_weight": args.penalty_weight if args.reward == "soft90" else None,
        "reward": args.reward,
        "objective": "maximize exact mean first-STOP trace utility",
        "utility": (
            "deletion_fraction * saved_check_fraction + log(deletion_fraction)"
            if args.reward == "log-retention" else
            "deletion_fraction * saved_check_fraction - (1 - deletion_fraction)"
            if args.reward == "net-benefit" else
            "saved_check_fraction - penalty_weight * max(0, 0.9 - deletion_fraction)"
        ),
        "optimizer": ("deterministic-seed differential evolution over a sign-constrained five-dimensional "
                      "linear STOP advantage with an intercept" if args.monotone_tolerance else
                      "deterministic-seed differential evolution over the five-dimensional "
                      "linear STOP advantage with an intercept" if args.with_bias else
                      "deterministic-seed differential evolution over the four-dimensional Q advantage"),
        "max_iterations": args.max_iterations,
        "population_size": args.population_size,
        "restarts": args.restarts,
        "seed": args.seed,
        "split": ("all traces used for legacy fitting" if args.legacy_all_data else
                  "graph-level deterministic 70/15/15 train/validation/test"),
        "selection": ("training objective" if args.legacy_all_data else
                      "highest validation utility among candidates no worse than V30 in validation "
                      "retention and 90-percent coverage" if args.monotone_tolerance else
                      "highest validation utility; test is never used for selection"),
        "model_semantics": (("five-parameter linear STOP advantage (four features plus an intercept), with "
                             "non-positive deletion-ratio and remaining-fraction STOP advantages; "
                             "V30 is an explicit feasible validation baseline") if args.monotone_tolerance else
                            ("five-parameter linear STOP advantage (four features plus an intercept) "
                             "serialized as symmetric STOP/CONTINUE weights; these are not independently "
                             "fitted Q values") if args.with_bias else
                            ("four-parameter linear STOP advantage serialized as symmetric "
                             "STOP/CONTINUE weights; these are not independently fitted Q values")),
        "models": {},
    }
    model_rows = []
    for k in (2, 3, 4):
        k_traces = [trace for trace in traces if trace.k == k]
        split_traces = ({"train": k_traces, "validation": k_traces, "test": k_traces}
                        if args.legacy_all_data else
                        {name: [trace for trace in k_traces if graph_split(trace.graph, args.seed) == name]
                         for name in ("train", "validation", "test")})
        if any(not subset for subset in split_traces.values()):
            raise SystemExit(f"k={k} has an empty train/validation/test split")
        baseline = baseline_rows[k]
        baseline /= max(1.0, np.max(np.abs(baseline)))
        if args.with_bias:
            baseline = np.concatenate((baseline, np.zeros(1, dtype=np.float64)))
        candidates = []
        restart_reports = []
        restart_count = 1 if args.legacy_all_data else args.restarts
        for restart in range(restart_count):
            advantage, optimizer_report = optimize(
                split_traces["train"], args.reward, args.penalty_weight,
                args.seed + 1000 * k + restart, args.max_iterations,
                args.population_size, baseline, args.monotone_tolerance,
            )
            validation = evaluate(split_traces["validation"], advantage,
                                  args.reward, args.penalty_weight)
            restart_reports.append({
                "restart": restart,
                "validation": validation,
                "advantage_weights": advantage.tolist(),
                "optimizer_report": optimizer_report,
            })
            candidates.append((validation["mean_utility"], validation["mean_deletion_fraction"],
                               advantage, optimizer_report, validation, restart))
        baseline_validation = evaluate(split_traces["validation"], baseline, args.reward, args.penalty_weight)
        if args.monotone_tolerance:
            candidates.append((baseline_validation["mean_utility"], baseline_validation["mean_deletion_fraction"],
                               baseline, {"message": "V30 baseline candidate"}, baseline_validation, "baseline_v30"))
            feasible = [candidate for candidate in candidates
                        if (candidate[4]["mean_deletion_fraction"] >=
                            baseline_validation["mean_deletion_fraction"] - 1e-12 and
                            candidate[4]["at_least_90_percent_deletion"] >=
                            baseline_validation["at_least_90_percent_deletion"] and
                            candidate[4]["mean_shortfall_below_90"] <=
                            baseline_validation["mean_shortfall_below_90"] + 1e-12)]
            _utility, _deletion, advantage, optimizer_report, validation, selected_restart = max(
                feasible, key=lambda candidate: (candidate[0], candidate[1]))
        else:
            _utility, _deletion, advantage, optimizer_report, validation, selected_restart = max(
                candidates, key=lambda candidate: (candidate[0], candidate[1]))
        stop, cont = 0.5 * advantage, -0.5 * advantage
        model_rows.append((k, stop, cont))
        report["models"][str(k)] = {
            "split_counts": {name: len(subset) for name, subset in split_traces.items()},
            "baseline_v12": {
                name: evaluate(subset, baseline, args.reward, args.penalty_weight)
                for name, subset in split_traces.items()
            },
            "policy_level_model": {
                "train": evaluate(split_traces["train"], advantage, args.reward, args.penalty_weight),
                "validation": validation,
                "test": evaluate(split_traces["test"], advantage, args.reward, args.penalty_weight),
            },
            "advantage_weights": advantage.tolist(),
            "stop_weights": stop.tolist(),
            "continue_weights": cont.tolist(),
            "optimizer_report": optimizer_report,
            "selected_restart": selected_restart,
            "restart_reports": restart_reports,
        }

    args.out_dir.mkdir(parents=True, exist_ok=True)
    with (args.out_dir / "model.txt").open("w", encoding="utf-8") as stream:
        stream.write(header + "\n")
        for k, stop, cont in model_rows:
            stream.write(str(k) + "".join(f" {value:.17g}" for value in [*stop, *cont]) + "\n")
    (args.out_dir / "training_report.json").write_text(
        json.dumps(report, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    print(json.dumps(report, indent=2, sort_keys=True))


if __name__ == "__main__":
    try:
        main()
    except (KeyboardInterrupt, SystemExit):
        raise
    except Exception as exc:
        raise SystemExit(f"error: {type(exc).__name__}") from None
