"""Bounded, fold-matched TIA sensitivity analysis after the frozen pilot."""

import argparse
import csv
import hashlib
import json
import os
from datetime import datetime, timezone
from pathlib import Path
from time import perf_counter, sleep
import warnings

import numpy as np
from sklearn.base import BaseEstimator, TransformerMixin
from sklearn.exceptions import ConvergenceWarning
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import average_precision_score, brier_score_loss, roc_auc_score
from sklearn.model_selection import GridSearchCV, StratifiedKFold
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import FunctionTransformer, StandardScaler
from threadpoolctl import threadpool_limits

from run_tia_benchmark import C_VALUES, OUTER_SEEDS, calibration, log_progress, metrics, read_study, write_json


FLOOR = 1e-3
TITLE = "TIA 预处理与稀疏模型敏感性"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def log_floor(features):
    return np.log(np.maximum(features, FLOOR))


class TrainingPercentiles(TransformerMixin, BaseEstimator):
    def fit(self, features, y=None):
        self.reference_ = np.sort(np.maximum(features, FLOOR), axis=0)
        return self

    def transform(self, features):
        clipped = np.maximum(features, FLOOR)
        scores = np.empty_like(clipped)
        for index, reference in enumerate(self.reference_.T):
            low = np.searchsorted(reference, clipped[:, index], side="left")
            high = np.searchsorted(reference, clipped[:, index], side="right")
            scores[:, index] = (0.5 * (low + high) + 0.5) / (len(reference) + 1)
        return scores


def dashboard(path, state, detail):
    if path is None:
        return
    pending = path.with_suffix(f".{os.getpid()}.tmp")
    for attempt in range(4):
        try:
            snapshot = json.loads(path.read_text(encoding="utf-8-sig"))
            snapshot["updated_at"] = datetime.now(timezone.utc).isoformat()
            tasks = [row for row in snapshot["tasks"] if row.get("title") != TITLE]
            tasks.append({"title": TITLE, "state": state, "detail": detail})
            snapshot["tasks"] = tasks
            pending.write_text(json.dumps(snapshot, ensure_ascii=False, indent=2), encoding="utf-8")
            os.replace(pending, path)
            return
        except (PermissionError, json.JSONDecodeError):
            sleep(0.1 * (attempt + 1))
    print("Dashboard update could not be written; per-stage events are available.", flush=True)


def within_fold_auc(y, p, partitions):
    numerator = denominator = 0
    for subset in partitions:
        positive = p[subset[y[subset] == 1]]
        negative = np.sort(p[subset[y[subset] == 0]])
        low = np.searchsorted(negative, positive, side="left")
        high = np.searchsorted(negative, positive, side="right")
        numerator += (0.5 * (low + high)).sum()
        denominator += len(positive) * len(negative)
    return float(numerator / denominator)


def paired_intervals(y, base, alternate, partitions):
    groups = [part[y[part] == label] for part in partitions for label in (0, 1)]
    generator = np.random.default_rng(44963)
    differences = []
    for _ in range(1000):
        groups_sampled = [generator.choice(g, size=len(g), replace=True) for g in groups]
        resampled_folds = [np.concatenate(groups_sampled[i:i + 2]) for i in range(0, len(groups_sampled), 2)]
        idx = np.concatenate(resampled_folds)
        differences.append([
            within_fold_auc(y, alternate, resampled_folds) - within_fold_auc(y, base, resampled_folds),
            roc_auc_score(y[idx], alternate[idx]) - roc_auc_score(y[idx], base[idx]),
            average_precision_score(y[idx], alternate[idx]) - average_precision_score(y[idx], base[idx]),
            brier_score_loss(y[idx], alternate[idx]) - brier_score_loss(y[idx], base[idx]),
        ])
    keys = ("within_fold_auroc", "pooled_auroc", "average_precision", "brier")
    return dict(zip(keys, np.quantile(differences, [0.025, 0.975], axis=0).T.tolist()))


def run(data, pilot, out, status):
    started = perf_counter()
    ids, y, x = read_study(data)
    original_files = [data, pilot / "protocol.json", pilot / "report.json", pilot / "oof_predictions.csv"]
    old_freeze = json.loads((pilot / "audit_freeze.json").read_text(encoding="utf-8"))
    frozen = {str(p.resolve()): sha(p) for p in original_files}
    if old_freeze["status"] != "passed" or any(old_freeze["sha256"].get(k) != v for k, v in frozen.items()):
        raise ValueError("The pilot or input fails the existing integrity freeze.")
    with (pilot / "oof_predictions.csv").open(newline="", encoding="utf-8") as handle:
        saved = {(int(row["seed"]), row["public_sample_id"]): row for row in csv.DictReader(handle)}
    old_results = json.loads((pilot / "report.json").read_text(encoding="utf-8"))
    old_metrics = {r["seed"]: r for r in (old_results["primary"], *old_results["repeat_splits"])}
    ridge_grid = {"logisticregression__C": C_VALUES}
    models = {
        "floored_log_ridge": (make_pipeline(FunctionTransformer(log_floor), StandardScaler(),
                                            LogisticRegression(max_iter=2000)), ridge_grid),
        "floored_percentile_ridge": (make_pipeline(TrainingPercentiles(), StandardScaler(),
                                                   LogisticRegression(max_iter=2000)), ridge_grid),
        "floored_log_elastic_net": (make_pipeline(FunctionTransformer(log_floor), StandardScaler(),
                                                  LogisticRegression(solver="saga", l1_ratio=0.5, max_iter=10000,
                                                                     tol=1e-3, random_state=731)),
                                    {"logisticregression__C": [0.01, 0.03, 0.1, 0.3, 1.0]}),
    }
    # Explicit penalty required by scikit-learn versions prior to the l1_ratio API change.
    models["floored_log_elastic_net"][0].set_params(logisticregression__penalty="elasticnet")
    out.mkdir(exist_ok=False)
    events = out / "progress.jsonl"
    write_json(out / "protocol.json", {
        "scope": "Same-cohort post hoc sensitivity after the frozen pilot; report all three models and all split seeds.",
        "outer_seeds": OUTER_SEEDS, "primary_seed": OUTER_SEEDS[0],
        "floor": FLOOR, "floor_rationale": "Inside the observed gap in released abundances. Assay LOQ is unverified.",
        "inner_scoring": "Negative log loss, four stratified inner folds.",
        "ridge_C": C_VALUES, "elastic_net_C": [0.01, 0.03, 0.1, 0.3, 1.0], "elastic_net_l1_ratio": 0.5,
        "primary_comparison": "Within-fold AUROC weighted by case-control pairs, with AP, Brier and calibration.",
        "uncertainty": "Paired participant bootstrap within fold and outcome on fixed primary held-out predictions; no refitting.",
        "frozen_input_hashes": frozen,
    })
    records, predictions, intervals = [], [], {}
    baseline = "frozen_log_ridge"
    dashboard(status, "计算中", "按原五组划分运行三个敏感性模型，保留原冻结岭回归作基准。")
    try:
        for repeat, seed in enumerate(OUTER_SEEDS, start=1):
            rows = [saved[(seed, i)] for i in ids]
            assert np.array_equal(y, np.array([int(row["SR"]) for row in rows]))
            original_folds = np.array([int(row["outer_fold"]) for row in rows])
            ref = np.array([float(row["reference_probability"]) for row in rows])
            scores = {baseline: np.array([float(row["probability"]) for row in rows])}
            scores.update({name: np.full(len(y), np.nan) for name in models})
            selected = {name: [] for name in models}
            partitions = []
            outer = StratifiedKFold(n_splits=5, shuffle=True, random_state=seed)
            for fold, (train, test) in enumerate(outer.split(x, y), start=1):
                assert np.array_equal(test, np.flatnonzero(original_folds == fold))
                assert np.allclose(ref[test], y[train].mean())
                partitions.append(test)
                inner = StratifiedKFold(n_splits=4, shuffle=True, random_state=seed + fold)
                for name, (estimator, grid) in models.items():
                    search = GridSearchCV(estimator, grid, cv=inner, scoring="neg_log_loss", n_jobs=1, error_score="raise")
                    with warnings.catch_warnings():
                        warnings.simplefilter("error", ConvergenceWarning)
                        search.fit(x[train], y[train])
                    scores[name][test] = search.predict_proba(x[test])[:, 1]
                    selected[name].append(search.best_params_["logisticregression__C"])
            for name, score in scores.items():
                assert np.isfinite(score).all()
                row = {"model": name, "seed": seed, **metrics(y, score, ref),
                       "within_fold_auroc": within_fold_auc(y, score, partitions), "chosen_C": selected.get(name)}
                if np.ptp(score) > 1e-12:
                    row.update(calibration(y, score))
                if name == baseline:
                    assert all(np.isclose(row[key], old_metrics[seed][key], atol=1e-12)
                               for key in ("auroc", "average_precision", "brier"))
                records.append(row)
                predictions.extend(zip([seed] * len(ids), [name] * len(ids), ids, y, original_folds, score))
                if repeat == 1 and name != baseline:
                    intervals[name] = paired_intervals(y, scores[baseline], score, partitions)
            log_progress(events, "repeat_complete", completed=repeat, total=len(OUTER_SEEDS))
            dashboard(status, "计算中", f"完成 {repeat}/{len(OUTER_SEEDS)} 组固定划分，继续核验并保留全部结果。")
        report = out / "report.json"
        write_json(report, {"participants": len(ids), "events": int(y.sum()), "results": records,
                            "primary_fixed_prediction_paired_95_intervals": intervals,
                            "low_values": {"n_below_floor": int((x < FLOOR).sum()), "n_values": int(x.size),
                                           "max_below": float(x[x < FLOOR].max()), "min_above": float(x[x >= FLOOR].min())},
                            "elapsed_seconds": round(perf_counter() - started, 2)})
        output = out / "oof_predictions.csv"
        with output.open("x", encoding="utf-8", newline="") as handle:
            writer = csv.writer(handle)
            writer.writerow(["seed", "model", "public_sample_id", "SR", "outer_fold", "probability"])
            writer.writerows(predictions)
        with output.open(newline="", encoding="utf-8") as handle:
            rows = list(csv.DictReader(handle))
        n_models = len(models) + 1
        assert len(records) == n_models * len(OUTER_SEEDS)
        assert len({(r['seed'], r['model'], r['public_sample_id']) for r in rows}) == len(rows) == len(ids) * len(records)
        assert {str(p.resolve()): sha(p) for p in original_files} == frozen
        log_progress(events, "complete", model_repeat_records=len(records), heldout_predictions=len(rows))
        paths = [Path(__file__), report, output, events, out / "protocol.json"]
        write_json(out / "audit_freeze.json", {"status": "passed", "sha256": {str(p.resolve()): sha(p) for p in paths}})
        dashboard(status, "已核验冻结", "五组划分和三个敏感性模型全部完成。仅为同队列复评，待临床字段和独立验证。")
    except Exception as error:
        log_progress(events, "failed", error_type=type(error).__name__, error=str(error))
        dashboard(status, "需检查", "本轮未冻结，请查看本地运行日志。")
        raise


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", required=True, type=Path)
    parser.add_argument("--pilot", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--status", type=Path)
    args = parser.parse_args()
    with threadpool_limits(limits=1):
        run(args.data, args.pilot, args.out, args.status)
