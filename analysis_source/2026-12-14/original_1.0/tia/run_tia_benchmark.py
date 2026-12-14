"""Internal benchmark on the public Purroy et al. TIA supplement (DOI 10.1038/s41598-023-40838-7)."""

import argparse
import csv
import hashlib
import json
import platform
from datetime import datetime, timezone
from pathlib import Path
from time import perf_counter

import numpy as np
import scipy
import sklearn
from scipy.optimize import brentq, minimize
from scipy.special import expit, logit
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import average_precision_score, brier_score_loss, roc_auc_score
from sklearn.model_selection import GridSearchCV, StratifiedKFold
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import FunctionTransformer, StandardScaler
from threadpoolctl import threadpool_limits


SOURCE_SHA256 = "dd2885635082587c8fefb74c8075a70045eb2ec3d3e70171fe91da4131ed60b8"
FEATURES = [f"Mb{number}" for number in range(1, 153)]
OUTER_SEEDS = [731, 1381, 2099, 2927, 3529]
C_VALUES = [0.0001, 0.001, 0.01, 0.1, 1.0]
BOOTSTRAP_REPEATS = 2000


def write_json(path, value):
    with path.open("x", encoding="utf-8") as handle:
        json.dump(value, handle, indent=2, allow_nan=False)
        handle.write("\n")


def log_progress(path, stage, **details):
    record = {"time_utc": datetime.now(timezone.utc).isoformat(), "stage": stage, **details}
    with path.open("a", encoding="utf-8") as handle:
        handle.write(json.dumps(record, allow_nan=False) + "\n")
    print(json.dumps(record), flush=True)


def read_study(path):
    if hashlib.sha256(path.read_bytes()).hexdigest() != SOURCE_SHA256:
        raise ValueError("The source SHA-256 differs from the verified public supplement.")
    with path.open(encoding="utf-8-sig", newline="") as handle:
        header, mass, retention, *records = csv.reader(handle)
    if header != ["", "SR", *FEATURES] or mass[:2] != ["Mass", ""] or retention[:2] != ["RT", ""]:
        raise ValueError("Unexpected feature or metadata schema.")
    if len(records) != 452 or any(len(row) != len(header) for row in records):
        raise ValueError("Unexpected participant count or row width.")
    ids = [row[0] for row in records]
    if len(set(ids)) != len(ids) or any(not value.startswith("Sample ") for value in ids):
        raise ValueError("Sample identifiers are incomplete or duplicated.")
    if any(row[1] not in {"0", "1"} for row in records):
        raise ValueError("Unexpected recurrence label.")
    labels = np.array([int(row[1]) for row in records])
    features = np.array([row[2:] for row in records], dtype=float)
    if labels.sum() != 37 or not np.isfinite(features).all() or (features <= 0).any():
        raise ValueError("Outcome counts or feature values fail the expected study checks.")
    if len(np.unique(features, axis=0)) != len(ids) or (features.std(axis=0) == 0).any():
        raise ValueError("The study matrix has duplicated rows or constant features.")
    return ids, labels, features


def calibration(labels, probabilities):
    score = logit(np.clip(probabilities, 1e-12, 1 - 1e-12))
    intercept = brentq(lambda offset: np.mean(expit(score + offset)) - labels.mean(), -100, 100)

    def objective(parameters):
        logits = parameters[0] + parameters[1] * score
        residual = expit(logits) - labels
        loss = np.mean(np.logaddexp(0, logits) - labels * logits)
        return loss, np.array([residual.mean(), np.mean(residual * score)])

    fit = minimize(objective, [intercept, 1.0], jac=True, method="BFGS", options={"gtol": 1e-9})
    if not fit.success and np.linalg.norm(fit.jac) > 1e-7:
        raise RuntimeError(f"Calibration regression failed: {fit.message}")
    return {
        "intercept_offset": float(intercept),
        "slope": float(fit.x[1]),
        "mean_predicted_probability": float(probabilities.mean()),
    }


def metrics(labels, probabilities, reference):
    brier = brier_score_loss(labels, probabilities)
    reference_brier = brier_score_loss(labels, reference)
    return {
        "auroc": roc_auc_score(labels, probabilities),
        "average_precision": average_precision_score(labels, probabilities),
        "no_skill_average_precision": float(labels.mean()),
        "brier": brier,
        "fold_prevalence_reference_brier": reference_brier,
        "delta_brier_vs_reference": brier - reference_brier,
    }


def bootstrap_intervals(labels, probabilities, reference):
    generator = np.random.default_rng(44963)
    samples = {key: [] for key in ("auroc", "average_precision", "brier", "delta_brier_vs_reference")}
    for _ in range(BOOTSTRAP_REPEATS):
        indices = generator.integers(len(labels), size=len(labels))
        y = labels[indices]
        if len(np.unique(y)) < 2:
            continue
        values = metrics(y, probabilities[indices], reference[indices])
        for key in samples:
            samples[key].append(values[key])
    return {key: np.quantile(values, [0.025, 0.975]).tolist() for key, values in samples.items()}


def run(source, out):
    out.mkdir(parents=False, exist_ok=False)
    events = out / "progress.jsonl"
    start = perf_counter()
    write_json(out / "protocol.json", {
        "data_file": str(source.resolve()),
        "source_sha256": SOURCE_SHA256,
        "source_doi": "10.1038/s41598-023-40838-7",
        "scope": "Internal binary feasibility after index TIA; 90-day endpoint defined in the source paper.",
        "estimator": "log then fold-fitted scaling then ridge logistic regression",
        "tuning": "Stratified four-fold inner CV, negative log loss, no class weighting",
        "inverse_penalties": C_VALUES,
        "evaluation": "Stratified five-fold outer CV, primary first seed, four repeat splits for stability",
        "outer_seeds": OUTER_SEEDS,
        "reference": "Prevalence of the outer training fold. AUROC 0.5 and AP equal to event rate for an uninformative constant ranking. Fold probabilities are used for reference Brier.",
        "uncertainty": "Percentile participant bootstrap of fixed primary OOF predictions. Does not refit models or account for CV training dependence.",
        "bootstrap_repeats": BOOTSTRAP_REPEATS,
        "versions": {"python": platform.python_version(), "numpy": np.__version__, "scipy": scipy.__version__, "sklearn": sklearn.__version__},
    })
    try:
        ids, labels, features = read_study(source)
        log_progress(events, "admission_passed", participants=len(ids), events=int(labels.sum()), features=features.shape[1])
        results = []
        predictions = []
        total_folds = len(OUTER_SEEDS) * 5
        fit_start = perf_counter()
        for repeat, seed in enumerate(OUTER_SEEDS, start=1):
            outer = StratifiedKFold(n_splits=5, shuffle=True, random_state=seed)
            probabilities = np.full(len(ids), np.nan)
            reference = np.full(len(ids), np.nan)
            fold_numbers = np.zeros(len(ids), dtype=int)
            selected = []
            for fold, (train, test) in enumerate(outer.split(features, labels), start=1):
                inner = StratifiedKFold(n_splits=4, shuffle=True, random_state=seed + fold)
                pipeline = make_pipeline(
                    FunctionTransformer(np.log), StandardScaler(),
                    LogisticRegression(solver="lbfgs", max_iter=2000),
                )
                search = GridSearchCV(
                    pipeline, {"logisticregression__C": C_VALUES}, cv=inner,
                    scoring="neg_log_loss", n_jobs=1, error_score="raise",
                )
                search.fit(features[train], labels[train])
                if np.intersect1d(train, test).size or fold_numbers[test].any():
                    raise ValueError("Outer validation fold has overlapping participants.")
                probabilities[test] = search.predict_proba(features[test])[:, 1]
                reference[test] = labels[train].mean()
                fold_numbers[test] = fold
                selected.append(search.best_params_["logisticregression__C"])
                completed = (repeat - 1) * 5 + fold
                fit_elapsed = perf_counter() - fit_start
                log_progress(events, "fold_complete", completed=completed, total=total_folds,
                             fit_elapsed_seconds=round(fit_elapsed, 2),
                             estimated_fit_seconds_remaining=round(fit_elapsed / completed * (total_folds - completed), 2))
            if not (np.isfinite(probabilities).all() and np.isfinite(reference).all() and (fold_numbers > 0).all()):
                raise ValueError("Some participants lack held-out predictions.")
            result = {"seed": seed, "selected_C": selected, **metrics(labels, probabilities, reference),
                      **calibration(labels, probabilities)}
            if repeat == 1:
                primary = (probabilities.copy(), reference.copy())
                result["calibration_bins"] = [
                    {"n": len(group), "events": int(labels[group].sum()),
                     "observed": float(labels[group].mean()), "predicted": float(probabilities[group].mean())}
                    for group in np.array_split(np.argsort(probabilities), 5)
                ]
            results.append(result)
            predictions.extend(zip([seed] * len(ids), ids, labels, fold_numbers, probabilities, reference))
        log_progress(events, "fixed_prediction_bootstrap_started", replicates=BOOTSTRAP_REPEATS)
        report = {
            "participants": len(ids), "features": features.shape[1], "events": int(labels.sum()),
            "primary": results[0], "primary_conditional_bootstrap_95_intervals": bootstrap_intervals(labels, *primary),
            "repeat_splits": results[1:], "outer_heldout_rows": len(predictions),
            "limitations": [
                "Single retrospective reuse of an existing TIA cohort with 37 events and publisher-defined exclusions.",
                "The release is already study-processed; cohort-wide upstream processing and exclusions cannot be rerun within splits.",
                "No clinical predictors, measured ApoB/TG, person-level event/censoring times or external cohort are in the file.",
                "The 152 LC-MS features have release IDs and mass/retention metadata; the project NMR candidates are not represented as a verified match.",
                "No clinical threshold or net benefit was estimated. Results describe internal feasibility and cannot establish clinical utility.",
            ],
            "elapsed_seconds": round(perf_counter() - start, 2),
        }
        with (out / "oof_predictions.csv").open("x", encoding="utf-8", newline="") as handle:
            writer = csv.writer(handle)
            writer.writerow(["seed", "public_sample_id", "SR", "outer_fold", "probability", "reference_probability"])
            writer.writerows(predictions)
        write_json(out / "report.json", report)
        log_progress(events, "complete", elapsed_seconds=report["elapsed_seconds"])
    except Exception as error:
        log_progress(events, "failed", error_type=type(error).__name__, error=str(error))
        raise


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    arguments = parser.parse_args()
    with threadpool_limits(limits=1):
        run(arguments.data, arguments.out)
