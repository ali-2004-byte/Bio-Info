"""Evaluate EGFR target mutation prediction in resected stage I–III GSE72094 tumours."""

import argparse
from collections import Counter
import csv
import gzip
from hashlib import file_digest
import json
from math import ceil
from pathlib import Path
import re

import numpy as np
from joblib import parallel_backend
from sklearn.decomposition import PCA
from sklearn.ensemble import RandomForestClassifier
from sklearn.feature_selection import SelectKBest
from sklearn.impute import SimpleImputer
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import (average_precision_score, brier_score_loss, confusion_matrix,
                             precision_recall_curve, roc_auc_score)
from sklearn.model_selection import GridSearchCV, RepeatedStratifiedKFold, StratifiedKFold
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from threadpoolctl import threadpool_limits

from fetch_geo import MATRIX, MATRIX_URL, PLATFORM, PLATFORM_URL


STAGES = {"1": "I", "1A": "I", "1B": "I", "2A": "II", "2B": "II", "3": "III",
          "3A": "III", "3B": "III"}
MODEL_NAMES = ("egfr_only", "pca_logistic", "elastic_net", "random_forest")
REPEATS = 5
FOLDS = 3
THRESHOLD = 0.5
SEED = 72094


def read_geo_metadata(matrix):
    columns = None
    titles = None
    attributes = []
    for line in matrix:
        if line.strip() == "!series_matrix_table_begin":
            break
        if line.startswith(("!Sample_geo_accession\t", "!Sample_title\t", "!Sample_characteristics_ch1\t")):
            name, *values = next(csv.reader([line], delimiter="\t"))
            if name == "!Sample_geo_accession":
                columns = values
            elif name == "!Sample_title":
                titles = values
            else:
                attributes.append(values)
    if not columns or not titles or len(titles) != len(columns) or any(len(row) != len(columns) for row in attributes):
        raise ValueError("The GEO sample metadata columns are inconsistent")
    if len(set(columns)) != len(columns):
        raise ValueError("The sample list contains duplicate accessions")
    samples = []
    for accession, title, entries in zip(columns, titles, zip(*attributes)):
        metadata = {"gsm": accession, "title": title}
        for entry in entries:
            key, separator, value = entry.partition(":")
            if separator:
                metadata[key.casefold()] = value.strip()
        samples.append(metadata)
    return samples


def sample_metadata(matrix):
    samples = []
    for metadata in read_geo_metadata(matrix):
        stage = STAGES.get(metadata["stage"], "")
        label = classify_sample(stage, metadata["egfr_status"], metadata.get("egfr_aa_mut", ""))
        samples.append({"gsm": metadata["gsm"], "patient_id": metadata["patient_id"],
                        "source_stage": metadata["stage"], "stage": stage,
                        "source_egfr_status": metadata["egfr_status"],
                        "source_egfr_variant": metadata.get("egfr_aa_mut", ""), "audit_label": label})
    if len({row["patient_id"] for row in samples}) != len(samples):
        raise ValueError("The sample list contains duplicate patients")
    return samples


def classify_sample(stage, egfr_status, variant):
    if not stage:
        return "stage_not_I_II_III"
    if egfr_status == "WT" and not variant:
        return "wild_type"
    if egfr_status != "Mut":
        return "unresolved_status"
    if variant == "L858LR":
        return "L858R"
    deletion = re.fullmatch(r"del[A-Z](\d+)-[A-Z](\d+)", variant)
    if deletion:
        start, end = (int(position) for position in deletion.groups())
        if 746 <= start < end <= 753:
            return "exon_19_deletion"
    return "other_or_compound_egfr"


def us_probe_annotations(source):
    with (source / PLATFORM).open(encoding="utf-8", newline="") as handle:
        return {row["ID"]: int(row["EntrezGeneID"]) for row in csv.DictReader(handle, delimiter="\t")
                if row["EntrezGeneID"].isdigit()}


def read_expression_table(matrix, accessions, eligible, annotations):
    if next(csv.reader([next(matrix)], delimiter="\t")) != ["ID_REF", *accessions]:
        raise ValueError("Expression columns and sample metadata do not match")
    genes = sorted(set(annotations.values()))
    gene_indexes = {gene: index for index, gene in enumerate(genes)}
    found_probes = Counter()
    sums = np.zeros((len(genes), int(eligible.sum())), dtype=np.float64)
    counts = np.zeros_like(sums, dtype=np.uint16)
    for line in matrix:
        if line.strip() == "!series_matrix_table_end":
            break
        probe, _, content = line.partition("\t")
        probe = probe.strip('"')
        if probe not in annotations:
            continue
        gene = annotations[probe]
        index = gene_indexes[gene]
        fields = content.rstrip("\r\n").split("\t")
        if len(fields) != len(accessions):
            raise ValueError(f"Expression row width mismatch for {probe}")
        values = np.array([float(value) if value not in {"", "null", "NA"} else np.nan for value in fields])[eligible]
        present = np.isfinite(values)
        sums[index, present] += values[present]
        counts[index, present] += 1
        found_probes[gene] += 1
    else:
        raise ValueError("The GEO expression matrix is truncated")
    data = np.full_like(sums, np.nan)
    np.divide(sums, counts, where=counts > 0, out=data)
    return np.asarray(genes), data.T, found_probes


def load_expression(source):
    annotations = us_probe_annotations(source)
    with gzip.open(source / MATRIX, "rt", encoding="utf-8", newline="") as matrix:
        samples = sample_metadata(matrix)
        eligible = np.array([row["audit_label"] in {"wild_type", "L858R", "exon_19_deletion"} for row in samples])
        genes, data, found_probes = read_expression_table(matrix, [row["gsm"] for row in samples], eligible,
                                                          annotations)
    observed_genes = np.isfinite(data).any(axis=0)
    gene_array = genes[observed_genes]
    egfr_column = np.flatnonzero(gene_array == 1956)
    if len(egfr_column) != 1:
        raise ValueError("EGFR expression was not mapped to one gene column")
    return samples, data[:, observed_genes], int(egfr_column[0]), found_probes[1956]


def variance_scores(data, _labels):
    return np.var(data, axis=0)


def fit_model(name, expression, target, inner):
    logistic = LogisticRegression(solver="lbfgs", max_iter=1000)
    variance = SelectKBest(variance_scores, k=500)
    regularization = {"logisticregression__C": [0.1, 1.0, 10.0]}
    steps = {
        "egfr_only": (StandardScaler(), logistic),
        "pca_logistic": (variance, StandardScaler(),
                         PCA(n_components=5, svd_solver="randomized", random_state=SEED), logistic),
        "elastic_net": (variance, StandardScaler(), LogisticRegression(
            penalty="elasticnet", solver="saga", max_iter=4000, tol=1e-3, random_state=SEED)),
        "random_forest": (variance, RandomForestClassifier(n_estimators=120, random_state=SEED, n_jobs=1)),
    }
    grids = {
        "egfr_only": regularization,
        "pca_logistic": regularization,
        "elastic_net": {"logisticregression__C": [0.02, 0.1, 0.5],
                        "logisticregression__l1_ratio": [0.25, 0.75]},
        "random_forest": {"randomforestclassifier__max_depth": [3, 5],
                          "randomforestclassifier__min_samples_leaf": [5, 10]},
    }
    model = make_pipeline(SimpleImputer(strategy="median", keep_empty_features=True), *steps[name])
    jobs = 4 if name in {"elastic_net", "random_forest"} else 1
    grid = GridSearchCV(model, grids[name], cv=inner,
                        scoring="average_precision", error_score="raise", n_jobs=jobs, pre_dispatch=jobs)
    with parallel_backend("threading"):
        return grid.fit(expression, target)


def cross_validate(expression, egfr_column, target):
    egfr_expression = expression[:, [egfr_column]]
    predictions = {name: np.full((REPEATS, len(target)), np.nan) for name in ("prevalence", *MODEL_NAMES)}
    fold_ids = np.zeros((REPEATS, len(target)), dtype=int)
    splitter = RepeatedStratifiedKFold(n_splits=FOLDS, n_repeats=REPEATS, random_state=SEED)
    for index, (train, test) in enumerate(splitter.split(expression, target)):
        repeat, fold = divmod(index, FOLDS)
        fold_ids[repeat, test] = fold + 1
        predictions["prevalence"][repeat, test] = target[train].mean()
        inner = StratifiedKFold(n_splits=FOLDS, shuffle=True, random_state=SEED + index)
        for name in MODEL_NAMES:
            features = egfr_expression if name == "egfr_only" else expression
            grid = fit_model(name, features[train], target[train], inner)
            predictions[name][repeat, test] = grid.predict_proba(features[test])[:, 1]
        print(f"Finished outer repeat {repeat + 1}, fold {fold + 1}", flush=True)
    if not np.all(fold_ids > 0) or any(not np.isfinite(values).all() for values in predictions.values()):
        raise ValueError("Missing out-of-fold predictions")
    return {name: values.mean(axis=0) for name, values in predictions.items()}, fold_ids


def metrics(target, predictions):
    result = {}
    for name, probability in predictions.items():
        tn, fp, fn, tp = confusion_matrix(target, probability >= THRESHOLD, labels=[0, 1]).ravel()
        result[name] = {
            "auroc": 0.5 if name == "prevalence" else float(roc_auc_score(target, probability)),
            "average_precision": float(target.mean() if name == "prevalence" else
                                       average_precision_score(target, probability)),
            "brier": float(brier_score_loss(target, probability)),
            "true_positive": int(tp), "false_positive": int(fp), "false_negative": int(fn), "true_negative": int(tn),
            "sensitivity": float(tp / (tp + fn)), "specificity": float(tn / (tn + fp)),
        }
    return result


def bootstrap_interval(target, predictions, iterations=1000):
    rng = np.random.default_rng(SEED)
    positive = np.flatnonzero(target)
    negative = np.flatnonzero(1 - target)
    scores = {"auroc": roc_auc_score, "average_precision": average_precision_score, "brier": brier_score_loss}
    differences = {name: {score: [] for score in scores} for name in predictions if name != "pca_logistic"}
    for _ in range(iterations):
        selected = np.concatenate((rng.choice(positive, size=positive.size, replace=True),
                                   rng.choice(negative, size=negative.size, replace=True)))
        sample = target[selected]
        primary = predictions["pca_logistic"][selected]
        primary_scores = {score: measure(sample, primary) for score, measure in scores.items()}
        for name, by_measure in differences.items():
            reference = predictions[name][selected]
            if name == "prevalence":
                reference_scores = {"auroc": 0.5, "average_precision": float(sample.mean()),
                                    "brier": brier_score_loss(sample, reference)}
            else:
                reference_scores = {score: measure(sample, reference) for score, measure in scores.items()}
            for score, values in by_measure.items():
                values.append(primary_scores[score] - reference_scores[score])
    return {name: {metric: np.percentile(values, [2.5, 97.5]).tolist() for metric, values in by_measure.items()}
            for name, by_measure in differences.items()}


def top_decile(target, predictions):
    count = ceil(0.10 * len(target))
    positives = {name: int(target[np.argsort(-predictions[name], kind="stable")[:count]].sum())
                 for name in MODEL_NAMES}
    return {"patients": count, "true_positives": positives}


def calibration_bins(target, predictions):
    return {
        name: [{"patients": len(group), "mean_score": float(predictions[name][group].mean()),
                "observed_positive_rate": float(target[group].mean())}
               for group in np.array_split(np.argsort(predictions[name], kind="stable"), 5)]
        for name in MODEL_NAMES
    }


def write_csv(path, rows):
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    samples, expression, egfr_column, egfr_probes = load_expression(args.source)
    cohort = [row for row in samples if row["audit_label"] in {"wild_type", "L858R", "exon_19_deletion"}]
    target = np.array([int(row["audit_label"] != "wild_type") for row in cohort])
    if len(cohort) != len(expression) or min(np.bincount(target)) < 6:
        raise ValueError("The expression matrix and eligible labels cannot support nested validation")
    args.output.mkdir(parents=True, exist_ok=True)
    write_csv(args.output / "cohort.csv", samples)
    print(f"Cohort: {len(cohort)} patients, {target.sum()} positives, {expression.shape[1]} mapped genes", flush=True)
    with threadpool_limits(limits=2):
        predictions, fold_ids = cross_validate(expression, egfr_column, target)
        model_metrics = metrics(target, predictions)
        intervals = bootstrap_interval(target, predictions)
    by_stage = {stage: dict(Counter(row["audit_label"] for row in cohort if row["stage"] == stage))
                for stage in ("I", "II", "III")}
    stage_iii = np.array([row["stage"] == "III" for row in cohort])
    stage_iii_metrics = metrics(target[stage_iii], {name: values[stage_iii] for name, values in predictions.items()})
    stage_iii_errors = {name: {field: stats[field] for field in
                              ("true_positive", "false_positive", "false_negative", "true_negative")}
                        for name, stats in stage_iii_metrics.items()}
    pr = {}
    for name in MODEL_NAMES:
        precision, recall, _thresholds = precision_recall_curve(target, predictions[name])
        pr[name] = {"precision": precision.tolist(), "recall": recall.tolist()}
    sources = {}
    for file_name, url in ((MATRIX, MATRIX_URL), (PLATFORM, PLATFORM_URL)):
        with (args.source / file_name).open("rb") as handle:
            sources[file_name] = {"url": url, "sha256": file_digest(handle, "sha256").hexdigest()}
    summary = {"source_counts": dict(Counter(row["audit_label"] for row in samples)), "model_cohort": len(cohort),
               "stage_counts": by_stage, "mapped_genes": expression.shape[1], "egfr_probes": egfr_probes,
               "patient_prevalence": float(target.mean()), "threshold": THRESHOLD, "metrics": model_metrics,
               "exploratory_top_decile": top_decile(target, predictions),
               "calibration_bins": calibration_bins(target, predictions),
               "stage_iii_errors": stage_iii_errors, "paired_pca_minus_egfr_95pct_ci": intervals["egfr_only"],
               "paired_pca_minus_comparator_95pct_ci": intervals,
               "sources": sources}
    (args.output / "results.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    (args.output / "precision_recall.json").write_text(json.dumps(pr) + "\n", encoding="utf-8")
    write_csv(args.output / "predictions.csv", [
        {"gsm": row["gsm"], "patient_id": row["patient_id"], "stage": row["stage"], "target": int(target[index]),
         **{name: float(values[index]) for name, values in predictions.items()},
         **{f"repeat_{repeat + 1}_fold": int(fold_ids[repeat, index]) for repeat in range(REPEATS)}}
        for index, row in enumerate(cohort)
    ])
    print(json.dumps(summary, indent=2), flush=True)


if __name__ == "__main__":
    main()
