"""Train in GSE72094 and externally validate on GSE31210, restricted to stages I–II."""

import argparse
import csv
import gzip
from hashlib import file_digest
import json
from math import ceil
from pathlib import Path

import numpy as np
from scipy.stats import rankdata
from sklearn.metrics import confusion_matrix, roc_auc_score, roc_curve
from sklearn.model_selection import StratifiedKFold
from threadpoolctl import threadpool_limits

from fetch_geo import (JAPAN_MATRIX, JAPAN_MATRIX_URL, JAPAN_PLATFORM, JAPAN_PLATFORM_URL,
                       MATRIX, MATRIX_URL, PLATFORM, PLATFORM_URL)
from model_geo import (FOLDS, MODEL_NAMES, SEED, STAGES, calibration_bins, cross_validate, fit_model,
                       metrics, read_expression_table, read_geo_metadata, us_probe_annotations, write_csv)


JAPAN_LABELS = {"EGFR mutation +": 1, "KRAS mutation +": 0, "ALK-fusion +": 0, "EGFR/KRAS/ALK -": 0}


def japan_probe_annotations(source):
    with gzip.open(source / JAPAN_PLATFORM, "rt", encoding="utf-8", newline="") as handle:
        return {row["ID"]: int(row["Gene ID"]) for row in csv.DictReader(
                    (line for line in handle if not line.startswith(("^", "!", "#")) and line.strip()), delimiter="\t")
                if row["Gene ID"].isdigit()}


def us_record(row):
    stage = STAGES.get(row["stage"], "")
    source_label = row["egfr_status"]
    label = {"Mut": 1, "WT": 0}.get(source_label) if stage in {"I", "II"} else None
    return stage, source_label, label, row["patient_id"]


def japan_record(row):
    stage = row.get("pstage iorii", "")
    source_label = row.get("gene alteration status", "")
    if row["tissue"] == "primary lung tumor" and stage in {"I", "II"}:
        if source_label not in JAPAN_LABELS:
            raise ValueError(f"Unrecognized Japanese genotype label: {source_label!r}")
        return stage, source_label, JAPAN_LABELS[source_label], row["title"]
    return stage, source_label, None, row["title"]


def load_cohort(path, extract_status, probes):
    with gzip.open(path, "rt", encoding="utf-8", newline="") as matrix:
        rows = read_geo_metadata(matrix)
        records = []
        for row in rows:
            stage, source_label, label, patient = extract_status(row)
            records.append({"gsm": row["gsm"], "patient_id": patient, "stage": stage,
                            "source_status": source_label, "label": label})
        eligible = np.array([row["label"] is not None for row in records])
        genes, expression, represented = read_expression_table(matrix, [row["gsm"] for row in records], eligible, probes)
    cohort = [row for row in records if row["label"] is not None]
    if len({row["patient_id"] for row in cohort}) != len(cohort):
        raise ValueError(f"A patient has more than one eligible tumour in {path.name}")
    mask = np.array([gene in represented for gene in genes])
    return cohort, genes[mask], expression[:, mask]


def rank_within_sample(expression):
    counts = np.isfinite(expression).sum(axis=1, keepdims=True)
    if np.any(counts == 0):
        raise ValueError("A tumour has no observed expression on the shared panel")
    return (rankdata(expression, axis=1, method="average", nan_policy="omit") - 0.5) / counts


def operating_point(target, probabilities, cutoff):
    tn, fp, fn, tp = confusion_matrix(target, probabilities >= cutoff, labels=[0, 1]).ravel()
    return {"tp": int(tp), "fp": int(fp), "fn": int(fn), "tn": int(tn),
            "sensitivity": float(tp / (tp + fn)), "specificity": float(tn / (tn + fp)),
            "ppv": float(tp / (tp + fp)) if tp + fp else None}


def bootstrap_aurocs(us_label, us_scores, jp_label, jp_scores, count=1000):
    rng = np.random.default_rng(SEED)
    groups = [(np.flatnonzero(label == 0), np.flatnonzero(label == 1)) for label in (us_label, jp_label)]
    results = {name: np.empty((count, 3)) for name in MODEL_NAMES}
    for index in range(count):
        us, jp = [np.concatenate([rng.choice(g, size=len(g), replace=True) for g in group]) for group in groups]
        for name in MODEL_NAMES:
            u = roc_auc_score(us_label[us], us_scores[name][us])
            j = roc_auc_score(jp_label[jp], jp_scores[name][jp])
            results[name][index] = [u, j, j - u]
    return {name: dict(zip(("us", "japan", "japan_minus_us"), np.percentile(values, [2.5, 97.5], axis=0).T.tolist()))
            for name, values in results.items()}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    us_probes = us_probe_annotations(args.source)
    jp_probes = japan_probe_annotations(args.source)
    annotated = set(us_probes.values()) & set(jp_probes.values())
    us, us_genes, us_matrix = load_cohort(args.source / MATRIX, us_record,
                                         {probe: gene for probe, gene in us_probes.items() if gene in annotated})
    japan, jp_genes, jp_matrix = load_cohort(args.source / JAPAN_MATRIX, japan_record,
                                            {probe: gene for probe, gene in jp_probes.items() if gene in annotated})
    shared, us_columns, jp_columns = np.intersect1d(us_genes, jp_genes, assume_unique=True, return_indices=True)
    egfr = np.flatnonzero(shared == 1956)
    if len(egfr) != 1 or len(shared) < 500:
        raise ValueError("The compatible feature panel is missing EGFR or too small for PCA")
    us_expression = rank_within_sample(us_matrix[:, us_columns])
    jp_expression = rank_within_sample(jp_matrix[:, jp_columns])
    us_label = np.asarray([row["label"] for row in us])
    jp_label = np.asarray([row["label"] for row in japan])
    print(f"U.S. {len(us)} ({us_label.sum()} positive), Japan {len(japan)} ({jp_label.sum()} positive), "
          f"{len(shared)} shared genes", flush=True)

    jp_scores = {"prevalence": np.full(len(japan), us_label.mean())}
    locked_parameters = {}
    with threadpool_limits(limits=2):
        us_scores, folds = cross_validate(us_expression, int(egfr[0]), us_label)
        for name in MODEL_NAMES:
            train = us_expression[:, egfr] if name == "egfr_only" else us_expression
            external = jp_expression[:, egfr] if name == "egfr_only" else jp_expression
            inner = StratifiedKFold(n_splits=FOLDS, shuffle=True, random_state=SEED)
            model = fit_model(name, train, us_label, inner)
            locked_parameters[name] = model.best_params_
            jp_scores[name] = model.predict_proba(external)[:, 1]

    intervals = bootstrap_aurocs(us_label, us_scores, jp_label, jp_scores)
    result = {"shared_genes": len(shared), "models": {}, "cohorts": {}, "sources": {}}
    curves = {}
    for cohort, rows, labels, scores in (("us", us, us_label, us_scores), ("japan", japan, jp_label, jp_scores)):
        result["cohorts"][cohort] = {"patients": len(rows), "positive": int(labels.sum()),
                                     "prevalence": float(labels.mean()), "metrics_at_0_5": metrics(labels, scores),
                                     "calibration_bins": calibration_bins(labels, scores)}
        curves[cohort] = {}
        for name in MODEL_NAMES:
            fpr, tpr, _ = roc_curve(labels, scores[name])
            curves[cohort][name] = {"fpr": fpr.tolist(), "tpr": tpr.tolist()}
    for name in MODEL_NAMES:
        positives = np.sort(us_scores[name][us_label == 1])[::-1]
        cutoff = float(positives[ceil(0.8 * len(positives)) - 1])
        result["models"][name] = {"us_selected_parameters": locked_parameters[name], "auc_ci_95": intervals[name],
                                   "us_mean_score": float(us_scores[name].mean()),
                                   "japan_mean_score": float(jp_scores[name].mean()),
                                   "cutoff_for_us_oof_80pct_sensitivity": cutoff,
                                   "us_at_selected_cutoff": operating_point(us_label, us_scores[name], cutoff),
                                   "japan_at_selected_cutoff": operating_point(jp_label, jp_scores[name], cutoff)}
        if "logisticregression__C" in locked_parameters[name]:
            result["models"][name]["us_selected_c"] = locked_parameters[name]["logisticregression__C"]
    for name, url in ((MATRIX, MATRIX_URL), (PLATFORM, PLATFORM_URL), (JAPAN_MATRIX, JAPAN_MATRIX_URL),
                      (JAPAN_PLATFORM, JAPAN_PLATFORM_URL)):
        with (args.source / name).open("rb") as source:
            result["sources"][name] = {"url": url, "sha256": file_digest(source, "sha256").hexdigest()}
    args.output.mkdir(parents=True, exist_ok=True)
    (args.output / "results.json").write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    (args.output / "roc_curves.json").write_text(json.dumps(curves) + "\n", encoding="utf-8")
    (args.output / "gene_panel.txt").write_text("\n".join(str(gene) for gene in shared) + "\n", encoding="utf-8")
    for cohort, rows, scores in (("us", us, us_scores), ("japan", japan, jp_scores)):
        records = [{**row, **{name: float(value[index]) for name, value in scores.items()}}
                   for index, row in enumerate(rows)]
        if cohort == "us":
            for index, row in enumerate(records):
                row.update({f"repeat_{repeat + 1}_fold": int(ids[index]) for repeat, ids in enumerate(folds)})
        write_csv(args.output / f"{cohort}_predictions.csv", records)
    print(json.dumps({key: value for key, value in result.items() if key != "sources"}, indent=2), flush=True)


if __name__ == "__main__":
    main()
