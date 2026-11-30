"""Audit specimen linkage and EGFR label feasibility for TCGA-LUAD."""

import argparse
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
import csv
import gzip
from hashlib import md5
import json
from pathlib import Path
from time import sleep
from urllib.error import HTTPError, URLError
from urllib.request import urlopen

from fetch_gdc import API, RELEASE


STAGE_III = {"Stage III", "Stage IIIA", "Stage IIIB", "Stage IIIC"}
SUPPLEMENT_NAMES = {
    "nationwidechildrens.org_clinical_patient_luad.txt",
    "nationwidechildrens.org_biospecimen_sample_luad.txt",
    "nationwidechildrens.org_ssf_tumor_samples_luad.txt",
}
RESECTION_METHODS = {
    "tumor resection", "lobectomy", "pneumonectomy", "pneumonectomy left", "pneumonectomy right",
}


def biotab_by_key(directory, file_name, key):
    with (directory / file_name).open(encoding="utf-8-sig", newline="") as handle:
        rows = [row for row in csv.DictReader(handle, delimiter="\t")
                if row.get(key, "").startswith("TCGA-")]
    lookup = {row[key]: row for row in rows}
    if len(lookup) != len(rows):
        raise ValueError(f"Duplicate {key} in {file_name}")
    return lookup


def read_snapshot(directory, name):
    return json.loads((directory / f"{name}.json").read_text(encoding="utf-8"))


def primary_diagnoses(case):
    return [row for row in case.get("diagnoses", []) if row.get("classification_of_tumor") == "primary"]


def associated_samples(file):
    # TCGA sample identifiers include the vial suffix, e.g. the full 01A segment.
    return {
        entity["entity_submitter_id"][:16]
        for entity in file.get("associated_entities", [])
        if entity.get("entity_type") == "aliquot"
    }


def index_samples(files):
    by_sample = defaultdict(list)
    for file in files:
        for sample in associated_samples(file):
            by_sample[sample].append(file)
    return by_sample


def has_normal_pair(file, sample):
    return any(
        normal[:12] == sample[:12] and normal[13:15] in {"10", "11"}
        for normal in associated_samples(file)
    )


def read_egfr(file, directory, sample):
    associated = {row["entity_submitter_id"] for row in file["associated_entities"]}
    path = directory / file["file_name"]
    if md5(path.read_bytes()).hexdigest() != file["md5sum"]:
        raise ValueError(f"Checksum mismatch for {file['file_name']}")
    with gzip.open(path, "rt", encoding="utf-8", newline="") as handle:
        table = csv.DictReader((line for line in handle if not line.startswith("#")), delimiter="\t")
        for row in table:
            if row["Hugo_Symbol"] != "EGFR":
                continue
            tumor, normal = row["Tumor_Sample_Barcode"], row["Matched_Norm_Sample_Barcode"]
            if tumor[:16] != sample or not {tumor, normal}.issubset(associated):
                raise ValueError(f"MAF specimens do not match the manifest: {file['file_name']}")
            yield row


def egfr_kind(row):
    if row["Mutation_Status"] != "Somatic" or row["GDC_FILTER"] not in {"", "PASS"}:
        return "other_or_uncertain"
    if row["Transcript_ID"].split(".")[0] != "ENST00000275493":
        return "other_or_uncertain"
    exon = row["Exon_Number"].split("/")[0]
    if row["HGVSp_Short"] == "p.L858R" and exon == "21":
        return "L858R"
    if exon == "19" and row["Variant_Classification"] == "In_Frame_Del" and row["Variant_Type"] == "DEL":
        return "exon_19_deletion"
    return "other_or_uncertain"


def classify_egfr(variants, clinical):
    kinds = {egfr_kind(row) for row in variants}
    reported_type = clinical.get("egfr_mutation_identified_type", "").strip().casefold()
    if "other_or_uncertain" in kinds or reported_type == "other" or len(kinds) > 1:
        return "other_or_uncertain"
    if kinds:
        kind = next(iter(kinds))
        expected_type = {"L858R": "l858r", "exon_19_deletion": "exon 19 deletion"}[kind]
        if reported_type not in {"", "[not available]", expected_type}:
            return "other_or_uncertain"
        return kind
    if reported_type not in {"", "[not available]"}:
        return "other_or_uncertain"
    # Neither an absent row nor the clinical form's testing-performed flag establishes a negative.
    return "no_reported_variant_adequacy_unknown"


def make_ledger(snapshot, cases, rna_index, dna_index):
    directory = snapshot / "files"
    biospecimens = biotab_by_key(directory, "nationwidechildrens.org_biospecimen_sample_luad.txt",
                               "bcr_sample_barcode")
    procurement = biotab_by_key(directory, "nationwidechildrens.org_ssf_tumor_samples_luad.txt",
                              "bcr_patient_barcode")
    clinical = biotab_by_key(directory, "nationwidechildrens.org_clinical_patient_luad.txt",
                            "bcr_patient_barcode")
    uuid_to_sample = {row["bcr_sample_uuid"].lower(): barcode for barcode, row in biospecimens.items()}
    for case in sorted(cases, key=lambda row: row["submitter_id"]):
        patient_id = case["submitter_id"]
        stage_rows = [row for row in primary_diagnoses(case) if row.get("ajcc_pathologic_stage") in STAGE_III]
        diagnosis = stage_rows[0] if len(stage_rows) == 1 else {}
        form = procurement.get(patient_id, {})
        history = clinical.get(patient_id, {})
        sample = uuid_to_sample.get(form.get("bcr_sample_uuid", "").lower(), "")
        if not any(s["submitter_id"] == sample and s.get("sample_type") == "Primary Tumor"
                   for s in case.get("samples", [])):
            sample = ""
        method = form.get("tumor_sample_procurement_method", "")
        other_method = form.get("cancer_procurement_method_other", "")
        explicit_method = other_method if method == "Other Method, specify" else method
        resection = bool(sample and explicit_method.strip().casefold() in RESECTION_METHODS)
        pretreatment = diagnosis.get("prior_treatment") == "No" and form.get("history_neoadjuvant_treatment") == "No"
        rna = rna_index.get(sample, [])
        dna = [row for row in dna_index.get(sample, []) if has_normal_pair(row, sample)]
        egfr = []
        label = "not_evaluated"
        if len(stage_rows) != 1:
            outcome = "no_unique_primary_stage_III_diagnosis"
        elif not pretreatment:
            outcome = "pretreatment_not_confirmed"
        elif not resection:
            outcome = "resection_not_confirmed"
        elif not rna or not dna:
            outcome = "missing_matched_rna_or_dna"
        else:
            outcome = "matched_rna_and_dna"
            egfr = [row for file in dna for row in read_egfr(file, directory, sample)]
            label = classify_egfr(egfr, history)
        yield {
            "case_barcode": patient_id,
            "tissue_source_site": case.get("tissue_source_site", {}).get("code", ""),
            "pathologic_stage": diagnosis.get("ajcc_pathologic_stage", ""),
            "staging_edition": diagnosis.get("ajcc_staging_system_edition", ""),
            "diagnosis_prior_treatment": diagnosis.get("prior_treatment", ""),
            "specimen_neoadjuvant_treatment": form.get("history_neoadjuvant_treatment", ""),
            "procurement": explicit_method,
            "matched_primary_sample": sample,
            "rna_file_ids": ";".join(sorted(file["file_id"] for file in rna)),
            "dna_file_ids": ";".join(sorted(file["file_id"] for file in dna)),
            "clinical_egfr_test_performed": history.get("egfr_mutation_status", ""),
            "clinical_egfr_reported_variant": history.get("egfr_mutation_identified_type", ""),
            "public_egfr_calls": ";".join(sorted({row["HGVSp_Short"] for row in egfr})),
            "public_egfr_filter_flags": ";".join(sorted({row["GDC_FILTER"] for row in egfr if row["GDC_FILTER"]})),
            "egfr_audit_status": label,
            "cohort_outcome": outcome,
        }


def write_audit(output, ledger):
    output.mkdir(parents=True, exist_ok=True)
    with (output / "eligibility_ledger.csv").open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(ledger[0]))
        writer.writeheader()
        writer.writerows(ledger)
    cohort_outcomes = Counter(row["cohort_outcome"] for row in ledger)
    stages = [row for row in ledger if row["pathologic_stage"]]
    matched = [row for row in ledger if row["cohort_outcome"] == "matched_rna_and_dna"]
    labels = Counter(row["egfr_audit_status"] for row in matched)
    summary = {
        "project_cases": len(ledger),
        "primary_stage_iii_cases": len(stages),
        "pretreatment_stage_iii_cases": len(stages) - cohort_outcomes["pretreatment_not_confirmed"],
        "pretreatment_resected_stage_iii_cases": len(matched) + cohort_outcomes["missing_matched_rna_or_dna"],
        "matched_rna_and_dna": len(matched),
        "exon_19_deletion": labels["exon_19_deletion"],
        "L858R": labels["L858R"],
        "other_or_uncertain": labels["other_or_uncertain"],
        "no_reported_variant_adequacy_unknown": labels["no_reported_variant_adequacy_unknown"],
        "verified_negatives": 0,
        "matched_stage_counts": dict(Counter(row["pathologic_stage"] for row in matched)),
        "matched_staging_editions": dict(Counter(row["staging_edition"] or "missing" for row in matched)),
        "matched_tissue_source_sites": len({row["tissue_source_site"] for row in matched}),
    }
    assert sum(labels.values()) == len(matched)
    (output / "summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(summary, indent=2))


def write_provenance(output, snapshot, ledger):
    rna_ids = set()
    dna_ids = set()
    for row in ledger:
        if row["cohort_outcome"] == "matched_rna_and_dna":
            rna_ids.update(row["rna_file_ids"].split(";"))
            dna_ids.update(row["dna_file_ids"].split(";"))
    inputs = (
        ("Tumour RNA manifest", "rna", lambda row: row["file_id"] in rna_ids, "manifest_only"),
        ("Tumour and normal DNA calls", "variants", lambda row: row["file_id"] in dna_ids, "used"),
        ("Clinical and specimen supplements", "supplements",
         lambda row: row["file_name"] in SUPPLEMENT_NAMES, "used"),
    )
    headers = ["source", "gdc_release", "file_id", "file_name", "md5", "usage", "access"]
    with (output / "file_provenance.csv").open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(headers)
        release = ".".join(map(str, RELEASE))
        writer.writerow(["Clinical case metadata from /cases", release, "", "cases.json", "", "used", "open"])
        for source, index, include, usage in inputs:
            for file in read_snapshot(snapshot, index):
                if include(file):
                    writer.writerow([source, release, file["file_id"], file["file_name"],
                                     file["md5sum"], usage, file["access"]])


def download_file(file, directory):
    if file["access"] != "open":
        raise ValueError("Expected an open-access file")
    path = directory / file["file_name"]
    if path.exists() and md5(path.read_bytes()).hexdigest() == file["md5sum"]:
        return
    for attempt in range(3):
        try:
            with urlopen(f"{API}/data/{file['file_id']}", timeout=40) as response:
                payload = response.read()
            break
        except URLError as error:
            if attempt == 2 or (isinstance(error, HTTPError) and error.code not in {429, 500, 502, 503, 504}):
                raise
            sleep(2 ** attempt)
    if md5(payload).hexdigest() != file["md5sum"]:
        raise ValueError(f"Checksum mismatch for {file['file_name']}")
    path.write_bytes(payload)


def download_inputs(snapshot, cases, rna_index, dna_index):
    files = {row["file_id"]: row for row in read_snapshot(snapshot, "supplements")
             if row["file_name"] in SUPPLEMENT_NAMES}
    if {file["file_name"] for file in files.values()} != SUPPLEMENT_NAMES:
        raise ValueError("The required GDC supplements are missing from the snapshot")
    for case in cases:
        if not any(d.get("ajcc_pathologic_stage") in STAGE_III for d in primary_diagnoses(case)):
            continue
        for sample in case.get("samples", []):
            sample_id = sample["submitter_id"]
            if sample.get("sample_type") == "Primary Tumor" and sample_id in rna_index:
                for file in dna_index.get(sample_id, []):
                    if has_normal_pair(file, sample_id):
                        files[file["file_id"]] = file
    directory = snapshot / "files"
    directory.mkdir(exist_ok=True)
    with ThreadPoolExecutor(max_workers=8) as pool:
        list(pool.map(lambda file: download_file(file, directory), files.values()))
    print(f"Verified {len(files)} GDC file checksums.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("snapshot", type=Path)
    parser.add_argument("--download", action="store_true", help="Download the required open-access audit files")
    parser.add_argument("--output", type=Path, default=Path("audit"), help="Destination for the audit results")
    args = parser.parse_args()
    version = read_snapshot(args.snapshot, "status")["data_release_version"]
    if (version["major"], version["minor"]) != RELEASE:
        raise ValueError(f"Expected metadata from GDC release {RELEASE}")
    cases = read_snapshot(args.snapshot, "cases")
    rna_index = index_samples(read_snapshot(args.snapshot, "rna"))
    dna_index = index_samples(read_snapshot(args.snapshot, "variants"))
    if args.download:
        download_inputs(args.snapshot, cases, rna_index, dna_index)
    ledger = list(make_ledger(args.snapshot, cases, rna_index, dna_index))
    write_audit(args.output, ledger)
    write_provenance(args.output, args.snapshot, ledger)


if __name__ == "__main__":
    main()
