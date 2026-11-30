"""Capture public TCGA-LUAD metadata for the cohort audit."""

import argparse
import json
from pathlib import Path
from urllib.parse import urlencode
from urllib.request import urlopen


API = "https://api.gdc.cancer.gov"
RELEASE = (46, 0)
PROJECT = "TCGA-LUAD"


def get_json(endpoint, params=None):
    url = f"{API}/{endpoint}"
    if params:
        url += "?" + urlencode(params)
    with urlopen(url, timeout=45) as response:
        return json.load(response)


def fetch_all(endpoint, criteria, fields):
    filters = {
        "op": "and",
        "content": [
            {"op": "in", "content": {"field": field, "value": values}}
            for field, values in criteria.items()
        ],
    }
    id_field = {"cases": "case_id", "files": "file_id"}[endpoint]
    records = []
    while True:
        data = get_json(
            endpoint,
            {
                "filters": json.dumps(filters),
                "fields": ",".join(fields),
                "sort": f"{id_field}:asc",
                "from": len(records),
                "size": 1000,
            },
        )["data"]
        records.extend(data["hits"])
        if len(records) == data["pagination"]["total"]:
            if len({row[id_field] for row in records}) != len(records):
                raise ValueError(f"Duplicate IDs returned by /{endpoint}")
            return records
        if not data["hits"] or len(records) > data["pagination"]["total"]:
            raise ValueError(f"Unexpected pagination from /{endpoint}")


def save_json(path, value):
    path.write_text(json.dumps(value, indent=2) + "\n", encoding="utf-8")


def check_release():
    status = get_json("status")
    version = status["data_release_version"]
    if (version["major"], version["minor"]) != RELEASE:
        raise ValueError(f"Expected GDC release {RELEASE}, got {status['data_release']}")
    return status


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, help="Destination for the public metadata snapshot")
    args = parser.parse_args()
    status = check_release()
    print(status["data_release"], flush=True)
    args.output.mkdir(parents=True, exist_ok=True)
    project = {"cases.project.project_id": [PROJECT]}
    open_files = {**project, "access": ["open"]}
    file_fields = (
        "file_id", "file_name", "file_size", "md5sum", "access", "data_type", "data_format",
        "experimental_strategy", "analysis.workflow_type", "cases.submitter_id",
        "associated_entities.case_id", "associated_entities.entity_id",
        "associated_entities.entity_submitter_id", "associated_entities.entity_type",
    )
    cases = fetch_all(
        "cases",
        {"project.project_id": [PROJECT]},
        (
            "case_id", "submitter_id", "tissue_source_site.code", "diagnoses.diagnosis_id",
            "diagnoses.primary_diagnosis", "diagnoses.classification_of_tumor",
            "diagnoses.ajcc_pathologic_stage", "diagnoses.ajcc_staging_system_edition",
            "diagnoses.prior_treatment", "diagnoses.site_of_resection_or_biopsy", "samples.submitter_id",
            "samples.sample_type", "samples.method_of_sample_procurement",
            "samples.days_to_sample_procurement",
        ),
    )
    save_json(args.output / "cases.json", cases)
    print(f"cases: {len(cases)}", flush=True)
    rna = fetch_all(
        "files",
        {
            **open_files,
            "data_type": ["Gene Expression Quantification"],
            "analysis.workflow_type": ["STAR - Counts"],
        },
        file_fields,
    )
    save_json(args.output / "rna.json", rna)
    print(f"RNA files: {len(rna)}", flush=True)
    variants = fetch_all(
        "files",
        {**open_files, "data_type": ["Masked Somatic Mutation"], "experimental_strategy": ["WXS"]},
        file_fields,
    )
    save_json(args.output / "variants.json", variants)
    print(f"mutation files: {len(variants)}", flush=True)
    supplements = fetch_all(
        "files",
        {**open_files, "data_type": ["Clinical Supplement", "Biospecimen Supplement"],
         "data_format": ["BCR Biotab"]},
        ("file_id", "file_name", "file_size", "md5sum", "access", "data_type", "data_format"),
    )
    save_json(args.output / "supplements.json", supplements)
    print(f"supplement files: {len(supplements)}", flush=True)
    check_release()
    save_json(args.output / "status.json", status)


if __name__ == "__main__":
    main()
