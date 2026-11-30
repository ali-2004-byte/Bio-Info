# Predicting EGFR mutations from tumour gene expression

The study first asks whether tumour gene expression can distinguish an EGFR exon 19 deletion or L858R from documented EGFR wild type in resected stage I–III lung adenocarcinoma. It then tests whether a US-trained model transfers to a Japanese cohort using the shared EGFR-mutant versus wild-type label and restricting both cohorts to stages I–II. The original stage III TCGA-LUAD feasibility audit informed the change of data source.

## US-to-Japan external validation

The transfer analysis trains on the US GSE72094 cohort and scores the Japanese GSE31210 cohort with the fitted pipeline locked. The Japanese data report EGFR status per sample. They label the other groups as KRAS mutation, ALK fusion, or negative for EGFR, KRAS and ALK. The source study describes these groups as EGFR-negative. The shared prediction target is any reported EGFR mutation. Both cohorts contribute only primary tumours from patients with recorded stage I–II.

We averaged probes that mapped uniquely to one Entrez gene, then took the genes represented on both platforms. Each tumour was expressed as within-sample percentile ranks across this fixed panel. This transformation uses only the individual tumour and reduces sensitivity to overall differences in expression scale. Gene-specific assay differences may remain.

US internal evaluation used the same repeated nested-split design and four fitted model families as the first analysis. The final models were fitted to all US data, with hyperparameters selected in three US training folds. Japanese outcomes were used to calculate external metrics. The approximate AUROC intervals resample patients within class and use fixed predictions. We also applied an operating threshold selected from the US out-of-fold scores to reach at least 80% apparent sensitivity. Its US operating characteristics describe the threshold-selection step. Japanese operating characteristics come from a held-out cohort.

```powershell
python scripts/fetch_geo.py geo_data --japan
python scripts/validate_external.py geo_data analysis/external
```

The `analysis/external` folder contains predictions for each cohort, the common Entrez panel, ROC coordinates, and the metric summary. The comparison measures transfer between two studies. Platform, recruitment, and case mix vary alongside collection location. The observed positive rates describe the two analysis samples.

The shared panel contained 18,575 genes. The US cohort contained 334 tumours, including 37 EGFR-mutant. The independent Japanese cohort contained 226 tumours, including 127 EGFR-mutant.

| Fitted model | US cross-validation AUROC | Japan AUROC | Japan average precision | Japan Brier score |
| --- | ---: | ---: | ---: | ---: |
| EGFR-only logistic regression | 0.770 | 0.789 | 0.789 | 0.204 |
| PCA plus L2 logistic regression | 0.800 | 0.798 | 0.815 | 0.377 |
| Elastic-net logistic regression | 0.878 | 0.817 | 0.835 | 0.354 |
| Shallow random forest | 0.854 | 0.818 | 0.836 | 0.355 |

The two added models both reached about 0.82 AUROC in Japan. EGFR-only regression had the lowest Brier score there. For the primary PCA model, the Japanese AUROC interval was 0.733 to 0.855 and the Japan-minus-US difference interval was −0.100 to 0.095. The PCA mean predicted probability was 14.9% against a 56.2% observed positive rate. At 0.5, PCA missed all Japanese positives. At the US-selected cutoff of 0.07364, it detected 110 of 127 positives and flagged 45 of 99 wild-type tumours.

Sources include the [US GSE72094 series](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE72094), the [Japanese GSE31210 series](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE31210), and the [Japanese cohort study](https://pubmed.ncbi.nlm.nih.gov/22080568/).

## GSE72094 model comparison

The GEO series contains 442 resected tumours. Of 397 with recorded stage I–III, 355 had documented EGFR wild type, 21 had L858R alone, and 12 had a qualifying simple exon 19 deletion. The model cohort contains 388 unique patients. Nine cases with other, complex, or compound EGFR findings were excluded. Recorded stage III contributes 58 wild-type patients and three target-positive patients.

The positive rule uses the submitter's `L858LR` annotation for L858R and simple in-frame deletions contained in the common amino-acid window 746–753. Complex deletion–insertion calls and compound genotypes were excluded. The negative class uses the explicit `WT` label. Public GEO metadata did not support a pretreatment eligibility restriction for this cohort.

The submitted expression data are log2, IRON-normalized, and corrected by the original authors for RNA quality. We matched expression to clinical labels by GSM accession, checked one sample per patient, and averaged uniquely mapped probes per Entrez gene. The single-gene logistic model uses EGFR expression alone. The three multigene models use the 500 most variable training genes. The primary model fits L2 logistic regression on five PCA components. Elastic-net logistic regression uses the standardized gene values directly. The shallow random forest has 120 trees, with depth 3 or 5 and leaf sizes of at least 5 or 10 patients. Median imputation, variance selection, scaling, PCA, and tuning occurred within the appropriate training folds. The submitter's original normalization was available only as a processed cohort matrix.

All four fitted models use the same repeated stratified three-fold outer validation with five repeats and three-fold inner tuning by average precision. We average out-of-fold predictions per patient. The prevalence reference reports AUROC 0.5 and average precision equal to the observed class prevalence by definition. Its Brier score uses the training prevalence predictions. Paired intervals resample patients within class using fixed out-of-fold predictions, so they are approximate and omit model-refitting uncertainty. The calibration plot uses five similarly sized bins per model. The 0.5 threshold and the post-hoc top-decile comparison are descriptive.

| Fitted model | AUROC | Average precision | Brier score | Positives detected at 0.5 |
| --- | ---: | ---: | ---: | ---: |
| EGFR-only logistic regression | 0.778 | 0.238 | 0.076 | 0 of 33 |
| PCA plus L2 logistic regression | 0.799 | 0.262 | 0.070 | 0 of 33 |
| Elastic-net logistic regression | 0.880 | 0.396 | 0.062 | 2 of 33 |
| Shallow random forest | 0.839 | 0.364 | 0.067 | 0 of 33 |

Elastic net led all three overall metrics. Its AUROC exceeded the primary PCA model by 0.080 (paired 95% interval 0.031 to 0.132). The interval for the average precision difference between those models included zero. The 39 highest scores contained 18 positives for elastic net, 17 for random forest, 13 for EGFR-only regression, and 11 for PCA.

### Reproduce the model comparison

Run these commands in the project folder using Python 3.12 and public network access. Once the input files are present, the model script runs offline.

```powershell
python -m pip install -r requirements-geo.txt
python scripts/fetch_geo.py geo_data
python scripts/model_geo.py geo_data analysis
```

- `analysis/cohort.csv` records the case-level inclusion and label assignments.
- `analysis/results.json` records the metrics, paired intervals, stage counts, and source checksums.
- `analysis/predictions.csv` contains one set of averaged out-of-fold predictions per patient and records each patient's outer fold in each repeat.
- `analysis/precision_recall.json` records the curve coordinates.

Sources include the [GSE72094 series](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE72094), [GPL15048 platform](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL15048), and [Schabath et al. study](https://pubmed.ncbi.nlm.nih.gov/26477306/).

## Original TCGA-LUAD audit

GDC data release 46.0 contains 585 TCGA-LUAD cases. The audit identified 85 primary diagnoses at pathological stage III, 83 with documented pretreatment sampling, 82 with documented resection, and 80 with a primary tumour vial linked to both RNA quantification and matched tumour–normal DNA calls.

Among the 80 matched patients, six had an exon 19 deletion and three had L858R under the audit rules. Seven had other or uncertain EGFR evidence. The remaining 64 had no EGFR variant reported and had no verified evidence that the assay adequately covered both targets. The audit established zero reference negatives, so the analysis stopped before supervised modeling.

## Reproduce the audit

Run these commands in the project folder with Python 3.9+ and access to the public GDC API. The scripts use the Python standard library.

```powershell
python scripts/fetch_gdc.py gdc_snapshot
python scripts/audit_cohort.py gdc_snapshot --download
```

If the snapshot and source files are already present, omit `--download` to rerun offline. The fetch script checks the GDC release at the beginning and end. The download step compares each downloaded file with its GDC manifest checksum. Keep the completed snapshot to reproduce this exact release if GDC moves to a later one.

- `audit/eligibility_ledger.csv` records case-level decisions, specimen linkage, and EGFR evidence.
- `audit/file_provenance.csv` gives the GDC IDs and checksums for the files used in the matched cohort.
- `audit/summary.json` gives patient counts for the presentation.

## Eligibility and label rules

- Use the primary pathological diagnosis and record the stage and staging edition as reported. Pretreatment sampling requires a negative treatment history in both the indexed diagnosis and the tumour sample form.
- Link the tumour procurement form and biospecimen records by specimen UUID. Tumour resection, lobectomy, and pneumonectomy qualify. RNA and tumour DNA must share the complete TCGA vial barcode. The exome call file must link to normal DNA from the same patient. Multiple DNA call files for the same eligible vial contribute evidence to one patient record.
- Assign a target-positive label from an unflagged somatic exon 19 in-frame deletion or L858R call on the canonical EGFR transcript. Other or flagged EGFR findings and contradictory or unspecified historical calls remain excluded. One L858R case also has a flagged T790M record. Including that case as positive would change nine positives to ten and leave the verified-negative count at zero.
- An open masked mutation file contains variant calls. A missing row cannot show that the relevant bases were callable. The clinical EGFR test-performed field also gives no locus-level assay information.

## Sources

- [NCI GDC TCGA-LUAD project](https://portal.gdc.cancer.gov/projects/TCGA-LUAD)
- [GDC data release notes](https://docs.gdc.cancer.gov/Data/Release_Notes/Data_Release_Notes/)
- [TCGA barcode documentation](https://docs.gdc.cancer.gov/Encyclopedia/pages/TCGA_Barcode/)
- [GDC masked mutation format](https://docs.gdc.cancer.gov/Data/File_Formats/MAF_Format/)
- [TCGA LUAD enrollment form](https://gdc.cancer.gov/system/files/public/file/LUAD%20Enrollment%20Form.pdf)
