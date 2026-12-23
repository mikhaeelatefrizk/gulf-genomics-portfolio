# OneK1K: does temperature scaling help on new donors?

> **AI-assisted portfolio under review.** Manus generated the original code, ran the analyses and drafted the text. Independent reproduction by the owner and human scientific review remain unconfirmed. [Provenance and citation](../README.md#citing-a-work-sample)

This directory contains a proposed, resource-bounded calibration benchmark run on a real OneK1K processed matrix. It is not a completion of a prior protocol because no research statement or locked protocol was supplied. The run used the public CELLxGENE Census representation of OneK1K, kept donor identities separated across train, calibration, and test, and wrote only aggregate outputs.

## Primary result: the pilot improvement did not replicate

The [follow-up design](VALIDATION_DESIGN.md) excluded all original 48 pilot donors. Five rotating folds produced one held-out prediction per cell for 4,552 cells from 100 new donors in the same OneK1K dataset. Held-out accuracy was 99.78% for both classifiers. For the prespecified primary metric, scaled minus unscaled log loss was **+0.000353** (paired donor-bootstrap 95% interval **−0.000467 to +0.001415**); lower is better, so the results do not support an improvement. Ten-bin ECE fell from 0.001049 to 0.000616. Neither the ECE change nor high accuracy on four coarse reference labels establishes clinical calibration or cross-cohort transfer. Counts are normalized within the marker panel, not over the full transcriptome.

See the [primary endpoint](validation/primary.json), [pooled metrics](validation/pooled_metrics.csv), [fold results](validation/fold_metrics.csv), and [reliability plot](validation/calibration.png). After installing the environment below, run `.venv/bin/python validate_donors.py --outdir /tmp/onek1k-validation`. The original pilot is retained below for comparison, not as the main result.

## Initial pilot

**Run status: complete for the pilot slice.** The actual data route was CELLxGENE Census release `2025-11-08`, dataset UUID `3faad104-2ab8-4434-816d-474d8d2641db`. The query returned 1,248,980 primary observations for this processed dataset before subsetting. The official OneK1K site reports about 1.27 million PBMCs from 982 donors, and the Science paper reports 1,267,768 cells from 982 healthy subjects. Those source totals describe the full study, while this pilot used a small Census slice. [1] [4] [5]

The pilot selected 48 donors who had all four requested reference labels. Donors were split once, before expression retrieval and model fitting, into 24 train donors, 12 calibration donors, and 12 test donors. Eight cells per donor-label were retained at most. The final slice had 1,476 cells and 39 retrieved marker genes. The test set had 373 cells from 12 donors. Raw matrices and raw donor IDs were not written to this directory.

The labels are the exact `cell_type` values exposed by the CELLxGENE processed dataset: `naive B cell`, `CD14-positive monocyte`, `natural killer cell`, and `central memory CD4-positive, alpha-beta T cell`. They are reference-based annotations from the processed public matrix, not newly curated labels in this pilot. The original study analyzed 14 immune cell types, so this four-class benchmark is narrower than the full OneK1K classification scope. [4] [5]

## Test-set result from the real-data pilot

The baseline is a train-label prior. The classifier is multinomial logistic regression on Scanpy-normalized and log-transformed marker counts. Temperature scaling fits one scalar on calibration donors only. All metrics below were computed once on the held-out test donors.

| Model | Accuracy | Macro F1 | Log loss | Multiclass Brier | 10-bin ECE |
| --- | ---: | ---: | ---: | ---: | ---: |
| Train-prior baseline | 0.2574 | 0.1023 | 1.3857 | 0.7497 | 0.0031 |
| Logistic, uncalibrated | 0.9920 | 0.9920 | 0.0149 | 0.0083 | 0.0060 |
| Logistic, temperature-scaled | 0.9920 | 0.9920 | 0.0126 | 0.0089 | 0.0042 |

Temperature scaling improved held-out log loss and expected calibration error in this slice, while the multiclass Brier score changed slightly upward. The model accuracy did not change because temperature scaling changes probabilities, not the argmax class. Donor bootstrap uncertainty is in `pilot_metrics.csv`. For example, the uncalibrated accuracy 95% donor bootstrap interval was 0.9791–1.0000, and the temperature-scaled interval was the same. These results are a small pilot result, not evidence for performance on the complete atlas.

## Files

- `run_pilot.py` queries the bounded Census slice, performs donor splitting, Scanpy normalization, model fitting, temperature scaling, and aggregate metric calculation.
- `pilot_metrics.csv` contains machine-readable test metrics and 500-replicate donor bootstrap means and 95% intervals.
- `pilot_donor_summary.csv` contains per-test-donor aggregate accuracy, log loss, and ECE. It uses ranks rather than donor identifiers.
- `pilot_metadata.json` records dataset/version, labels, feature panel, counts, seed, split sizes, and the fitted temperature.
- `test_pilot.py` contains seven unit tests for metric bounds, Brier/ECE edge cases, softmax normalization, temperature positivity, donor-bootstrap reproducibility, and donor-level split invariants.

## Reproduce the run

The following commands keep the environment, caches, and any temporary data outside the delivered directory. The Census API streams the requested sparse slice; do not replace the query with a full H5AD or GEO archive download.

```bash
cd 05-onek1k  # from the repository root; Linux / Python 3.12
python3.12 -m venv .venv
.venv/bin/python -m pip install -r requirements-linux-py312.lock
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2
.venv/bin/python -m unittest discover -v
.venv/bin/python run_pilot.py --outdir /tmp/onek1k-pilot --seed 20261213 \
  --n-donors 48 --max-cells-per-donor-label 8 --bootstrap-reps 500
```

The run was executed on 2026-12-13 with `cellxgene-census 1.18.0`, `scanpy 1.12.6`, `anndata 0.13.5`, `scikit-learn 1.10.0`, `scipy 1.18.1`, `pandas 2.3.3`, and `numpy 2.5.5`. The fixed seed was `20261213`. The final rerun set OpenMP, OpenBLAS, and MKL thread counts to two. The run does not require genotype data.

## Protocol and leakage controls

This is a proposed pilot protocol. Its implemented evaluation rules were:

1. Select only donors with all four requested labels.
2. Randomly assign whole donors to train, calibration, or test with a fixed seed.
3. Use at most eight cells per donor-label so cell-rich donors cannot dominate the slice.
4. Apply per-cell library-size normalization and log1p without using labels. Fit the feature standardizer and classifier on train donors only. Fit temperature on calibration donors only.
5. Evaluate once on test donors that never occur in train or calibration.
6. Report accuracy, macro F1, log loss, multiclass Brier score, and 10-bin expected calibration error.
7. Quantify donor-level uncertainty with a fixed-seed bootstrap that resamples test donors rather than individual cells.
8. Compare against a train-label prior and the uncalibrated classifier.

The marker list is a predeclared immune-panel convenience feature set. It was not selected from test outcomes. The panel contains 39 genes that were present in the Census variable table. The follow-up adds rotating donor folds, calibration summaries and confusion matrices.

The unit tests use tiny in-memory arrays only to test metric implementation. They are not presented as biological or model evidence. No synthetic result is included in the result tables.

## Access recovery and data notes

The first search result for `GSE157007` was an unrelated frailty and ageing PBMC study, so it was rejected. The correct OneK1K GEO SuperSeries is `GSE196830`, which NCBI marks open access and links to the OneK1K publication. The actual pilot used the smaller, queryable processed CELLxGENE/Census route rather than downloading the GEO archive or the full atlas. [3] [4] [5]

The official OneK1K terms state that released data are available under Creative Commons Zero Public Domain Dedication and ask users to acknowledge the project. They also prohibit attempts to re-identify participants. This deliverable contains no raw genotypes, no raw count matrix, and no personal identifying data. [2]

For a handoff that must run directly from GEO, the exact primary accession command is:

```bash
# Inspect metadata only; do not download the complete archive by default.
curl -L 'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE196830' -o /tmp/GSE196830.html
```

For the bounded route used here, the key API settings are already encoded in `run_pilot.py`: `census_version='2025-11-08'`, organism `Homo sapiens`, dataset UUID `3faad104-2ab8-4434-816d-474d8d2641db`, `is_primary_data == True`, four explicit `cell_type` labels, `soma_joinid` selection, and an explicit marker-gene filter. The Census documentation describes this filter-and-slice pattern for sparse expression and metadata access. [6]

## Gaps for a next locked benchmark

No research statement or prior protocol was available in this task, so the pilot does not claim protocol replication. The slice uses four labels and a marker panel rather than all 14 study cell types. Neither analysis includes an external replication cohort, genotype-linked analyses, or a formal sample-size/power calculation. The companion follow-up design records a new donor-level validation question; the original statement is unavailable.

## References

[1]: https://onek1k.org/about "OneK1K official cohort description"
[2]: https://onek1k.org/terms "OneK1K terms and conditions of use"
[3]: https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE196830 "NCBI GEO GSE196830"
[4]: https://cellxgene.cziscience.com/collections/dde06e0f-ab3b-46be-96a2-a8082383c4a1 "CELLxGENE OneK1K collection"
[5]: https://www.science.org/doi/10.1126/science.abf3041 "Yazar et al., Science 2022, OneK1K study"
[6]: https://chanzuckerberg.github.io/cellxgene-census/notebooks/api_demo/census_query_extract.html "CELLxGENE Census query and extraction tutorial"
