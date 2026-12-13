# Gulf genomics portfolio | Mikhaeel Atef Rizk

**AI-assisted portfolio under review.** Manus generated the original code, ran the analyses and drafted the text for Mikhaeel. Independent reproduction by Mikhaeel and human scientific review remain unconfirmed. The manuscript is a working draft. These examples are for research discussion only.

**How many clopidogrel prescriptions might warrant a pharmacogenomics review?** A study of 298 healthy Emiratis gives two different answers to a more basic question. Its abstract reports 119 intermediate or poor CYP2C19 metabolizers (39.93%). Its figure reports 33.8% intermediate plus 3.5% poor (37.3%). The [Gulf pharmacogenomics analysis](03-gulf-pgx/README.md) traces [both readings](03-gulf-pgx/emirati_2024_conflicting_readings.csv) to the source. Neither establishes a UAE population rate or measures treatment changes.

[Read the manuscript draft](03-gulf-pgx/Gulf_PGX_working_preprint.md) · [Use the three-minute UAE interview walkthrough](UAE-INTERVIEW.md) · [See what is required before publication](PUBLICATION.md)

## Five work samples

| Work sample | Recorded result | Scope and limits |
|---|---|---|
| [Gulf pharmacogenomics](03-gulf-pgx/README.md) | The [Qatar table](03-gulf-pgx/qatar_2022_table1_focused.csv) gives 1,197 intermediate and 113 poor metabolizers among 6,045 participants, or **216.7 per 1,000**. | The analysis covers three Gulf cohorts, focused PharmVar/CPIC mapping and five marker comparisons. Prescription changes were unobserved. |
| [Spinal ependymoma RNA-seq](01-rnaseq/README.md) | After [checking the mapping](01-rnaseq/results/mapping_validation.tsv) of 72 count columns, the [DESeq2 summary](01-rnaseq/results/run_summary.tsv) reports **694 genes** in 69 subtype-labelled tumors, with 248 higher in A and 446 higher in B. | Thresholds were BH-adjusted *p* < 0.05 and absolute log2 fold change ≥ 1. The analysis began with counts and did not independently validate biomarkers. |
| [GIAB benchmark and population PCA](02-germline/README.md) | The [HG002 chromosome 21 benchmark](02-germline/results/chr21/rtg_summary.txt) reports **97.02% precision and 89.69% sensitivity** in scorable GIAB confident regions, using the original alignments. | The separate [interval workflow](02-germline/results/native-pilot/benchmark/rtg-vcfeval.summary.txt) had **8.09% precision**. The [PLINK2 analysis](02-germline/results/autosomal-pca/summary.tsv) covered 2,504 people and 1,483 LD-pruned SNPs across 22 autosomes. |
| [CTGA source audit and ClinVar demo](04-ctga/README.md) | The [manual review queue](04-ctga/demo_review_queue.tsv) contains two independent ClinVar CFTR examples. **Zero CTGA records used.** | The paper describes a historical set of 235 UAE variants. Redistribution remains unverified. No clinical classifications were assigned. |
| [OneK1K donor-held-out calibration](05-onek1k/README.md) | The [follow-up](05-onek1k/validation/primary.json) on **100 different donors and 4,552 cells** reports a paired log-loss change of +0.000353 (95% donor-bootstrap interval −0.000467 to +0.001415). | The [prespecified test](05-onek1k/VALIDATION_DESIGN.md) did not confirm the pilot improvement. It used four coarse labels from a single cohort. External validity remains open. |

## Check the files offline

Run these checks from the repository root with Python 3.9 or later. On Windows, use `python` if `python3` is unavailable. The verifier needs only the standard library.

```sh
python3 tools/verify_release.py
```

This checks the bytes of files listed in [SHA256SUMS](SHA256SUMS) and the local file links in Markdown, including images. It works in an extracted archive. In a Git checkout, use the stricter checks that also run in [CI](.github/workflows/verify-release.yml).

```sh
python3 tools/verify_release.py --tracked
python3 -m unittest discover -s tools -p 'test_*.py' -v
```

`--tracked` compares the file list with the Git index and flags tracked paths excluded by [the repository’s ignore rules](.gitignore). The tests use synthetic fixtures. Neither command downloads data, queries external services or runs the analyses. A passing check cannot establish the origin of the files, the accuracy of a result or the availability of external references.

## Reviewing or updating this snapshot

- **Authorship.** Each work sample links to its own inputs, methods and limitations. Before making a first-person claim, record the commit, the work you personally reproduced, which sources you checked and any differences you found. Keep AI assistance explicit.
- **Privacy.** Keep private records, restricted CTGA exports, raw imports and credentials outside the checkout. Some analyses contact public services. Never send confidential inputs to them. Ignore rules cover common filenames only. Review staged changes, reports and logs for identifying details before sharing.
- **Integrity.** Review each intentional change before updating its checksum. From the root, `sha256sum README.md` shows the expected format for one file on Linux. Keep one lowercase SHA-256 digest, two spaces and a repository-relative path per line, sorted by path. Exclude `SHA256SUMS` itself. Stage new files before running `--tracked` and review the manifest diff alongside the changed files.
