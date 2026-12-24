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
| [OneK1K donor-held-out calibration](05-onek1k/README.md) | The [follow-up](05-onek1k/validation/primary.json) on **100 different donors and 4,552 cells** reports a paired log-loss change of +0.000353 (95% donor-bootstrap interval −0.000467 to +0.001415). Compare the two [pooled metrics](05-onek1k/validation/pooled_metrics.csv) rows to check the change. | The [prespecified test](05-onek1k/VALIDATION_DESIGN.md) did not confirm the pilot improvement. It used four coarse labels from a single cohort. External validity remains open. |

## Trace a reported number

Run the [offline review](tools/review_snapshot.py) from the repository root. It first checks the snapshot and local links. Then it compares selected README numbers with the archived summaries and checks that each source link on the claim line points to the file used in that check. Python 3.9 or later is enough. Use `python` in place of `python3` on Windows if needed.

```sh
python3 -B tools/review_snapshot.py
python3 -B tools/review_snapshot.py --json
```

Each JSON record identifies a README line, source files and their SHA-256 digests, the reported quantities and the limits of the comparison. Save the output alongside your review with the Git commit or archive identifier. The report includes the manifest digest for matching copies. The command returns a nonzero exit code and writes no report if a check fails.

To [cite one claim](#citing-a-work-sample), use the ID printed beside its
README line. For example, `follow_up` includes both the follow-up summary and
the pooled metrics that the checker used. Two links to valid files can still
point to the wrong sources. The checker expects each named inline link once
on the relevant claim line, including when several claims share a line.

| Question | What the review checks |
|---|---|
| Do both readings survive? | The abstract count and rounded figure percentages stay separate. The figure count stays unknown. The Qatar calculation uses the same denominator for both rows. |
| Do the totals agree? | The selected mapping, input, exclusions, included samples and directional subtotals reconcile. |
| Which benchmark is quoted? | Each unthresholded row is checked separately against its own counts. Population counts come from a different summary. |
| Was the demo kept unclassified? | Two distinct queue entries still show no classification or assigned codes. |
| Is the follow-up reported accurately? | The change agrees with the two pooled losses. The published interval spans zero and the README retains the negative finding. |

The check uses archived summaries and selected phrases in this README. It does not repeat the original analyses, verify source extraction, authenticate authorship, establish participant independence or review clinical claims. A deliberate change to wording or a new result may require updating the comparison and its tests. Keep the unresolved items in the [publication checklist](PUBLICATION.md) visible during review.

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

`--tracked` compares the file list with the Git index and flags tracked paths excluded by [the repository’s ignore rules](.gitignore). The integrity tests use synthetic fixtures. The reporting tests also use temporary copies of archived summaries. Neither command downloads data, queries external services or runs the analyses. A passing check cannot establish the origin of the files, the accuracy of a result or the availability of external references.

## Citing a work sample

When citing a portfolio artifact, identify the exact file and revision. Keep
the AI disclosure with any excerpt. The underlying studies and data providers
need their own citations. The working manuscript has no confirmed publication
or DOI in this repository.

Use the first command for an extracted archive or the second in a Git checkout.
Both print a Markdown citation with the scope, reported values, disclosure,
README line and file digests. Record your access date separately.

```sh
python3 -B tools/review_snapshot.py --cite follow_up
python3 -B tools/review_snapshot.py --cite follow_up --pin
```

The archive citation marks the revision unknown. With `--pin`, the checker
compares the manifest, README and cited files with their actual bytes at
local `HEAD` before printing commit-specific links. A mismatch stops the
export. This offline check cannot tell whether a local commit is public.
Confirm that the links work on GitHub before sharing.

To prepare the same information by hand, follow these steps.

1. In a clean checkout, record the full commit from `git rev-parse HEAD`.
   For an archive without Git history, use its recorded revision if known.
   Otherwise record the SHA-256 of the copy of `SHA256SUMS` you received
   and say the commit is unknown.
2. Copy the exact path and file digest from [SHA256SUMS](SHA256SUMS).
   For a known revision, link to
   `https://github.com/mikhaeelatefrizk/gulf-genomics-portfolio/blob/<commit>/<path>`.
   A branch link can change.
3. Include the sample title, the description “AI-assisted portfolio under
   review”, the revision or archive identifier, the file path and digest,
   and the date you accessed it. A matching digest establishes byte agreement
   with that inventory. It cannot establish authorship or independent review.

The release tests check that the five sample introductions and interview guide
display the provenance notice directly under the title and link to this section.

## Reviewing or updating this snapshot

- **Authorship.** Each work sample links to its own inputs, methods and limitations. Before making a first-person claim, record the commit, the work you personally reproduced, which sources you checked and any differences you found. Keep AI assistance explicit.
- **Privacy.** Keep private records, restricted CTGA exports, raw imports and credentials outside the checkout. Some analyses contact public services. Never send confidential inputs to them. Ignore rules cover common filenames only. Review staged changes, reports and logs for identifying details before sharing.
- **Integrity.** Review each intentional change before updating its checksum. From the root, `sha256sum README.md` shows the expected format for one file on Linux. Keep one lowercase SHA-256 digest, two spaces and a repository-relative path per line, sorted by path. Exclude `SHA256SUMS` itself. Stage new files before running `--tracked` and review the manifest diff alongside the changed files.
