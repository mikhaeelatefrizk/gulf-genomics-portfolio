# Gulf genomics portfolio | Mikhaeel Atef Rizk

**How many clopidogrel prescriptions might warrant a pharmacogenomics review?** A study of 298 healthy Emiratis offers two different answers to a more basic question. Its abstract gives 119 intermediate or poor CYP2C19 metabolizers (39.93%); its figure reports 33.8% intermediate plus 3.5% poor (37.3%). A pharmacy service should not use either as a settled UAE rate. The [flagship analysis](03-gulf-pgx/README.md) traces both readings to source and separates a *potential review* from an *actual change in treatment*.

[Read the manuscript draft](03-gulf-pgx/Gulf_PGX_working_preprint.md) · [Use the three-minute UAE interview walkthrough](UAE-INTERVIEW.md) · [See what is required before publication](PUBLICATION.md)

## Five work samples

| Work sample | What ran and what it shows |
|---|---|
| [Gulf pharmacogenomics](03-gulf-pgx/README.md) · pharmacy / precision medicine | Three Gulf cohorts; focused PharmVar/CPIC mapping and five gnomAD/1000 Genomes marker comparisons. In Qatar, 1,197 intermediate + 113 poor metabolizers among 6,045 participants gives **216.7 per 1,000**, not a count of changed prescriptions. |
| [Spinal ependymoma RNA-seq](01-rnaseq/README.md) · R / translational research | Reconciled 72 GEO count columns with shifted supplementary headers. In 69 subtype-labelled tumors, adjusted DESeq2 found **694 genes** at BH-adjusted *p* < 0.05 and absolute log2 fold change ≥ 1 (248 higher in A, 446 in B). Includes count QC, GO enrichment and figures; no raw-read processing or independently validated biomarkers. |
| [GIAB calling and population PCA](02-germline/README.md) · NGS / workflow engineering | Full HG002 chr21 calling from the original alignments: **97.02% precision, 89.69% sensitivity** in scorable GIAB confident regions. The separate interval BWA/Nextflow/VEP workflow ran natively and in Docker and had **8.09% precision**, not 97.02%. PLINK2 PCA: 2,504 people, 1,483 LD-pruned SNPs across 22 autosomes. |
| [CTGA source audit and ClinVar demo](04-ctga/README.md) · variant interpretation | The paper’s 235 UAE variants are a historical set, not a verified redistributable input. **Zero CTGA records used.** Two independent ClinVar CFTR variants demonstrate VEP, gnomAD, AlphaMissense and a manual evidence queue; no clinical classifications assigned. |
| [OneK1K donor-held-out calibration](05-onek1k/README.md) · single-cell / machine learning | The pilot suggested temperature scaling helped. In a follow-up on **100 different donors and 4,552 cells**, the paired log-loss change was +0.000353 (95% donor-bootstrap interval −0.000467 to +0.001415). No supported improvement on the primary endpoint. Four coarse labels from one cohort, not external validation. |

For an Abu Dhabi pharmacy or implementation team, start with the two Emirati readings and end with what a verified prescribing change would require. For a UAEU or MBRU research interview, show the [RNA sample-mapping test](01-rnaseq/results/mapping_validation.tsv) before the volcano plot. For a workflow role, compare the [chromosome benchmark](02-germline/results/chr21/rtg_summary.txt) with the [interval benchmark](02-germline/results/native-pilot/benchmark/rtg-vcfeval.summary.txt). For an MBZUAI methods discussion, show the [prespecified donor validation](05-onek1k/VALIDATION_DESIGN.md) before its result. These are suggested audiences, not affiliations or endorsements.

## Reproduce it; then describe your own contribution

Each track documents its input sources, software, commands, results and limits. From a fresh copy, `python3 tools/verify_release.py` verifies package bytes before analysis (Python 3.9+). The original public inputs remain with their providers. No restricted CTGA extracts or private patient records are in the package.

This is an **AI-assisted portfolio prepared for Mikhaeel**. Manus generated code, executed analyses and drafted the text. It is not evidence that the applicant independently wrote or ran the work. Before using a first-person CV claim, rerun the relevant track, check it against its source, record the commit and your review, and explain one methodological choice without the README.

**CV wording after personally rerunning and reviewing the RNA track:** “Reproduced an AI-assisted R/DESeq2 analysis of 69 spinal ependymoma tumors; verified the sample mapping and tested subtype-associated expression and GO enrichment.” For PGx, after checking the primary papers and recalculating the rates: “Audited published Emirati and Qatari pharmacogenomic frequencies, distinguishing CYP2C19 review flags from prescribing outcomes.” Until then, describe this as an **AI-assisted portfolio under review**, not a publication or independent research experience.
