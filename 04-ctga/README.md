# Emirati CTGA source audit and a two-variant ClinVar demonstration

> **AI-assisted portfolio under review.** Manus generated the original code, ran the analyses and drafted the text. Independent reproduction by the owner and human scientific review remain unconfirmed. [Provenance and citation](../README.md#citing-a-work-sample)

As of **2026-12-13**, the 2023 UAE paper supports the historical claim that **235 of 1,365 Emirati CTGA variants (17.2%) were absent from both dbSNP and ClinVar as of 2022-12-29**. I did not find an openly redistributable file containing those 235 records, and I did not submit CTGA searches or copy CTGA records. The current CAGS page is a public search interface, not a documented bulk download with redistribution terms.

This track delivers a small annotation implementation for **user-supplied GRCh38 VCF data** and a two-record audit using independent public ClinVar records. The demo is explicitly **NOT an analysis of the CTGA 235**.

## What was verified about the 2023 UAE paper

The peer-reviewed paper is Bizzari et al., *Frontiers in Genetics* 14:1177204, published 2023-05-04. It reports 665 Emirati conditions, 1,365 variants in 844 genes, and 11,875 subjects in the historical CTGA snapshot. Its comparison used dbSNP and ClinVar data last updated 2022-12-29. The paper states that 235 variants were absent from both resources and that a complete variant list could be downloaded from the CTGA search page at that time. [1]

The 235 number is therefore a **dated historical membership claim**, not a current count. It does not prove that the same 235 records are available today, nor does the paper publish their identifiers in the article text or supplement. The peer-reviewed paper reports 307 CTGA pathogenic/likely-pathogenic variants that were benign, VUS, missing a significance, or absent from ClinVar; the preprint contains earlier nearby counts, so this audit uses the final peer-reviewed value. [1] [2]

The primary-publication supplement contains two items, not a variant-level extract of the 235:

| Article item | Content stated by the paper | Publisher filename exposed in XML |
|---|---|---|
| Supplementary Table S1 | List of 665 genetic phenotypes reported in Emirati subjects | `Table1.XLSX` |
| Supplementary Table S2 | 20 most frequent HPO terms in Emirati patients with non-multifactorial disorders | `Table2.XLSX` |

The publisher article and XML expose the supplement landing section and the two filenames. The current rendered page did not expose a stable direct XLSX URL in the public HTML, so these files are referenced but not copied into this track. The article itself is CC BY 4.0; that license does not by itself grant redistribution rights for CTGA database records or any separately hosted database content. [1] [3]

## Current CTGA/CAGS access and terms

A direct unauthenticated GET of `https://cags.org.ae/en/search-database` returned HTTP 200 on 2026-12-13. The public HTML exposes quick/advanced search controls and POST forms whose action is `/GetSearch`. I did not submit those forms, enumerate result pages, infer undocumented endpoints, or download records. The page displays a citation request for CTGA and `© CAGS 2026. All rights reserved.` It does not display a bulk-file license, a permission to redistribute records, a current record count, a schema, or build/identifier documentation. [4]

The paper calls CTGA “open access” and says users are encouraged to perform their own analyses. The current CAGS page provides a citation instruction but no explicit redistribution permission. Treat the database as **queryable for permitted individual use, with redistribution permission unresolved**. For a real CTGA analysis, obtain the current extract through the CAGS interface under its terms or through written permission from the data owner. Keep the extract outside this portfolio unless redistribution is explicitly authorized.

## Independent audit example, not CTGA

`examples/clinvar_demo.grch38.vcf` contains two public ClinVar VCV records, with no sample genotypes or personal data:

| ClinVar identifier | GRCh38 allele | ClinVar membership evidence |
|---|---|---|
| VCV000053941 | 7:117666998 G>A | NCBI ClinVar ESummary record; CFTR c.4333G>A, p.Asp1445Asn |
| VCV000054069 | 7:117536663 A>T | NCBI ClinVar ESummary record; CFTR c.859A>T, p.Asn287Tyr |

The live run on 2026-12-13 produced two VEP-present rows and two gnomAD-present rows. gnomAD v4 (`gnomad_r4`) returned the following **allele counts and proportions**, not percentages:

| Variant | gnomAD genomes AC/AN/AF | gnomAD exomes AC/AN/AF | AlphaMissense via VEP |
|---|---:|---:|---|
| 7-117666998-G-A | 112 / 152,148 / 0.0007361253516313063 | 247 / 1,461,724 / 0.00016897854861793336 | 0.0987, likely_benign |
| 7-117536663-A-T | 1 / 152,186 / 0.000006570906653700077 | 12 / 1,458,926 / 0.000008225228695629525 | 0.0981, likely_benign |

These values are in [demo_annotations.tsv](demo_annotations.tsv). The ClinVar records are independent of CTGA and do not establish any relationship to the UAE paper or its 235 variants. ClinVar’s own site says its submissions are not independently verified and are not for direct diagnostic use without genetics-professional review. [5]

## Implementation and data semantics

`annotate_variants.py` accepts a user-supplied VCF and writes one row per ALT allele. The tested profile requires **GRCh38** so that input coordinates, Ensembl REST, and gnomAD v4 use the same build. `chr` prefixes are removed, mitochondrial `MT` is normalized to `M`, and shared leading/trailing bases are trimmed to a minimal representation. Full left alignment still requires the user to supply the correct reference FASTA and should be done before annotation for indels in repetitive sequence.

The wrapper calls the public Ensembl VEP REST `POST /vep/homo_sapiens/region` endpoint with `canonical`, `mane`, `hgvs`, `variant_class`, `pick`, and `AlphaMissense=1`. VEP reports Ensembl transcript identifiers and versioned HGVS c./p. strings. The REST documentation states that AlphaMissense is a computational prediction for single-nucleotide missense variants and identifies its CC BY terms. [6]

The wrapper queries the public gnomAD GraphQL endpoint for `gnomad_r4` and records genome and exome `AC`, `AN`, and `AF` separately. `AC` and `AN` are allele counts; `AF` is the allele-frequency proportion. A variant absent from the selected gnomAD dataset is recorded as `gnomad_status=absent`. A transport, HTTP, or API failure is recorded as `gnomad_status=missing`; it is not silently converted to zero. gnomAD v4 is GRCh38 and the current browser displayed v4.1.2 on the audit date. gnomAD’s terms state that its primary data are CC0/public domain, request attribution, prohibit re-identification, and may contain annotations with separate restrictions. [7] [8]

AlphaMissense licensing needs source-specific care. The Google DeepMind repository says its predictions are CC BY 4.0, while the current AlphaMissense web resource states that its database is CC BY-NC-SA 4.0 for non-commercial research. This track avoids shipping an AlphaMissense score file. It obtains the score from Ensembl VEP at run time and records the source and date in the output. If a local AlphaMissense cache is used, follow the terms attached to the exact source and version and do not assume commercial redistribution rights. Scores are computational predictions, not diagnoses. [9] [10]

`evidence_worksheet_template.tsv` is a manual evidence worksheet. It separates population evidence, functional evidence, computational evidence, case enrichment, segregation, ClinVar review status, and ClinGen VCEP/gene-specific rules. It includes a double-counting check. AlphaMissense is computational support only. The worksheet does not calculate ACMG/AMP classifications, diagnoses, or clinical actions automatically.

## Reproduce the run

The only Python dependency is `requests`. The supplied sandbox did not have pytest installed, so the exact tests actually run were the dependency-free test functions invoked by `run_demo.sh`.

```bash
cd 04-ctga  # from the repository root
python3 -m pip install -r requirements.txt
bash run_demo.sh
```

For a user-supplied VCF:

```bash
python3 annotate_variants.py input.grch38.vcf output.tsv \
  --assembly GRCh38 --gnomad-dataset gnomad_r4 --public-query-authorized
```

The tested run passed eight unit checks, including minimal representation, `chr` normalization, build mismatch rejection, present gnomAD counts, and absent-versus-missing status semantics. These eight checks include three regression cases for service errors, exact VEP allele matching without transmitting private IDs, and rejection of unsupported or symbolic alleles. The live demo annotated **2 input records**, with **2/2 VEP present**, **2/2 gnomAD present**, and **2/2 AlphaMissense missense scores returned**. No CTGA record, raw genotype, or restricted endpoint response is included.

## Source and permission notes

All web access checks and live demo queries above were performed 2026-12-13. Source links are retained for handoff. NIST describes GIAB benchmark calls as public files on its FTP release tree and identifies HG001/NA12878 and other reference samples; no GIAB file was needed for this two-record increment. [11]

Before any larger run, record the exact assembly, gnomAD dataset, Ensembl REST response date, VEP release if using local VEP, transcript set, ClinVar release/VCV version, and AlphaMissense source/license. Never interpret an absent record as benign, and never turn a computational score or database classification into an automatic diagnosis.

## Human review queue

Run `python3 review_queue.py demo_annotations.tsv demo_review_queue.tsv` from this directory. [The output](demo_review_queue.tsv) orders *review tasks*, not clinical severity: technical mismatches first, unverified coverage next, then gene–condition evidence review. Both public examples reach manual evidence review. Neither receives an ACMG code or a clinical classification. Consult [ClinGen’s SVI resources](https://clinicalgenome.org/working-groups/sequence-variant-interpretation/) for current gene-specific rules and [ClinGen’s PP3/BP4 recommendations](https://clinicalgenome.org/docs/calibration-of-computational-tools-for-missense-variant-pathogenicity-classification-and-clingen-recommendations-for-pp3-bp4-cri/) before interpreting any prediction. Clinical labels require condition-specific review; no participant was diagnosed.

The annotation command transmits allele coordinates to public services. It strips input record IDs and sample fields. Do not use it for identifiable, protected, or restricted CTGA inputs unless the relevant permissions explicitly allow those third-party queries. A permitted local copy of a dataset does not itself authorize network disclosure. Keep those cases in an approved offline annotation environment.

## Files

- [README.md](README.md)
- [annotate_variants.py](annotate_variants.py)
- [run_demo.sh](run_demo.sh)
- [demo_annotations.tsv](demo_annotations.tsv)
- [evidence_worksheet_template.tsv](evidence_worksheet_template.tsv)
- [ClinVar demo VCF](examples/clinvar_demo.grch38.vcf)
- [Unit tests](tests/test_annotation.py)

## References

[1]: https://pmc.ncbi.nlm.nih.gov/articles/PMC10194840/ "Bizzari et al. 2023 peer-reviewed UAE CTGA paper"
[2]: https://www.medrxiv.org/content/10.1101/2023.03.03.23286732v1.full-text "Bizzari et al. 2023 preprint full text"
[3]: https://www.frontiersin.org/journals/genetics/articles/10.3389/fgene.2023.1177204/xml "Frontiers XML metadata with supplementary filenames"
[4]: https://cags.org.ae/en/search-database "Current CAGS CTGA search interface and citation notice"
[5]: https://www.ncbi.nlm.nih.gov/clinvar/docs/maintenance_use/ "NCBI ClinVar access and use"
[6]: https://rest.ensembl.org/documentation/info/vep_region_post "Ensembl REST VEP region endpoint"
[7]: https://gnomad.broadinstitute.org/ "Current gnomAD browser and release selector"
[8]: https://gnomad.broadinstitute.org/policies "gnomAD terms and open science policy"
[9]: https://github.com/google-deepmind/alphamissense "Google DeepMind AlphaMissense repository and prediction license"
[10]: https://alphamissense.hegelab.org/ "Current AlphaMissense resource licensing and disclaimer"
[11]: https://www.nist.gov/programs-projects/genome-bottle "NIST Genome in a Bottle public benchmark source"
