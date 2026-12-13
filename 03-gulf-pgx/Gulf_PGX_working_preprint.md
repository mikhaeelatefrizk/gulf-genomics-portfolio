# How often might a Gulf pharmacy service encounter a clopidogrel-relevant CYP2C19 phenotype?

**An aggregate-data reanalysis of two Emirati cohorts and the Qatar Genome Programme.** Working manuscript for human review, 13 December 2026. Not peer reviewed, submitted or posted. No human byline or affiliation has been assigned.

## Abstract

Genotype prevalence can help plan a pharmacogenomics service, but it does not measure prescribing changes. We re-examined published data from 100 Emiratis sequenced with a targeted panel, 298 Emiratis studied by exome sequencing, and 6,045 Qatari participants studied by whole-genome sequencing [1] [2] [3]. In Qatar, 1,310 participants had a reported CYP2C19 intermediate- or poor-metabolizer phenotype: 216.7 per 1,000 (Wilson 95% interval 206.5–227.3). In the 298-person Emirati study, the abstract’s count implies 39.93%, whereas Figure 4 displays 37.3% for the same grouping. Four nucleotide-matched variants could be compared across the Qatari supplementary table, gnomAD and 1000 Genomes. The cohorts and reference panels do not provide the drug exposure, clinical indication or prescribing decisions needed to estimate actual treatment changes.

## Cohorts and methods

The 2020 Emirati study recruited 100 healthy participants at Tawam Hospital, Al-Ain, and targeted coding and splice regions in 100 pharmacogenes. Its panel did not cover the CYP2C19*17 promoter marker or the VKORC1 −1639G>A site. The 2024 study examined 11 clopidogrel-related variants in four genes in 298 healthy adult Emiratis. Neither sample was a cohort of clopidogrel initiators. The Qatar study used phased genomic data from 6,045 participants after quality control. We used its phenotype-specific counts rather than the table’s total across phenotypes [1] [2] [3].

For the 2020 supplement, a structured extraction retained 104 complete variant rows and 226 diplotype-frequency rows with the printed labels and source lines. A proportion of alleles and a proportion of people are not interchangeable. Composite or irregular rows were not silently treated as resolved haplotypes. For the 2024 study we separated the table’s identifier, its canonical counterpart and the reported frequency; we read the abstract and Figure 4 independently. For Qatar, we transcribed phenotype counts and indexed the supplement by cell coordinate. PharmVar and ClinPGx/CPIC informed a focused nine-entry crosswalk, not new participant-level diplotype calls [4] [5] [6].

We defined the clopidogrel flag as a study-reported CYP2C19 intermediate (IM) or poor metabolizer (PM). The motivating indication was acute coronary syndrome and/or percutaneous coronary intervention (ACS/PCI), for which the 2022 CPIC guideline addresses patients with available genotype results. Its recommendations are not identical in other indications [5]. For warfarin the endpoint was a reported VKORC1 AA or GA genotype, not a dose adjustment. We calculated rates as 1,000 × numerator/denominator and two-sided 95% Wilson score intervals for exact counts. These intervals do not address selection, assay error or conflicting source information. We did not pool cohorts.

## How many people carry a review flag?

| Source and endpoint | Observation | Per 1,000 cohort members | Interpretation |
|---|---|---:|---|
| Emirati 2024: CYP2C19 IM/PM, abstract | 119 of 298; described as approximately 37% | 399.3 if the count is correct | Conflicts with Figure 4. |
| Emirati 2024: CYP2C19 IM/PM, Figure 4 | IM 33.8% + PM 3.5%; no exact count printed | 373 from rounded percentages | Alternative reading of the same cohort, not a confidence bound. |
| Qatar 2022: CYP2C19 IM/PM | IM 1,197 + PM 113 of 6,045 | 216.7 (206.5–227.3) | Rapid and ultrarapid groups are outside this flag. |
| Qatar 2022: VKORC1 AA/GA | AA 1,596 + GA 2,799 of 6,045 | 727.0 (715.7–738.1) | A genotype that can inform a dosing algorithm, not 727 dose changes. |

The Emirati paper’s figure gives rounded category percentages, not the integer counts needed to adjudicate the discrepancy [2] [7]. The Qatar table’s all-group count of 3,509 includes 1,804 rapid and 395 ultrarapid metabolizers in addition to the 1,310 IM/PM participants. Using 3,509 for this clopidogrel question would count two groups the endpoint does not include [3].

Suppose a service saw **1,000 eligible ACS/PCI patients** in whom clopidogrel was being considered, each had an interpretable result, and their phenotype distribution matched a source cohort. The Qatari distribution would imply about **217 IM/PM reviews**. The Emirati abstract and figure would imply **399 or 373 reviews**, respectively. These are conditional scenarios, not an estimate for Abu Dhabi or a range of treatment effects. Actual switches depend on the drug originally intended, contraindications and the clinician’s decision. For warfarin, joint genotypes, clinical covariates, baseline dosing and subsequent INR monitoring are missing. The number needing a different dose cannot be recovered from the 4,395 AA/GA genotypes [5] [6].

## Allele-frequency comparisons

For five specified biallelic variants we obtained genome allele counts (AC) and allele numbers (AN) from gnomAD v4 on GRCh38 and calculated them from Phase 3 VCFs on GRCh37. For Qatar we required matching chromosome, position, REF and ALT in supplementary sheet S15. The cross-build public-reference join required the same marker and nucleotide alleles with each build’s own position [3] [8] [9]. The table reports **ALT frequency**, not carrier prevalence. Differences in ascertainment, coverage and population composition preclude attributing the differences to nationality.

| Gene and marker | Genomic ALT | Qatar S15 | gnomAD genomes, global | 1000 Genomes Phase 3, all |
|---|---|---:|---:|---:|
| CYP2C19 rs4244285 | A | 11.1% | 16.79% | 22.14% |
| CYP2C9 rs1057910 | C | 5.3% | 4.94% | 4.85% |
| SLCO1B1 rs4149056 | C | 23.2% | 12.04% | 8.77% |
| CYP4F2 rs2108622 | T | 42.4% | 22.97% | 23.68% |
| VKORC1 rs9923231 | T | Not present in S15 | 31.90% | 35.56% |

For rs4244285 the A-allele counts were 25,442/151,494 in gnomAD genomes and 1,109/5,008 in Phase 3. Emirati 2020 Table 3 gives 0.151 for the marker; Emirati 2024 Table 2 gives 19.3%. The tables do not supply REF/ALT and AC/AN together, so we retain those source readings separately and do not infer a phenotype from them. We record the 2024 Table 2 spelling `rs1224856` alongside canonical CYP2C19*17 `rs12248560`. Several other entries exceed 50% under a column labelled “MAF”; we do not reinterpret these as oriented minor-allele frequencies [1] [2] [4].

## What would establish clinical impact?

An approved service evaluation would need eligible initiators, the assay and callable haplotypes, indication, intended drug or dose before the result, clinician review and the decision actually made. Test coverage, interpretable results, alerts and prescription changes should each have a denominator. For warfarin, clinical covariates and downstream INR would be needed to evaluate dosing performance. This analysis establishes none of those outcomes; it makes the assumptions behind a service-planning estimate checkable.

## Data, code and contributions

The companion repository contains source URLs and hashes, selected numeric extracts, a crosswalk, population-specific reference counts, and scripts for the calculations and figure. It does not redistribute the original workbooks, source figure or participant-level Gulf data. The checked-in reference counts are the analysis snapshot; live services may change. No new participants were recruited. No PharmCAT calls were made. Manus AI assisted with research, code, execution, checks and writing. Human scientific review, authorship, affiliation, funding and competing-interest declarations have not been supplied or approved. The draft is not clinical guidance.

## References

[1]: https://www.nature.com/articles/s41598-020-78231-3 "Al-Mahayri et al. Variation in 100 relevant pharmacogenes among Emiratis. Scientific Reports, 2020."
[2]: https://link.springer.com/article/10.1186/s40246-023-00568-3 "Khasawneh et al. Emirati clopidogrel pharmacogenomics cohort. Human Genomics, 2024."
[3]: https://www.nature.com/articles/s41525-022-00281-5 "Jithesh et al. Pharmacogenomics in the Qatar Genome Programme. npj Genomic Medicine, 2022."
[4]: https://www.pharmvar.org/gene/CYP2C19 "PharmVar: CYP2C19 allele definitions."
[5]: https://www.clinpgx.org/guidelineAnnotation/PA166104948 "ClinPGx: CPIC clopidogrel and CYP2C19 guideline, 2022 update."
[6]: https://www.clinpgx.org/guidelineAnnotation/PA166104949 "ClinPGx: CPIC warfarin and CYP2C9, CYP4F2 and VKORC1 guideline, 2017 update."
[7]: https://cdn.ncbi.nlm.nih.gov/pmc/blobs/0cdb/10765826/fb6c0112974b/40246_2023_568_Fig4_HTML.jpg "Khasawneh et al., original Figure 4."
[8]: https://gnomad.broadinstitute.org/ "gnomAD browser: v4 genomes, gnomad_r4."
[9]: https://www.internationalgenome.org/data-portal/data-collection/phase-3 "IGSR: 1000 Genomes Project Phase 3 data collection."
