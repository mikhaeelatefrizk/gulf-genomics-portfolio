# What can an Emirati cohort tell a pharmacy service before it orders a PGx test?

> **AI-assisted portfolio under review.** Manus generated the original code, ran the analyses and drafted the text. Independent reproduction by the owner and human scientific review remain unconfirmed. [Provenance and citation](README.md#citing-a-work-sample)

Start the interview with clopidogrel. The useful question for a service is how often an eligible drug initiator might carry a phenotype that calls for review. It is not how many residents should change treatment. Use the [Gulf pharmacogenomics analysis](03-gulf-pgx/README.md) to walk the interviewer from a published numerator to that distinction.

## Why Abu Dhabi is a relevant setting

Abu Dhabi’s Department of Health announced in September 2024 that pharmacogenomic reports would be available to providers through Malaffi. The announcement described a panel of 23 pharmacogenes covering 128 medications [1]. Malaffi’s November 2025 FAQ distinguishes actionable findings from detailed guidelines and citations. Access is for eligible primary providers, with patient consent [2]. This portfolio uses published data; it has no connection to Malaffi records and no endorsement from those organizations.

## A three-minute demonstration

| Time | What to show | What the interviewer can verify |
|---|---|---|
| 0:00–0:45 | Open the clopidogrel source table next to the extracted cohort row. Name the population, assay and evaluable sample count. | The denominator is people, not chromosomes, and it belongs to one study. |
| 0:45–1:30 | Show both Emirati readings (119/298 vs 33.8% + 3.5%), then calculate the Qatar count (1,197 + 113)/6,045. Explain why acute coronary syndrome and/or PCI matters. | A guideline flag and an observed change of prescription are different endpoints. |
| 1:30–2:15 | Change the question to warfarin. Show which inputs a dose algorithm needs that a marginal allele-frequency table does not provide. | The analysis declines to report a number its data cannot identify. |
| 2:15–3:00 | Show the versioned code, QC output, and one example of a row excluded from comparison. | The interviewer can check what was computed and rerun it without trusting a slide. |

For a **pharmacy or precision-medicine team**, spend the remaining time on assay coverage, missing phenotypes and what constitutes a useful alert. For a **bioinformatics lab**, follow one sample through the RNA-seq or GIAB workflow and explain the denominator behind its headline. For an **AI group**, use the new [OneK1K benchmark](05-onek1k/README.md) to discuss donor-level evaluation, not performance in Emiratis. It is a methods demonstration; a UAE cohort would be needed to evaluate local transfer.

## What a local validation study would measure

Propose an appropriately approved analysis inside an authorized care environment. For **eligible drug initiators**, distinguish those tested, those with an interpretable result, those meeting a guideline criterion, those reviewed by a clinician, and those whose prescription actually changed. Report each denominator, the interval between result and prescribing, and reasons for non-action. Co-medications, contraindications, comorbidities and monitoring belong in that review; genotype alone is insufficient [3]. None of these local service outcomes was measured by this portfolio.

## References

[1]: https://www.doh.gov.ae/en/news/doh-enables-healthcare-providers-to-personalised-treatment-options-through-pharmacogenomic-reports "Department of Health – Abu Dhabi: pharmacogenomic reports, September 2024"
[2]: https://www.malaffi.ae/faq-end-users/pharmacogenomics-reports/ "Malaffi: pharmacogenomics reports for end users, November 2025"
[3]: https://www.doh.gov.ae/-/media/BD945B3E01D540B4ABAA851C366D4E89.ashx "Department of Health – Abu Dhabi pharmacogenomics guideline"
