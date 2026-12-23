# Gulf pharmacogenomics: from a published count to a pharmacy review

> **AI-assisted portfolio under review.** Manus generated the original code, ran the analyses and drafted the text. Independent reproduction by the owner and human scientific review remain unconfirmed. [Provenance and citation](../README.md#citing-a-work-sample)

Start with the [working manuscript](Gulf_PGX_working_preprint.md). The same Emirati study gives two readings for CYP2C19 intermediate and poor metabolizers: **119/298 = 39.93%** from the abstract’s count, versus **37.3%** from Figure 4. No single estimate is presented as settled. In Qatar the relevant count is identifiable: **1,310/6,045**, or **216.7 per 1,000**. Neither result tells us how many prescriptions changed.

![Qatari genotype and phenotype flags and the unresolved Emirati source readings](figure_rates_per_1000.png)

| Question | Evidence |
|---|---|
| Where is the discrepancy? | [Source readings](emirati_2024_conflicting_readings.csv), [original figure](https://cdn.ncbi.nlm.nih.gov/pmc/blobs/0cdb/10765826/fb6c0112974b/40246_2023_568_Fig4_HTML.jpg), [2024 Table 2 transcription](emirati_clopidogrel_2024_table2.csv). |
| Which counts can be reproduced? | [Qatar phenotype counts](qatar_2022_table1_all_counts.csv), [focused rows](qatar_2022_table1_focused.csv), [fractions and intervals](calculated_rates_per_1000.csv). The Emirati interval is conditional on one source reading. |
| How were data harmonized? | [2020 numeric allele and diplotype rows](emirati_2020_focused_rows.tsv), [parsing exceptions](emirati_2020_unparsed_rows.tsv), [nine-entry clinical crosswalk](pgx_crosswalk.csv). This is not complete clinical curation of 100 genes. |
| How do public references compare? | [Matched comparison for five markers](selected_reference_comparison.csv), [gnomAD by population](gnomad_key_variants.csv), [1000 Genomes by superpopulation](1000g_key_variants.csv). Four Qatar S15 rows met the allele-matching rule; a missing row is not zero. |

## Reproduce

Start inside `03-gulf-pgx` on Linux with Python 3.12 and `pdftotext` (`poppler-utils`). `bcftools` with HTTPS support is needed only for a live 1000 Genomes refresh. Use a clean checkout. These steps regenerate the analysis using the checked-in public-reference snapshot.

```bash
python3 -m venv .venv
. .venv/bin/activate
pip install -r requirements.txt
export PGX_SOURCE_DIR="$HOME/gulf-inputs/pgx"
python fetch_sources.py               # verifies 5 inputs by SHA-256
python extract_2020.py                # numeric S3 rows and source line numbers
python extract_sources.py             # Table 1/2 and local workbook-cell exports
python compare_references.py          # allele-checked Qatar S15/reference join
python analysis.py                    # endpoint calculations and checks
MPLBACKEND=Agg python figure_rates.py
```

Optional live reference refresh: `python extract_1000g.py && python query_gnomad.py && python compare_references.py`. Check that all queries succeeded before using refreshed data. The [manifest](source_manifest.csv) pins input bytes. Complete workbook transcriptions are generated locally, not distributed. No participant-level Gulf genotyping, prospective prescribing outcomes or PharmCAT calls are included. See the [publication checklist](../PUBLICATION.md) before using the draft outside the private portfolio.
