# GSE242992 spinal ependymoma bulk RNA-seq: corrected subtype A versus B analysis

> **AI-assisted portfolio under review.** Manus generated the original code, ran the analyses and drafted the text. Independent reproduction by the owner and human scientific review remain unconfirmed. [Provenance and citation](../README.md#citing-a-work-sample)

The supplementary workbook starts its sample headers one column before its numeric data. Assigning headers by visible position rather than testing the expression vectors changes the biological interpretation. The selected mapping is the conventional one-cell Excel header shift: `SP-EPN 249` is assigned to the first numeric workbook vector, and the trailing `Column1` placeholder is not used as a sample label.

Three checks support the selection; comparison to the paper is within-cohort, not external validation. The 72 workbook numeric vectors match the 72 GEO count columns one-to-one after gene-symbol/Ensembl reconciliation. Sex-marker calls agree with recorded sex for 70 of 72 samples under the selected shift, versus 34 of 72 under the prior wrap. The selected shift gives an unadjusted A-minus-B profile that agrees with the published DEG table (Spearman 0.765; 77.3% sign agreement), whereas the prior wrap gives Spearman −0.231 and 42.5% sign agreement. The prior results are superseded and are not retained as credible.

## Corrected headline

The corrected run uses 69 labeled samples: 36 subtype A and 33 subtype B. Three samples without a published subtype label are excluded from the contrast. The DESeq2 model is `~ material_type + Sex + subtype`.

At `padj < 0.05` and `|log2FC| >= 1`, the corrected run finds 694 genes: 248 higher in subtype A and 446 higher in subtype B. The strongest A-up symbols include **ADAM33**, **NPR1**, **GREM1**, **ANKRD1**, **GABBR2**, **L1CAM**, and **KIRREL3**. The strongest B-up symbols include **SPON1**, **RASSF6**, **MYO3A**, and **CYP4F26P**. These are association results from processed count data, not causal or treatment-response evidence.

GO over-representation is reported in `results/GO_overrepresentation_all.tsv` and `results/GO_overrepresentation_padj02.tsv`. The thresholded run has 288 terms at `padj < 0.20`; the leading A-up terms include collagen-containing extracellular matrix, extracellular region, extracellular space, and cell adhesion.

## Mapping evidence and assembly

The source workbook is `Suppl_Table_3_RNASeq_counts` in the paper supplement. It contains 19,271 gene-symbol rows and 72 numeric vectors. Its first cell is `SP-EPN 249`, although that column contains gene symbols. The final numeric column is headed `Column1`.

`assemble_metadata.R` performs the assembly from the source directory. It reads the GEO count matrix, GEO SOFT records, the paper’s sample overview, the paper’s clinical subtype table, and the workbook count sheet. It matches GEO SOFT records to count-matrix columns by exact sample title and retains the GEO accession. It fingerprints every workbook numeric vector against every GEO count column after mapping Ensembl IDs to symbols and aggregating duplicate symbols. It requires a unique one-to-one assignment without relying on column order.

The fingerprint is unique for all 72 vectors. Spearman correlations range from 0.999792 to 0.999945. The smallest gap between the best and second-best log-scale RMSE is 0.519. The detailed result is [`results/mapping_fingerprint.tsv`](results/mapping_fingerprint.tsv).

The fingerprint identifies the GEO count vector for each workbook vector. The sample label decision is then tested as two prespecified candidates:

- **Selected conventional header shift:** the first workbook header cell, `SP-EPN 249`, labels the first numeric vector; the next 71 numeric vectors receive the following 71 sample headers; the trailing `Column1` is discarded.
- **Rejected prior wrap:** the numeric sample headers are used directly and `SP-EPN 249` is wrapped to the final vector.

The selected candidate has 70/72 sex-marker agreements, published-DE Spearman 0.765, and 77.3% published-DE sign agreement. The rejected candidate has 34/72, −0.231, and 42.5%, respectively. These values are in [`results/mapping_validation.tsv`](results/mapping_validation.tsv). The marker-level calls are in [`results/sex_marker_validation.tsv`](results/sex_marker_validation.tsv).

The delivered [`sample_table.tsv`](sample_table.tsv) contains only the identifiers and analysis variables needed for this track: `sample_id`, `sample_title`, GEO accession, SP-EPN ID, sex, material type, subtype, and the mapping note. Unnecessary clinical details are not included. The analysis outputs use the same restricted fields.

## Sources and portable fetch/checksum

The dataset is GEO series [GSE242992](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE242992). The primary paper is Neyazi et al., *Acta Neuropathologica* 147:22 (2024), PMID 38265489, DOI [10.1007/s00401-023-02668-9](https://doi.org/10.1007/s00401-023-02668-9), with open full text at [PMC10808175](https://pmc.ncbi.nlm.nih.gov/articles/PMC10808175/).

Source URLs, access records, and licenses are in [`source_manifest.tsv`](source_manifest.tsv). SHA-256 values are in [`source_sha256.txt`](source_sha256.txt). To fetch the same inputs outside the delivered folder:

```bash
TRACK="$PWD"  # start in 01-rnaseq
export RNASEQ_SOURCE_DIR="$HOME/gulf-inputs/rnaseq"
mkdir -p "$RNASEQ_SOURCE_DIR"
cd "$RNASEQ_SOURCE_DIR"
curl -L --fail --silent --show-error -o GSE242992_SP-EPN_raw_RNA_countMatrix_72samples.csv.gz \
  'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE242nnn/GSE242992/suppl/GSE242992_SP-EPN_raw_RNA_countMatrix_72samples.csv.gz'
curl -L --fail --silent --show-error -o GSE242992_family.soft.gz \
  'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE242nnn/GSE242992/soft/GSE242992_family.soft.gz'
curl -L --fail --silent --show-error -o supplement.xlsx \
  'https://static-content.springer.com/esm/art%3A10.1007%2Fs00401-023-02668-9/MediaObjects/401_2023_2668_MOESM2_ESM.xlsx'
sha256sum -c "$TRACK/source_sha256.txt"
cd "$TRACK"
```

The expected hashes are recorded in `source_sha256.txt`. The source files are not redistributed.

## Reproduce the corrected track

From the track directory:

```bash
export RNASEQ_SOURCE_DIR="$HOME/gulf-inputs/rnaseq"
Rscript run_analysis.R
```

`run_analysis.R` invokes `assemble_metadata.R` before DESeq2. To assemble metadata alone:

```bash
RNASEQ_ROOT="$PWD" RNASEQ_SOURCE_DIR="$HOME/gulf-inputs/rnaseq" \
  Rscript assemble_metadata.R
```

The workflow starts from GEO’s processed, non-normalized featureCounts integer matrix. It checks integer counts, removes Ensembl version suffixes, collapses duplicate Ensembl IDs by summation when needed, filters genes with `rowSums(counts >= 10) >= 33`, and runs DESeq2 with median-of-ratios size factors. Ensembl IDs remain the primary result key; symbols and Entrez IDs are added through `org.Hs.eg.db`.

## Delivered outputs

The corrected numerical summary is [`results/run_summary.tsv`](results/run_summary.tsv). The complete DESeq2 table is [`results/DESeq2_subtypeA_vs_B_all.tsv`](results/DESeq2_subtypeA_vs_B_all.tsv). The thresholded table is [`results/DEG_significant_padj005_absLFC1.tsv`](results/DEG_significant_padj005_absLFC1.tsv). Top-direction tables are [`results/top50_up.tsv`](results/top50_up.tsv) and [`results/top50_down.tsv`](results/top50_down.tsv).

QC and effect displays are [`figures/PCA_subtype_material.png`](figures/PCA_subtype_material.png), [`figures/library_size_qc.png`](figures/library_size_qc.png), [`figures/sample_distance_heatmap.png`](figures/sample_distance_heatmap.png), [`figures/dispersion_plot.png`](figures/dispersion_plot.png), [`figures/volcano_effect_display.png`](figures/volcano_effect_display.png), and [`figures/MA_plot.png`](figures/MA_plot.png). The executed command log is [`results/run.log`](results/run.log), and package/session details are in [`results/sessionInfo.txt`](results/sessionInfo.txt).

This is a count-level reanalysis. Raw FASTQ/SRA processing, alignment, featureCounts generation, raw-read QC, survival analysis, methylation analysis, and Reactome GSEA were not run.
