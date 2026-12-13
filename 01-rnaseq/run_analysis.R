#!/usr/bin/env Rscript
# GSE242992: bulk RNA-seq DESeq2 analysis of spinal ependymoma transcriptomic subtypes
# Count-level start: this script begins from GEO's processed featureCounts integer matrix.
# It does not download or process SRA/raw reads.
options(stringsAsFactors = FALSE, width = 180)
set.seed(1)

suppressPackageStartupMessages({
  library(data.table)
  library(DESeq2)
  library(AnnotationDbi)
  library(org.Hs.eg.db)
  library(GO.db)
  library(ggplot2)
  library(ggrepel)
  library(pheatmap)
library(RColorBrewer)
})

`%||%` <- function(x, y) if (is.null(x) || length(x) == 0L || is.na(x)) y else x
args_all <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args_all, value = TRUE)
script_file <- if (length(file_arg)) sub("^--file=", "", file_arg[1]) else tryCatch(sys.frame(1)$ofile, error = function(e) NULL)
if (is.null(script_file) || is.na(script_file)) script_file <- "run_analysis.R"
root <- normalizePath(dirname(script_file), mustWork = FALSE)
if (!dir.exists(root) || !file.exists(file.path(root, "sample_table.tsv"))) root <- getwd()
work <- Sys.getenv("RNASEQ_SOURCE_DIR", path.expand("~/gulf-inputs/rnaseq"))
outdir <- file.path(root, "results")
figdir <- file.path(root, "figures")
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
dir.create(figdir, showWarnings = FALSE, recursive = TRUE)

# Rebuild and validate sample metadata on every run. This resolves the workbook's
# one-cell header artifact from count fingerprints and independent checks.
if (Sys.getenv("RNASEQ_SKIP_ASSEMBLY", "0") != "1") {
  Sys.setenv(RNASEQ_ROOT = root, RNASEQ_SOURCE_DIR = work)
  source(file.path(root, "assemble_metadata.R"), local = TRUE)
}

count_file <- file.path(work, "GSE242992_SP-EPN_raw_RNA_countMatrix_72samples.csv.gz")
meta_file <- file.path(root, "sample_table.tsv")
if (!file.exists(count_file)) stop("Missing count matrix: ", count_file)
if (!file.exists(meta_file)) stop("Missing sample table: ", meta_file)

# ---------- Input assembly and integer-count verification ----------
raw <- fread(count_file, check.names = FALSE)
stopifnot(ncol(raw) >= 3L, names(raw)[1] == "ensembl_id")
gene_id <- sub("\\..*$", "", raw[[1]])
counts <- as.matrix(raw[, -1, with = FALSE])
rownames(counts) <- gene_id
storage.mode(counts) <- "numeric"
if (anyDuplicated(rownames(counts))) {
  counts <- rowsum(counts, group = rownames(counts), reorder = FALSE)
}
if (anyNA(counts) || any(counts < 0) || any(counts != floor(counts))) {
  stop("Input is not a non-negative integer count matrix")
}
counts <- round(counts)
mode(counts) <- "integer"

meta <- fread(meta_file, sep = "\t", na.strings = c("", "NA", "NaN"), check.names = FALSE, data.table = FALSE)
if (!all(colnames(counts) %in% meta$sample_title)) stop("Not all count columns found in sample_table.tsv")
meta <- meta[match(colnames(counts), meta$sample_title), , drop = FALSE]
if (anyNA(meta$sample_id)) stop("Sample metadata alignment failed")
# Three RNA-seq samples have no published subtype label in Suppl. Table 9.
meta$analysis_use <- !is.na(meta$subtype) & meta$subtype %in% c("A", "B")
meta_analysis <- meta[meta$analysis_use, , drop = FALSE]
counts_analysis <- counts[, meta$analysis_use, drop = FALSE]
rownames(meta_analysis) <- meta_analysis$sample_id
meta_analysis$material_type <- factor(meta_analysis$material_type, levels = c("Cryo", "FFPE"))
meta_analysis$Sex <- factor(meta_analysis$Sex, levels = c("female", "male"))
meta_analysis$subtype <- factor(meta_analysis$subtype, levels = c("B", "A"))
if (anyNA(meta_analysis$material_type) || anyNA(meta_analysis$Sex)) stop("Missing design covariate in analyzed samples")
if (anyDuplicated(meta_analysis$`SP-EPN ID`)) stop("Duplicated biological replicate ID")
if (!identical(colnames(counts_analysis), meta_analysis$sample_title)) stop("Counts/metadata order mismatch")
colnames(counts_analysis) <- meta_analysis$sample_id

fwrite(meta, file.path(outdir, "sample_table_with_analysis_flag.tsv"), sep = "\t")
fwrite(meta_analysis, file.path(outdir, "sample_table_analyzed.tsv"), sep = "\t")
fwrite(data.table(sample_id = meta_analysis$sample_id,
                  sample_title = meta_analysis$sample_title,
                  geo_accession = meta_analysis$geo_accession,
                  subtype = meta_analysis$subtype,
                  material_type = meta_analysis$material_type,
                  sex = meta_analysis$Sex),
       file.path(outdir, "design_table.tsv"), sep = "\t")

# ---------- Design and confounding checks ----------
design_formula <- ~ material_type + Sex + subtype
mm <- model.matrix(design_formula, data = meta_analysis)
design_info <- data.frame(
  formula = deparse(design_formula), n_samples = nrow(meta_analysis), n_genes_input = nrow(counts_analysis),
  n_subtype_A = sum(meta_analysis$subtype == "A"), n_subtype_B = sum(meta_analysis$subtype == "B"),
  rank = qr(mm)$rank, columns = ncol(mm), full_rank = qr(mm)$rank == ncol(mm),
  biological_replicates_unique = !anyDuplicated(meta_analysis$`SP-EPN ID`)
)
fwrite(as.data.table(design_info), file.path(outdir, "design_diagnostics.tsv"), sep = "\t")
for (v in c("material_type", "Sex", "22q loss", "MGMT_promoter", "NF2 status")) {
  if (v %in% names(meta_analysis)) {
    tab <- as.data.frame.matrix(table(meta_analysis[[v]], meta_analysis$subtype, useNA = "ifany"))
    tab$level <- rownames(tab); rownames(tab) <- NULL
    fwrite(as.data.table(tab), file.path(outdir, paste0("confounding_", gsub("[^A-Za-z0-9]+", "_", v), ".tsv")), sep = "\t")
  }
}
# Explicit biological-replicate and subgroup counts.
rep_check <- data.table(
  n_rows = nrow(meta_analysis), n_unique_sp_epn = uniqueN(meta_analysis$`SP-EPN ID`),
  duplicated_sp_epn = anyDuplicated(meta_analysis$`SP-EPN ID`),
  n_A = sum(meta_analysis$subtype == "A"), n_B = sum(meta_analysis$subtype == "B"),
  n_unlabeled_excluded = sum(!meta$analysis_use), all_input_columns_integer = TRUE
)
fwrite(rep_check, file.path(outdir, "replicate_check.tsv"), sep = "\t")

# ---------- DESeq2 ----------
# Keep a gene if it has at least 10 counts in at least the smaller group size.
min_group <- min(table(meta_analysis$subtype))
keep <- rowSums(counts_analysis >= 10L) >= min_group
counts_filtered <- counts_analysis[keep, , drop = FALSE]
fwrite(data.table(filter_rule = paste0("rowSums(counts >= 10) >= ", min_group),
                  genes_input = nrow(counts_analysis), genes_retained = nrow(counts_filtered)),
       file.path(outdir, "count_filtering.tsv"), sep = "\t")

dds <- DESeqDataSetFromMatrix(countData = counts_filtered, colData = meta_analysis,
                              design = design_formula)
dds <- DESeq(dds, quiet = TRUE)
res <- results(dds, contrast = c("subtype", "A", "B"), alpha = 0.05, independentFiltering = TRUE)
res_df <- as.data.frame(res)
res_df$ensembl_id <- rownames(res_df)
res_df <- res_df[, c("ensembl_id", setdiff(names(res_df), "ensembl_id"))]

# Map Ensembl IDs to gene symbols and Entrez IDs. Keep Ensembl as the primary key.
ann <- AnnotationDbi::select(org.Hs.eg.db, keys = res_df$ensembl_id, keytype = "ENSEMBL",
                             columns = c("SYMBOL", "GENENAME", "ENTREZID"))
ann <- as.data.table(ann)[!is.na(ENTREZID)]
ann <- ann[!duplicated(ENSEMBL)]
res_df <- merge(as.data.table(res_df), ann, by.x = "ensembl_id", by.y = "ENSEMBL", all.x = TRUE, sort = FALSE)
res_df <- res_df[order(padj, pvalue, na.last = TRUE)]
fwrite(res_df, file.path(outdir, "DESeq2_subtypeA_vs_B_all.tsv"), sep = "\t", na = "NA")
sig <- res_df[!is.na(padj) & padj < 0.05 & abs(log2FoldChange) >= 1]
fwrite(sig, file.path(outdir, "DEG_significant_padj005_absLFC1.tsv"), sep = "\t", na = "NA")
fwrite(res_df[order(-log2FoldChange)][1:min(50, nrow(res_df))], file.path(outdir, "top50_up.tsv"), sep = "\t", na = "NA")
fwrite(res_df[order(log2FoldChange)][1:min(50, nrow(res_df))], file.path(outdir, "top50_down.tsv"), sep = "\t", na = "NA")

# ---------- QC ----------
libsize <- data.table(sample_id = meta_analysis$sample_id, sample_title = meta_analysis$sample_title,
                      subtype = meta_analysis$subtype, material_type = meta_analysis$material_type,
                      library_size = colSums(counts_analysis), detected_genes = colSums(counts_analysis > 0))
fwrite(libsize, file.path(outdir, "sample_qc_metrics.tsv"), sep = "\t")
png(file.path(figdir, "library_size_qc.png"), 1800, 1100, res = 180)
print(ggplot(libsize, aes(x = reorder(sample_id, library_size), y = library_size / 1e6, fill = subtype)) +
        geom_col() + coord_flip() + facet_grid(. ~ material_type, scales = "free_y") +
        labs(x = "sample", y = "library size (million counts)", title = "Input library-size QC") + theme_bw(base_size = 11))
dev.off()

vsd <- vst(dds, blind = FALSE)
vsd_mat <- assay(vsd)
pca <- prcomp(t(vsd_mat), scale. = FALSE)
pca_df <- data.frame(sample_id = rownames(pca$x), PC1 = pca$x[,1], PC2 = pca$x[,2],
                     meta_analysis[rownames(pca$x), c("subtype", "material_type", "Sex"), drop = FALSE])
pca_var <- 100 * summary(pca)$importance[2, 1:2]
fwrite(as.data.table(pca_df), file.path(outdir, "PCA_coordinates.tsv"), sep = "\t")
png(file.path(figdir, "PCA_subtype_material.png"), 1800, 1300, res = 180)
print(ggplot(pca_df, aes(PC1, PC2, color = subtype, shape = material_type, label = sample_id)) +
        geom_point(size = 3, alpha = 0.9) +
        labs(title = "PCA of variance-stabilized counts", x = sprintf("PC1 (%.1f%%)", pca_var[1]), y = sprintf("PC2 (%.1f%%)", pca_var[2])) +
        theme_bw(base_size = 12))
dev.off()
# Sample-distance heatmap, with sample labels kept short for readable output.
sample_dists <- as.matrix(dist(t(vsd_mat)))
rownames(sample_dists) <- colnames(sample_dists) <- meta_analysis$sample_id
png(file.path(figdir, "sample_distance_heatmap.png"), 1800, 1600, res = 180)
pheatmap(sample_dists, annotation_col = meta_analysis[, c("subtype", "material_type"), drop = FALSE],
         annotation_row = meta_analysis[, c("subtype", "material_type"), drop = FALSE], show_rownames = FALSE, show_colnames = FALSE,
         main = "Sample distances (VST)", color = colorRampPalette(rev(brewer.pal(9, "Blues")))(100))
dev.off()
png(file.path(figdir, "dispersion_plot.png"), 1400, 1000, res = 180)
plotDispEsts(dds)
dev.off()

# ---------- Effect displays ----------
res_plot <- as.data.frame(res_df)
res_plot$neglog10padj <- -log10(pmax(res_plot$padj, .Machine$double.xmin))
res_plot$status <- "not significant"
res_plot$status[!is.na(res_plot$padj) & res_plot$padj < 0.05 & res_plot$log2FoldChange >= 1] <- "up in A"
res_plot$status[!is.na(res_plot$padj) & res_plot$padj < 0.05 & res_plot$log2FoldChange <= -1] <- "up in B"
res_plot$label <- ifelse(!is.na(res_plot$SYMBOL) & res_plot$status != "not significant", res_plot$SYMBOL, NA)
png(file.path(figdir, "volcano_effect_display.png"), 1800, 1400, res = 180)
print(ggplot(res_plot, aes(log2FoldChange, neglog10padj, color = status)) + geom_point(alpha = .55, size = 1.3) +
        scale_color_manual(values = c("not significant" = "grey70", "up in A" = "#B2182B", "up in B" = "#2166AC")) +
        geom_vline(xintercept = c(-1,1), linetype = 2, color = "grey40") + geom_hline(yintercept = -log10(.05), linetype = 2, color = "grey40") +
        ggrepel::geom_text_repel(data = subset(res_plot, !is.na(label) & rank(padj, ties.method = "first") <= 12), aes(label = label), max.overlaps = 20, size = 3, show.legend = FALSE) +
        labs(title = "Subtype A versus B effect display", subtitle = "DESeq2; design = material type + sex + subtype; BH-adjusted p < 0.05 and |log2FC| >= 1 highlighted", x = "log2 fold change (A / B)", y = "-log10 adjusted p-value") + theme_bw(base_size = 12))
dev.off()
png(file.path(figdir, "MA_plot.png"), 1800, 1400, res = 180)
plotMA(res, alpha = .05, ylim = c(-8, 8), main = "DESeq2 MA plot: subtype A versus B")
dev.off()

# ---------- GO over-representation enrichment ----------
# Background is all DESeq2-tested genes with an Entrez mapping. Input sets are significant up/down genes.
go_map <- AnnotationDbi::select(org.Hs.eg.db, keys = res_df$ensembl_id, keytype = "ENSEMBL", columns = c("ENTREZID", "GO", "ONTOLOGY"))
go_map <- as.data.table(go_map)[!is.na(ENTREZID) & !is.na(GO) & ONTOLOGY %in% c("BP", "CC", "MF")]
go_map <- unique(go_map[, .(entrez = as.character(ENTREZID), go_id = GO, ontology = ONTOLOGY)])
bg <- unique(as.character(res_df$ENTREZID[!is.na(res_df$ENTREZID)]))
up <- unique(as.character(res_df$ENTREZID[!is.na(res_df$padj) & res_df$padj < .05 & res_df$log2FoldChange >= 1]))
down <- unique(as.character(res_df$ENTREZID[!is.na(res_df$padj) & res_df$padj < .05 & res_df$log2FoldChange <= -1]))
go_term_stats <- go_map[entrez %in% bg, .(term_genes_in_background = uniqueN(entrez), ontology = ontology[1]), by = go_id]
go_term_stats <- go_term_stats[term_genes_in_background >= 5]
run_go <- function(query, direction) {
  if (!length(query)) return(data.table())
  overlap <- go_map[entrez %in% intersect(query, bg), .(overlap = uniqueN(entrez)), by = go_id]
  out <- merge(go_term_stats, overlap, by = "go_id")
  out <- out[overlap >= 1]
  out[, `:=`(query_genes = length(query), background_genes = length(bg),
             pvalue = phyper(overlap - 1, term_genes_in_background,
                             length(bg) - term_genes_in_background, length(query), lower.tail = FALSE))]
  if (!nrow(out)) return(out)
  out[, term := vapply(go_id, function(x) Term(GOTERM[[x]]), character(1))]
  out[, padj := p.adjust(pvalue, method = "BH")]
  out[, direction := direction]
  setcolorder(out, c("direction", "go_id", "ontology", "term", "overlap", "term_genes_in_background", "query_genes", "background_genes", "pvalue", "padj"))
  out[order(padj, pvalue)]
}
go_res <- rbindlist(list(run_go(up, "up_in_A"), run_go(down, "up_in_B")), fill = TRUE)
fwrite(go_res, file.path(outdir, "GO_overrepresentation_all.tsv"), sep = "\t", na = "NA")
go_sig <- go_res[!is.na(padj) & padj < .2 & overlap >= 2]
fwrite(go_sig, file.path(outdir, "GO_overrepresentation_padj02.tsv"), sep = "\t", na = "NA")
if (nrow(go_sig)) {
  plot_go <- go_sig[order(padj), .SD[1:min(.N, 12)], by = direction]
  plot_go$term <- factor(plot_go$term, levels = rev(unique(plot_go$term)))
  png(file.path(figdir, "GO_enrichment.png"), 1900, 1400, res = 180)
  print(ggplot(plot_go, aes(x = -log10(padj), y = term, size = overlap, color = direction)) + geom_point() + facet_wrap(~direction, scales = "free_y") +
          scale_color_manual(values = c(up_in_A = "#B2182B", up_in_B = "#2166AC")) + labs(title = "GO over-representation", subtitle = "Background: DESeq2-tested, Entrez-mapped genes; BH-adjusted threshold < 0.20", x = "-log10 adjusted p-value", y = NULL) + theme_bw(base_size = 11))
  dev.off()
}

# ---------- Run summary and provenance ----------
summary <- data.table(
  dataset = "GSE242992", analysis_date = as.character(Sys.Date()),
  input_gene_rows = nrow(counts), input_samples = ncol(counts), analyzed_samples = ncol(counts_analysis),
  excluded_unlabeled_samples = sum(!meta$analysis_use), genes_after_count_filter = nrow(counts_filtered),
  subtype_A = sum(meta_analysis$subtype == "A"), subtype_B = sum(meta_analysis$subtype == "B"),
  significant_padj_lt_005_abs_lfc_ge_1 = nrow(sig),
  significant_up_in_A = sum(sig$log2FoldChange >= 1, na.rm = TRUE), significant_up_in_B = sum(sig$log2FoldChange <= -1, na.rm = TRUE),
  go_terms_padj_lt_02 = nrow(go_sig), design = "~ material_type + Sex + subtype", contrast = "subtype A - subtype B",
  mapping_background_entrez = length(bg), up_query_entrez = length(up), down_query_entrez = length(down)
)
fwrite(summary, file.path(outdir, "run_summary.tsv"), sep = "\t")
writeLines(capture.output(sessionInfo()), file.path(outdir, "sessionInfo.txt"))
message("Completed: ", ncol(counts_analysis), " analyzed samples, ", nrow(counts_filtered), " genes after filtering; ", nrow(sig), " genes with padj<0.05 and |LFC|>=1.")
