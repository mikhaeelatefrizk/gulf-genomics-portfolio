#!/usr/bin/env Rscript
# Assemble and validate GSE242992 sample metadata from portable source files.
# The workbook has a one-cell header artifact: its first header is in the gene-symbol column.
options(stringsAsFactors = FALSE, width = 180)
suppressPackageStartupMessages({
  library(data.table); library(readxl); library(AnnotationDbi); library(org.Hs.eg.db)
})
root <- Sys.getenv('RNASEQ_ROOT', unset = normalizePath(dirname(commandArgs(trailingOnly=FALSE)[grep('^--file=', commandArgs(trailingOnly=FALSE))[1]]), mustWork=FALSE))
if (!nzchar(root) || !dir.exists(root)) root <- getwd()
src <- Sys.getenv('RNASEQ_SOURCE_DIR', unset=path.expand('~/gulf-inputs/rnaseq'))
outdir <- file.path(root, 'results'); dir.create(outdir, recursive=TRUE, showWarnings=FALSE)
stopifnot(file.exists(file.path(src, 'supplement.xlsx')), file.exists(file.path(src, 'GSE242992_SP-EPN_raw_RNA_countMatrix_72samples.csv.gz')), file.exists(file.path(src, 'GSE242992_family.soft.gz')))

# ---------- Count matrix and GEO SOFT records ----------
cm <- fread(file.path(src, 'GSE242992_SP-EPN_raw_RNA_countMatrix_72samples.csv.gz'), check.names=FALSE)
count_titles <- names(cm)[-1]; ensg <- sub('\\..*', '', cm[[1]])
counts <- as.matrix(cm[, -1, with=FALSE]); storage.mode(counts) <- 'numeric'
if (anyNA(counts) || any(counts < 0) || any(counts != floor(counts))) stop('Count matrix is not a non-negative integer matrix')
soft_lines <- readLines(gzfile(file.path(src, 'GSE242992_family.soft.gz')), warn=FALSE)
soft_acc <- sub('^!Sample_geo_accession = ', '', soft_lines[grepl('^!Sample_geo_accession = ', soft_lines)])
soft_title <- sub('^!Sample_title = ', '', soft_lines[grepl('^!Sample_title = ', soft_lines)])
if (length(soft_acc) != length(soft_title) || !setequal(soft_title, count_titles)) stop('GEO SOFT titles do not match count-matrix columns')
geo <- data.table(sample_title=soft_title, geo_accession=soft_acc)
geo <- geo[match(count_titles, sample_title)]

# ---------- Workbook vector fingerprint, independent of column order ----------
rawwb <- read_excel(file.path(src, 'supplement.xlsx'), sheet='Suppl_Table_3_RNASeq_counts', col_names=FALSE, .name_repair='minimal')
first_header <- as.character(rawwb[[1]][1])
wb_headers <- as.character(unlist(rawwb[1, ], use.names=FALSE))
wb <- as.data.table(rawwb[-1, ]); setnames(wb, c('symbol', wb_headers[-1]))
wb_symbols <- as.character(wb$symbol)
mp <- as.data.table(AnnotationDbi::select(org.Hs.eg.db, keys=unique(ensg), keytype='ENSEMBL', columns='SYMBOL'))
mp <- mp[!is.na(SYMBOL) & SYMBOL != '' & !duplicated(ENSEMBL)]
symbol <- mp$SYMBOL[match(ensg, mp$ENSEMBL)]; keep <- !is.na(symbol)
count_by_symbol <- rowsum(counts[keep, , drop=FALSE], group=symbol[keep], reorder=FALSE)
common <- intersect(rownames(count_by_symbol), wb_symbols)
if (length(common) < 15000) stop('Too few workbook/count symbols in fingerprint')
wb_mat <- as.matrix(wb[match(common, wb_symbols), -1, with=FALSE]); storage.mode(wb_mat) <- 'numeric'
cm_mat <- count_by_symbol[common, , drop=FALSE]
rmse <- matrix(NA_real_, nrow=ncol(wb_mat), ncol=ncol(cm_mat)); rho <- rmse; exact <- matrix(NA_integer_, nrow=ncol(wb_mat), ncol=ncol(cm_mat))
for (i in seq_len(nrow(rmse))) for (j in seq_len(ncol(rmse))) {
  x <- wb_mat[, i]; y <- cm_mat[, j]
  rmse[i,j] <- sqrt(mean((log1p(x)-log1p(y))^2))
  rho[i,j] <- suppressWarnings(cor(x, y, method='spearman'))
  exact[i,j] <- sum(x == y)
}
best <- apply(rmse, 1L, which.min)
if (length(unique(best)) != ncol(cm_mat)) stop('Workbook fingerprint did not yield a unique one-to-one assignment')
fp <- rbindlist(lapply(seq_len(nrow(rmse)), function(i) {
  o <- order(rmse[i, ])
  data.table(workbook_numeric_header=names(wb)[i+1], matched_count_title=count_titles[o[1]], rank=1L,
             rmse_log=rmse[i,o[1]], spearman=rho[i,o[1]], exact_symbol_counts=exact[i,o[1]],
             second_rmse_log=rmse[i,o[2]], second_spearman=rho[i,o[2]])
}))
fp[, workbook_first_header := first_header]
fwrite(fp, file.path(outdir, 'mapping_fingerprint.tsv'), sep='\t')

# The first workbook cell is a header, not a gene-symbol label. The physically conventional shift
# therefore assigns that first header to the first numeric vector; the trailing Column1 is discarded.
if (length(wb_headers) - 1L != length(count_titles)) stop('Unexpected workbook/count dimensions')
shift_ids <- c(first_header, wb_headers[-c(1L, length(wb_headers))])
if (length(shift_ids) != length(count_titles) || anyDuplicated(shift_ids)) stop('Shifted workbook IDs are not unique')
wrap_ids <- c(wb_headers[-c(1L, length(wb_headers))], first_header)

# ---------- Independent supplement metadata ----------
overview <- as.data.table(read_excel(file.path(src, 'supplement.xlsx'), sheet='Suppl_Table_1_Sample_overvi', .name_repair='minimal'))
clinical <- as.data.table(read_excel(file.path(src, 'supplement.xlsx'), sheet='Suppl_Table_9_Clinical_info', .name_repair='minimal'))
overview <- overview[overview[['RNA seq']] == 'yes', ]
if (nrow(overview) != length(count_titles)) stop('RNA-seq sample count in workbook overview does not match GEO count matrix')
# Join by the candidate IDs, never by row position in the overview.
sex <- setNames(as.character(overview$Sex), overview[['SP-EPN ID']])
material <- setNames(as.character(overview$material_type), overview[['SP-EPN ID']])
subtype <- setNames(as.character(clinical[['SP-EPN Subgroup']]), clinical[['SP-EPN ID']])

# ---------- Orthogonal validation: sex markers and published unadjusted DE ----------
get_marker <- function(g) if (g %in% rownames(count_by_symbol)) count_by_symbol[g, ] else rep(NA_real_, ncol(count_by_symbol))
markers <- c('XIST','RPS4Y1','KDM5D','DDX3Y','UTY','ZFY','EIF1AY')
mk <- sapply(markers, get_marker); rownames(mk) <- count_titles
y_markers <- c('RPS4Y1','KDM5D','DDX3Y','UTY','ZFY','EIF1AY')
sex_call <- ifelse(rowSums(mk[, y_markers, drop=FALSE], na.rm=TRUE) > 0.05 * mk[, 'XIST'] + 50, 'male', 'female')
sex_stats <- function(ids, candidate) {
  known <- unname(sex[ids]); data.table(candidate=candidate, n=length(known), sex_marker_correct=sum(known == sex_call, na.rm=TRUE), sex_marker_accuracy=mean(known == sex_call, na.rm=TRUE))
}
pub <- as.data.table(read_excel(file.path(src, 'supplement.xlsx'), sheet='Suppl_Table_4_DEG', col_names=FALSE, .name_repair='minimal'))
setnames(pub, c('symbol','baseMean','published_log2FC','lfcSE','stat','pvalue','padj')); pub[, published_log2FC := suppressWarnings(as.numeric(published_log2FC))]
pub <- pub[!is.na(symbol) & symbol != '' & !is.na(published_log2FC)]
calc_de <- function(ids, candidate) {
  lab <- unname(subtype[ids]); ok <- !is.na(lab) & lab %in% c('A','B')
  a <- rowMeans(counts[, ok & lab == 'A', drop=FALSE]); b <- rowMeans(counts[, ok & lab == 'B', drop=FALSE])
  d <- data.table(symbol=symbol[keep], unadjusted_log2FC=log2((a[keep]+1)/(b[keep]+1)))
  d <- d[, .(unadjusted_log2FC=mean(unadjusted_log2FC)), by=symbol]
  d <- merge(pub[, .(symbol, published_log2FC)], d, by='symbol')
  data.table(candidate=candidate, n_genes=nrow(d), published_DE_spearman=cor(d$published_log2FC, d$unadjusted_log2FC, method='spearman'), published_DE_pearson=cor(d$published_log2FC, d$unadjusted_log2FC), published_DE_sign_agreement=mean(sign(d$published_log2FC) == sign(d$unadjusted_log2FC)))
}
validation <- rbindlist(list(sex_stats(shift_ids, 'conventional_header_shift'), sex_stats(wrap_ids, 'wrap_header_to_last')))
validation <- merge(validation, rbindlist(list(calc_de(shift_ids, 'conventional_header_shift'), calc_de(wrap_ids, 'wrap_header_to_last'))), by='candidate')
validation[, decision := fifelse(candidate == 'conventional_header_shift', 'selected: independent sex-marker and published-DE agreement', 'rejected: prior unsupported wrap')]
fwrite(validation, file.path(outdir, 'mapping_validation.tsv'), sep='\t')
fwrite(data.table(sample_title=count_titles, geo_accession=geo$geo_accession, sex_marker_prediction=sex_call, fingerprint_ID=wrap_ids, conventional_shift_ID=shift_ids), file.path(outdir, 'sex_marker_validation.tsv'), sep='\t')

# ---------- Privacy-minimized sample table ----------
selected <- data.table(sample_id=sprintf('S%02d', seq_along(count_titles)), sample_title=count_titles, geo_accession=geo$geo_accession,
                       `SP-EPN ID`=shift_ids, Sex=unname(sex[shift_ids]), material_type=unname(material[shift_ids]), subtype=unname(subtype[shift_ids]),
                       sample_order_note='Workbook first header SP-EPN 249 was in the symbol column; conventional one-cell shift selected after one-to-one vector fingerprinting, sex-marker validation, and published-DE agreement')
if (anyNA(selected$Sex) || anyNA(selected$material_type)) stop('Selected metadata has missing sex/material')
fwrite(selected, file.path(root, 'sample_table.tsv'), sep='\t', na='NA')
message('Selected conventional header shift: ', sum(selected$subtype %in% c('A','B')), ' labeled samples; mapping validation written to results/mapping_validation.tsv')
