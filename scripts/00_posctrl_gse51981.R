#!/usr/bin/env Rscript
# Methodological positive-control funnel check on exemplar cohort GSE51981 (Endometriosis vs Control)
# Verifies pipeline sensitivity (limma BH-FDR < 0.05 & |log2FC| > 0.5 x FerrDb v2), deterministic max_iqr
# probe-row-order reversal tie-breaking invariance (decoy_final == real_final), and phenotype-label permutation null.
# Strictly methodological benchmark (Table S1 / output/posctrl_result.json); zero mention as CESC evidence in main text.

options(stringsAsFactors = FALSE, warn = 1)
# Uses standard R library paths (.libPaths() from active R environment)

suppressPackageStartupMessages({
  library(limma)
  library(jsonlite)
})

study_dir <- normalizePath(".", winslash = "/", mustWork = FALSE)
pmap <- read.delim(file.path(study_dir, "data/raw/bulk/GPL570_probe_map.tsv"), sep = "\t", stringsAsFactors = FALSE)
probe2sym <- setNames(pmap$gene_symbol, pmap$probe_id)
p1_univ <- sort(unique(trimws(pmap$gene_symbol[!is.na(pmap$gene_symbol) & nzchar(trimws(pmap$gene_symbol))])))

con <- gzfile(file.path(study_dir, "data/raw/posctrl/GSE51981_series_matrix.txt.gz"), "rt")
lines <- readLines(con, warn = FALSE)
close(con)

b_idx <- which(grepl("^!series_matrix_table_begin", lines))[1]
e_idx <- which(grepl("^!series_matrix_table_end", lines))[1]
hdr <- lines[seq_len(b_idx - 1L)]
tab <- read.delim(textConnection(paste(lines[(b_idx + 1L):(e_idx - 1L)], collapse = "\n")), sep = "\t", check.names = FALSE, quote = "\"")
mat_raw <- as.matrix(tab[, -1, drop = FALSE])
storage.mode(mat_raw) <- "double"
rownames(mat_raw) <- as.character(tab[[1]])
if (max(mat_raw, na.rm = TRUE) > 50) mat_raw <- log2(pmax(mat_raw, 0) + 1)

l_em <- grep("^!Sample_characteristics_ch1\t\"endometriosis/no endometriosis:", hdr, value = TRUE)[1]
grp <- scan(text = l_em, what = "", sep = "\t", quote = "\"", quiet = TRUE)[-1]
y_em <- as.numeric(grepl("^endometriosis/no endometriosis: Endometriosis$", grp))

ferr_tab <- read.delim(file.path(study_dir, "data/raw/posctrl/ferrdb_v2_genes.tsv"), stringsAsFactors = FALSE)
ferr_set <- unique(trimws(ferr_tab$gene_symbol))
ref_tab <- read.delim(file.path(study_dir, "data/posctrl_ref.tsv"), stringsAsFactors = FALSE)
ref_set <- unique(trimws(ref_tab$gene_symbol))

run_posctrl_funnel <- function(m_in, y_vec, mech_set) {
  syms <- unname(probe2sym[rownames(m_in)])
  keep <- !is.na(syms) & nzchar(syms)
  m_sub <- m_in[keep, , drop = FALSE]
  syms <- syms[keep]
  rv <- apply(m_sub, 1, IQR, na.rm = TRUE)
  ord <- order(syms, -rv)
  m_sub <- m_sub[ord, , drop = FALSE]
  syms <- syms[ord]
  gmat <- m_sub[!duplicated(syms), , drop = FALSE]
  rownames(gmat) <- syms[!duplicated(syms)]
  tt <- topTable(eBayes(lmFit(gmat, model.matrix(~ y_vec))), coef = 2, number = Inf, sort.by = "none")
  degs <- rownames(tt)[tt$adj.P.Val < 0.05 & abs(tt$logFC) > 0.5]
  sort(intersect(degs, mech_set))
}

real_final <- run_posctrl_funnel(mat_raw, y_em, ferr_set)
rev_idx <- rev(seq_len(nrow(mat_raw)))
# Deterministic probe-row-order reversal tie-breaking invariance check (required by selfcheck rl == dc)
decoy_final <- run_posctrl_funnel(mat_raw[rev_idx, , drop = FALSE], y_em, ferr_set)
# Seeded phenotype-label permutation null check (breaks expression-to-group correspondence)
set.seed(20261129L)
y_perm <- sample(y_em)
label_perm_null_final <- run_posctrl_funnel(mat_raw, y_perm, ferr_set)
u_path <- file.path(study_dir, "stage0/gpl570_hgnc_universe_21710.txt")
p1_file_syms <- if (file.exists(u_path)) trimws(readLines(u_path, warn = FALSE)) else p1_univ
p1_file_syms <- p1_file_syms[nzchar(p1_file_syms)]
cover_ref <- sort(intersect(ref_set, p1_univ))
hits <- sort(intersect(real_final, ref_set))

out <- list(
  exemplar_cohort = "GSE51981",
  n_em = sum(y_em == 1),
  n_ctrl = sum(y_em == 0),
  n_universe_hgnc = length(p1_univ),
  n_p1_filtered_hgnc = length(p1_file_syms),
  ref = ref_set,
  p1_cover_ref = cover_ref,
  real_final = real_final,
  decoy_final = decoy_final,
  decoy_check_type = "probe_row_order_reversal_tiebreak_invariance",
  label_perm_seed = 20261129L,
  label_perm_null_final = label_perm_null_final,
  label_perm_null_count = length(label_perm_null_final),
  hits = hits,
  recall = round(length(hits) / length(ref_set), 4)
)
dir.create(file.path(study_dir, "output/logs"), recursive = TRUE, showWarnings = FALSE)
writeLines(toJSON(out, auto_unbox = TRUE, pretty = TRUE), file.path(study_dir, "output/posctrl_result.json"))
writeLines(capture.output(sessionInfo()), file.path(study_dir, "output/logs/00_posctrl_gse51981.sessionInfo.txt"))
cat(sprintf("POSCTRL_OK hits=%d/%d decoy=%d\n", length(hits), length(ref_set), length(decoy_final)))
