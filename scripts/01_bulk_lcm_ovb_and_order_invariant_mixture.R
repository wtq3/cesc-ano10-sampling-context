#!/usr/bin/env Rscript
# Bulk microdissected contrasts (GSE63514, GSE9750), unified 8+6 / 8+7 OVB with stratified bootstrap,
# donor-level 10-subcluster nlme::lme, and order-invariant 5-point marginal quadrature mixture model.
# Requires raw GEO series matrices under ./data/raw/bulk/ and official platform annotations under ./data/annot/.

options(stringsAsFactors = FALSE, warn = 1)
Sys.setenv(LANG = "en_US.UTF-8", LC_ALL = "en_US.UTF-8")

suppressPackageStartupMessages({
  library(limma)
  library(nlme)
  library(boot)
  library(pROC)
  library(jsonlite)
})

repo_root <- normalizePath(".", winslash = "/")
study_dir <- repo_root
src_dir   <- file.path(repo_root, "source_data")
aud_dir   <- file.path(repo_root, "output", "summaries")
annot_dir <- file.path(repo_root, "data", "annot")
dir.create(src_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(aud_dir, recursive = TRUE, showWarnings = FALSE)
guard_path <- function(p) p

stromal_8 <- c("COL1A1", "COL1A2", "COL3A1", "DCN", "LUM", "FAP", "TAGLN", "ACTA2")
immune_7  <- c("PTPRC", "CD3D", "CD3E", "CD8A", "MS4A1", "CD68", "ITGAM")
immune_6  <- setdiff(immune_7, "CD68")
ano_fam   <- paste0("ANO", 1:10)

# -----------------------------------------------------------------------------
# Helper: Parse GEO series matrix & official NCBI GEO .annot.gz probe maps
# -----------------------------------------------------------------------------
parse_geo_series_matrix <- function(gz_path) {
  guard_path(gz_path)
  con <- gzfile(gz_path, open = "rt", encoding = "UTF-8")
  on.exit(close(con), add = TRUE)
  all_lines <- readLines(con, warn = FALSE)
  hdr_lines <- all_lines[grepl("^!Sample_", all_lines)]
  b_idx <- which(grepl("^!series_matrix_table_begin", all_lines))[1]
  e_idx <- which(grepl("^!series_matrix_table_end", all_lines))[1]

  parse_tsv_line <- function(s) {
    vals <- strsplit(s, "\t", fixed = TRUE)[[1]]
    gsub('^"|"$', "", vals)
  }

  hdr_list <- lapply(hdr_lines, parse_tsv_line)
  hdr_keys <- vapply(hdr_list, function(x) x[1], character(1))
  gsm_row  <- hdr_list[[which(hdr_keys == "!Sample_geo_accession")[1]]]
  gsms     <- gsm_row[-1]
  n_samp   <- length(gsms)

  titles <- rep("", n_samp)
  t_hit <- which(hdr_keys == "!Sample_title")
  if (length(t_hit) >= 1) titles <- hdr_list[[t_hit[1]]][-1]

  char_only_idx <- which(grepl("^!Sample_characteristics_ch1", hdr_keys))
  char_src_idx  <- which(grepl("^!Sample_characteristics_ch1|^!Sample_source_name_ch1", hdr_keys))
  blobs <- vapply(seq_len(n_samp), function(j) {
    parts <- vapply(char_src_idx, function(i) {
      row_i <- hdr_list[[i]]
      if (length(row_i) >= j + 1) row_i[j + 1] else ""
    }, character(1))
    paste(c(titles[j], parts), collapse = " | ")
  }, character(1))
  chars_only <- vapply(seq_len(n_samp), function(j) {
    parts <- vapply(char_only_idx, function(i) {
      row_i <- hdr_list[[i]]
      if (length(row_i) >= j + 1) row_i[j + 1] else ""
    }, character(1))
    paste(parts, collapse = " | ")
  }, character(1))

  tbl_txt <- paste(all_lines[(b_idx + 1):(e_idx - 1)], collapse = "\n")
  df_expr <- read.delim(textConnection(tbl_txt), header = TRUE, sep = "\t", quote = "\"", check.names = FALSE)
  probe_ids <- as.character(df_expr[[1]])
  mat <- as.matrix(df_expr[, -1, drop = FALSE])
  storage.mode(mat) <- "double"
  rownames(mat) <- probe_ids
  colnames(mat) <- gsub('^"|"$', "", colnames(mat))
  mat <- mat[, gsms, drop = FALSE]

  q99 <- as.numeric(quantile(mat, probs = 0.99, na.rm = TRUE))
  log2_applied <- FALSE
  if (is.finite(q99) && q99 > 35.0) {
    mat <- log2(pmax(mat, 0.0) + 1.0)
    log2_applied <- TRUE
  }
  list(mat = mat, meta = data.frame(gsm = gsms, title = titles, blob = blobs, chars_only = chars_only),
       q99_raw = q99, log2_applied = log2_applied)
}

parse_official_gpl_annot <- function(gz_path) {
  con <- gzfile(gz_path, open = "rt", encoding = "UTF-8")
  on.exit(close(con), add = TRUE)
  lns <- readLines(con, warn = FALSE)
  hdr_i <- which(grepl("^ID\t", lns))[1]
  dat_lns <- lns[(hdr_i + 1):length(lns)]
  dat_lns <- dat_lns[!grepl("^!", dat_lns) & nzchar(dat_lns)]
  pids <- character(0)
  syms <- character(0)
  # Split multi-symbol /// entries so CD68 on 203507_at (LOC101928634///SNORA67///CD68) is properly mapped
  sp_list <- strsplit(dat_lns, "\t", fixed = TRUE)
  out_p <- vector("list", length(sp_list))
  out_g <- vector("list", length(sp_list))
  k <- 0L
  for (i in seq_along(sp_list)) {
    ps <- sp_list[[i]]
    if (length(ps) >= 3L && nzchar(trimws(ps[3]))) {
      gs <- trimws(strsplit(ps[3], "///", fixed = TRUE)[[1]])
      gs <- gs[nzchar(gs)]
      if (length(gs) > 0L) {
        k <- k + 1L
        out_p[[k]] <- rep(trimws(ps[1]), length(gs))
        out_g[[k]] <- gs
      }
    }
  }
  data.frame(probe_id = unlist(out_p[seq_len(k)]), gene_symbol = unlist(out_g[seq_len(k)]))
}

collapse_max_iqr <- function(mat, probe_map_df) {
  keep <- probe_map_df$probe_id %in% rownames(mat) & !is.na(probe_map_df$gene_symbol) & nzchar(trimws(probe_map_df$gene_symbol))
  pm <- probe_map_df[keep, , drop = FALSE]
  sub_m <- mat[pm$probe_id, , drop = FALSE]
  iqrs <- apply(sub_m, 1, IQR, na.rm = TRUE)
  ord <- order(pm$gene_symbol, -iqrs, pm$probe_id)
  pm_ord <- pm[ord, , drop = FALSE]
  pm_best <- pm_ord[!duplicated(pm_ord$gene_symbol), , drop = FALSE]
  out_m <- mat[pm_best$probe_id, , drop = FALSE]
  rownames(out_m) <- pm_best$gene_symbol
  list(expr = out_m, selected_probes = setNames(pm_best$probe_id, pm_best$gene_symbol))
}

cat("[1/5] Loading series matrices & official GPL570/GPL96 annotations...\n")
pm_legacy <- read.delim(guard_path(file.path(study_dir, "data", "raw", "bulk", "GPL570_probe_map.tsv")),
                        sep = "\t", header = TRUE, check.names = FALSE)
colnames(pm_legacy)[1:2] <- c("probe_id", "gene_symbol")
pm_off570 <- parse_official_gpl_annot(file.path(annot_dir, "GPL570.annot.gz"))
pm_off96  <- parse_official_gpl_annot(file.path(annot_dir, "GPL96.annot.gz"))

g63 <- parse_geo_series_matrix(file.path(study_dir, "data", "raw", "bulk", "GSE63514_series_matrix.txt.gz"))
g97 <- parse_geo_series_matrix(file.path(study_dir, "data", "raw", "bulk", "GSE9750_series_matrix.txt.gz"))

meta63 <- g63$meta
is_lcm63 <- grepl("dissection:\\s*laser[- ]captured", meta63$blob, ignore.case = TRUE)
is_ws63  <- grepl("dissection:\\s*whole section", meta63$blob, ignore.case = TRUE)
meta63$stratum <- ifelse(grepl("normal cervical epithelium", meta63$blob, ignore.case = TRUE) & is_lcm63, "Normal_LCM",
                  ifelse(grepl("low grade lesion", meta63$blob, ignore.case = TRUE) & is_lcm63, "CIN1_LCM",
                  ifelse(grepl("moderate grade lesion", meta63$blob, ignore.case = TRUE) & is_lcm63, "CIN2_LCM",
                  ifelse(grepl("high grade lesion", meta63$blob, ignore.case = TRUE) & is_lcm63, "CIN3_LCM",
                  ifelse(grepl("cervical squamous epithelial cancer", meta63$blob, ignore.case = TRUE) & is_lcm63, "SCC_LCM",
                  ifelse(grepl("cervical squamous epithelial cancer", meta63$blob, ignore.case = TRUE) & is_ws63, "SCC_WholeSection", "Other"))))))

meta97 <- g97$meta
excl97 <- grepl("cell line|commercial|Ambion|Stratagene|BioChain|adenocarcinoma", meta97$blob, ignore.case = TRUE)
is_scc97  <- !excl97 & grepl("Cervical ca", meta97$blob, ignore.case = TRUE)
is_norm97 <- !excl97 & grepl("Normal cervix", meta97$blob, ignore.case = TRUE)
has_explicit_micro_char97 <- grepl("microdissect|micordissect", meta97$chars_only, ignore.case = TRUE)

# -----------------------------------------------------------------------------
# PART 1: GSE63514 Cross-Sectional Contrasts, Post-Hoc Diff-in-Diff, & ANO1-10 BH
# -----------------------------------------------------------------------------
cat("[2/5] Running GSE63514 pure-LCM limma contrasts & ANO1-ANO10 family BH audit...\n")
idx_lcm120 <- which(meta63$stratum %in% c("Normal_LCM", "CIN1_LCM", "CIN2_LCM", "CIN3_LCM", "SCC_LCM"))
c63_all    <- collapse_max_iqr(g63$mat, pm_legacy)
c63_lcm120 <- collapse_max_iqr(g63$mat[, idx_lcm120, drop = FALSE], pm_legacy)
expr_lcm120 <- c63_lcm120$expr

idx_cin <- which(meta63$stratum %in% c("CIN1_LCM", "CIN2_LCM", "CIN3_LCM"))
stage_int <- match(meta63$stratum[idx_cin], c("CIN1_LCM", "CIN2_LCM", "CIN3_LCM"))
c63_cin76 <- collapse_max_iqr(g63$mat[, idx_cin, drop = FALSE], pm_legacy)
y_cin_ano10 <- as.numeric(c63_cin76$expr["ANO10", ])
fit_h1 <- lm(y_cin_ano10 ~ stage_int)
s_h1 <- summary(fit_h1)$coefficients
ci_h1 <- as.numeric(confint(fit_h1, "stage_int", level = 0.95))

grp_lcm120 <- factor(meta63$stratum[idx_lcm120], levels = c("Normal_LCM", "CIN1_LCM", "CIN2_LCM", "CIN3_LCM", "SCC_LCM"))
des_lcm120 <- model.matrix(~ 0 + grp_lcm120)
colnames(des_lcm120) <- levels(grp_lcm120)
fit_lcm120 <- lmFit(expr_lcm120, des_lcm120)
cm_lcm120 <- makeContrasts(
  SCC_vs_CIN3             = SCC_LCM - CIN3_LCM,
  CIN3_vs_Normal          = CIN3_LCM - Normal_LCM,
  SCC_vs_Normal           = SCC_LCM - Normal_LCM,
  CIN1_vs_Normal          = CIN1_LCM - Normal_LCM,
  CIN2_vs_Normal          = CIN2_LCM - Normal_LCM,
  PostHoc_DiffInDiff_Jump = SCC_LCM - 2 * CIN3_LCM + Normal_LCM,
  levels = des_lcm120
)
fit_lcm120_eb <- eBayes(contrasts.fit(fit_lcm120, cm_lcm120), trend = FALSE, robust = FALSE)

get_tt_ano10 <- function(cname) {
  r <- topTable(fit_lcm120_eb, coef = cname, number = Inf, sort.by = "none", confint = TRUE)["ANO10", ]
  list(est = as.numeric(r$logFC), lo = as.numeric(r$CI.L), hi = as.numeric(r$CI.R),
       t = as.numeric(r$t), p = as.numeric(r$P.Value))
}
tt_scc_cin3 <- get_tt_ano10("SCC_vs_CIN3")
tt_cin3_nrm <- get_tt_ano10("CIN3_vs_Normal")
tt_scc_nrm  <- get_tt_ano10("SCC_vs_Normal")
tt_did_jump <- get_tt_ano10("PostHoc_DiffInDiff_Jump")

p_holm_h12 <- p.adjust(c(H1 = unname(s_h1["stage_int", "Pr(>|t|)"]), H2 = tt_scc_cin3$p), method = "holm")

# Dissection sensitivity: 8 WholeSection (>80% tumor pre-selected) vs 20 pure-LCM SCC
y_scc20 <- as.numeric(expr_lcm120["ANO10", grp_lcm120 == "SCC_LCM"])
y_ws8   <- as.numeric(c63_all$expr["ANO10", meta63$stratum == "SCC_WholeSection"])
w_ws_lcm <- t.test(y_ws8, y_scc20, var.equal = FALSE)
sp_ws_lcm <- sqrt((7 * var(y_ws8) + 19 * var(y_scc20)) / 26)
d_ws_lcm  <- (mean(y_ws8) - mean(y_scc20)) / sp_ws_lcm
se_d_ws   <- sqrt(1/8 + 1/20 + (d_ws_lcm^2) / 52)
tc26      <- qt(0.975, df = 26)

mod_df120 <- round(as.numeric(fit_lcm120_eb$df.total[which(rownames(fit_lcm120_eb) == "ANO10")[1]]), 2)
case97_53_early <- as.integer(is_scc97[which(is_scc97 | is_norm97)])
e97_53_early    <- collapse_max_iqr(g97$mat[, which(is_scc97 | is_norm97), drop = FALSE], pm_off96)$expr
f97_eb          <- eBayes(lmFit(e97_53_early, model.matrix(~ case97_53_early)), trend = FALSE, robust = FALSE)
tt97_ano10      <- topTable(f97_eb, coef = "case97_53_early", number = Inf, sort.by = "none", confint = TRUE)["ANO10", ]
mod_df97        <- round(as.numeric(f97_eb$df.total[which(rownames(f97_eb) == "ANO10")[1]]), 2)
stopifnot(is.finite(mod_df120), is.finite(mod_df97))

df_g63_contrasts <- rbind(
  data.frame(contrast_id = "H2_SCC_LCM_minus_CIN3_LCM",
             model = sprintf("n=120 five-group design (residual df=115; limma moderated df=%.2f; specimen-independence assumption)", mod_df120),
             n_minuend = 20L, n_subtrahend = 40L, metric = "log2FC",
             estimate = round(tt_scc_cin3$est, 6), ci95_low = round(tt_scc_cin3$lo, 6), ci95_high = round(tt_scc_cin3$hi, 6),
             t_stat = round(tt_scc_cin3$t, 6), p_nominal = tt_scc_cin3$p, p_adjusted = p_holm_h12[["H2"]], adj_method = "Holm (m=2)"),
  data.frame(contrast_id = "H1_CIN1_to_CIN3_ordinal_slope", model = "Ordinal OLS across 76 LCM CIN specimens (14 CIN1, 22 CIN2, 40 CIN3; residual df=74; specimen-independence assumption)",
             n_minuend = 76L, n_subtrahend = NA_integer_, metric = "log2_per_grade",
             estimate = round(unname(s_h1["stage_int", "Estimate"]), 6), ci95_low = round(ci_h1[1], 6), ci95_high = round(ci_h1[2], 6),
             t_stat = round(unname(s_h1["stage_int", "t value"]), 6), p_nominal = unname(s_h1["stage_int", "Pr(>|t|)"]),
             p_adjusted = p_holm_h12[["H1"]], adj_method = "Holm (m=2)"),
  data.frame(contrast_id = "CIN3_LCM_minus_Normal_LCM",
             model = sprintf("n=120 five-group design (residual df=115; limma moderated df=%.2f; descriptive secondary)", mod_df120),
             n_minuend = 40L, n_subtrahend = 24L, metric = "log2FC",
             estimate = round(tt_cin3_nrm$est, 6), ci95_low = round(tt_cin3_nrm$lo, 6), ci95_high = round(tt_cin3_nrm$hi, 6),
             t_stat = round(tt_cin3_nrm$t, 6), p_nominal = tt_cin3_nrm$p, p_adjusted = NA_real_, adj_method = "Nominal (descriptive)"),
  data.frame(contrast_id = "SCC_LCM_minus_Normal_LCM",
             model = sprintf("n=120 five-group design (residual df=115; limma moderated df=%.2f; descriptive secondary)", mod_df120),
             n_minuend = 20L, n_subtrahend = 24L, metric = "log2FC",
             estimate = round(tt_scc_nrm$est, 6), ci95_low = round(tt_scc_nrm$lo, 6), ci95_high = round(tt_scc_nrm$hi, 6),
             t_stat = round(tt_scc_nrm$t, 6), p_nominal = tt_scc_nrm$p, p_adjusted = NA_real_, adj_method = "Nominal (descriptive)"),
  data.frame(contrast_id = "PostHoc_SCC_minus_2CIN3_plus_Normal",
             model = sprintf("n=120 five-group post-hoc linear contrast (SCC - CIN3) - (CIN3 - Normal) (residual df=115; limma moderated df=%.2f)", mod_df120),
             n_minuend = 20L, n_subtrahend = 64L, metric = "delta_log2FC",
             estimate = round(tt_did_jump$est, 6), ci95_low = round(tt_did_jump$lo, 6), ci95_high = round(tt_did_jump$hi, 6),
             t_stat = round(tt_did_jump$t, 6), p_nominal = tt_did_jump$p, p_adjusted = NA_real_, adj_method = "Post-hoc nominal (outside m=2)"),
  data.frame(contrast_id = "WholeSection8_minus_PureLCM20_SCC", model = "Pooled-SD Cohen's d & Welch two-sample t (WholeSection pre-selected >80% tumor cellularity)",
             n_minuend = 8L, n_subtrahend = 20L, metric = "Cohen_d_with_Welch_P",
             estimate = round(d_ws_lcm, 6), ci95_low = round(d_ws_lcm - tc26 * se_d_ws, 6), ci95_high = round(d_ws_lcm + tc26 * se_d_ws, 6),
             t_stat = round(unname(w_ws_lcm$statistic), 6), p_nominal = w_ws_lcm$p.value, p_adjusted = NA_real_, adj_method = "Welch two-sample nominal"),
  data.frame(contrast_id = "GSE9750_SCC32_minus_Normal21",
             model = sprintf("n=53 two-group design on cryostat-microdissected GSE9750 (GPL96 log2[1+intensity]; residual df=51; limma moderated df=%.2f)", mod_df97),
             n_minuend = 32L, n_subtrahend = 21L, metric = "log2FC",
             estimate = round(as.numeric(tt97_ano10$logFC), 6), ci95_low = round(as.numeric(tt97_ano10$CI.L), 6), ci95_high = round(as.numeric(tt97_ano10$CI.R), 6),
             t_stat = round(as.numeric(tt97_ano10$t), 6), p_nominal = as.numeric(tt97_ano10$P.Value), p_adjusted = NA_real_, adj_method = "Second microdissected cohort nominal")
)
write.table(df_g63_contrasts, file.path(src_dir, "gse63514_limma_and_posthoc_contrasts.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)

# -----------------------------------------------------------------------------
# PART 2: Multi-Cohort OVB (Primary Unified 8+6 vs Official-Annotation 8+7) + B=6000 Bootstrap
# -----------------------------------------------------------------------------
cat("[3/5] Running multi-cohort OVB (unified 8+6 vs official 8+7) with B = 6,000 specimen bootstrap...\n")

compute_panel_z <- function(expr_mat, marker_vec) {
  avail <- intersect(marker_vec, rownames(expr_mat))
  if (length(avail) < 2L) stop("Insufficient markers: ", paste(avail, collapse = ","))
  z_rows <- t(scale(t(expr_mat[avail, , drop = FALSE])))
  as.numeric(scale(colMeans(z_rows, na.rm = TRUE)))
}

compute_ovb_with_boot <- function(cohort_label, panel_label, expr_mat, is_case, strom_vec, immun_vec, n_boot = 6000L, seed_val = 20261207L) {
  y <- as.numeric(expr_mat["ANO10", ])
  zs <- compute_panel_z(expr_mat, strom_vec)
  zi <- compute_panel_z(expr_mat, immun_vec)

  y1 <- y[is_case == 1L]; y0 <- y[is_case == 0L]
  n1 <- length(y1); n0 <- length(y0); df_p <- n1 + n0 - 2L
  s_pool <- sqrt(((n1 - 1L) * var(y1) + (n0 - 1L) * var(y0)) / df_p)

  fit_u <- lm(y ~ is_case)
  su <- summary(fit_u)$coefficients
  tau_u <- unname(su["is_case", "Estimate"])
  se_tu <- unname(su["is_case", "Std. Error"])
  p_u   <- unname(su["is_case", "Pr(>|t|)"])
  d_u   <- tau_u / s_pool
  tc_u  <- qt(0.975, df = df_p)

  fit_a <- lm(y ~ is_case + zs + zi)
  sa <- summary(fit_a)$coefficients
  tau_a <- unname(sa["is_case", "Estimate"])
  se_ta <- unname(sa["is_case", "Std. Error"])
  p_a   <- unname(sa["is_case", "Pr(>|t|)"])
  df_a  <- fit_a$df.residual
  d_a   <- tau_a / s_pool
  se_da_cond <- se_ta / s_pool
  tc_a  <- qt(0.975, df = df_a)

  gam_s <- unname(sa["zs", "Estimate"]); gam_i <- unname(sa["zi", "Estimate"])
  del_s <- mean(zs[is_case == 1L]) - mean(zs[is_case == 0L])
  del_i <- mean(zi[is_case == 1L]) - mean(zi[is_case == 0L])
  ovb_s_d <- (gam_s * del_s) / s_pool
  ovb_i_d <- (gam_i * del_i) / s_pool
  ovb_tot_d <- d_u - d_a
  ovb_err <- abs((tau_u - tau_a) - (gam_s * del_s + gam_i * del_i))
  ret_pct <- 100.0 * (tau_a / tau_u)

  X <- cbind(is_case = is_case, zs = zs, zi = zi)
  vifs <- vapply(1:3, function(k) 1.0 / max(1.0 - summary(lm(X[, k] ~ X[, -k]))$r.squared, 1e-12), numeric(1))
  roc_obj <- suppressMessages(roc(response = is_case, predictor = -y, quiet = TRUE))
  auc_ci  <- as.numeric(ci.auc(roc_obj, method = "delong"))

  # Stratified specimen bootstrap (resampling cases & controls independently, re-computing panel z-scores and pooled SD each replicate!)
  set.seed(seed_val)
  idx1 <- which(is_case == 1L)
  idx0 <- which(is_case == 0L)
  avail_s <- intersect(strom_vec, rownames(expr_mat))
  avail_i <- intersect(immun_vec, rownames(expr_mat))
  sub_s <- expr_mat[avail_s, , drop = FALSE]
  sub_i <- expr_mat[avail_i, , drop = FALSE]

  bt_du  <- numeric(n_boot)
  bt_da  <- numeric(n_boot)
  bt_ret <- numeric(n_boot)
  case_b <- c(rep(1L, n1), rep(0L, n0))

  for (b in seq_len(n_boot)) {
    ib <- c(sample(idx1, n1, replace = TRUE), sample(idx0, n0, replace = TRUE))
    yb <- y[ib]
    sp_b <- sqrt(((n1 - 1L) * var(yb[1:n1]) + (n0 - 1L) * var(yb[(n1 + 1):(n1 + n0)])) / df_p)
    zsb_r <- t(scale(t(sub_s[, ib, drop = FALSE])))
    zib_r <- t(scale(t(sub_i[, ib, drop = FALSE])))
    zsb <- as.numeric(scale(colMeans(zsb_r, na.rm = TRUE)))
    zib <- as.numeric(scale(colMeans(zib_r, na.rm = TRUE)))
    tu_b <- mean(yb[1:n1]) - mean(yb[(n1 + 1):(n1 + n0)])
    ta_b <- unname(coef(lm.fit(cbind(1.0, case_b, zsb, zib), yb))[2])
    bt_du[b]  <- tu_b / sp_b
    bt_da[b]  <- ta_b / sp_b
    bt_ret[b] <- 100.0 * (ta_b / tu_b)
  }
  q_du  <- quantile(bt_du,  probs = c(0.025, 0.975), na.rm = TRUE)
  q_da  <- quantile(bt_da,  probs = c(0.025, 0.975), na.rm = TRUE)
  q_ret <- quantile(bt_ret, probs = c(0.025, 0.975), na.rm = TRUE)

  data.frame(
    cohort_subset = cohort_label,
    marker_panel = panel_label,
    n_stromal_markers = length(avail_s),
    n_leukocyte_markers = length(avail_i),
    n_case = n1,
    n_control = n0,
    pooled_sd_raw = round(s_pool, 6),
    tau_unadj_raw = round(tau_u, 6),
    tau_unadj_ci95_low = round(tau_u - tc_u * se_tu, 6),
    tau_unadj_ci95_high = round(tau_u + tc_u * se_tu, 6),
    tau_adj_raw = round(tau_a, 6),
    tau_adj_ci95_low = round(tau_a - tc_a * se_ta, 6),
    tau_adj_ci95_high = round(tau_a + tc_a * se_ta, 6),
    d_unadj = round(d_u, 6),
    d_unadj_cond_ci95_low = round(d_u - tc_u * (se_tu / s_pool), 6),
    d_unadj_cond_ci95_high = round(d_u + tc_u * (se_tu / s_pool), 6),
    d_unadj_boot_ci95_low = round(unname(q_du[1]), 6),
    d_unadj_boot_ci95_high = round(unname(q_du[2]), 6),
    p_unadj = p_u,
    d_adj = round(d_a, 6),
    se_d_adj_cond = round(se_da_cond, 6),
    d_adj_cond_ci95_low = round(d_a - tc_a * se_da_cond, 6),
    d_adj_cond_ci95_high = round(d_a + tc_a * se_da_cond, 6),
    d_adj_boot_ci95_low = round(unname(q_da[1]), 6),
    d_adj_boot_ci95_high = round(unname(q_da[2]), 6),
    p_adj = p_a,
    retention_pct = round(ret_pct, 4),
    retention_boot_ci95_low_pct = round(unname(q_ret[1]), 4),
    retention_boot_ci95_high_pct = round(unname(q_ret[2]), 4),
    ovb_stromal_d = round(ovb_s_d, 6),
    ovb_leukocyte_d = round(ovb_i_d, 6),
    ovb_total_unadj_minus_adj_d = round(ovb_tot_d, 6),
    ovb_closure_abs_err = ovb_err,
    max_vif = round(max(vifs), 6),
    auroc_unadj = round(auc_ci[2], 6),
    auroc_ci95_low = round(auc_ci[1], 6),
    auroc_ci95_high = round(auc_ci[3], 6)
  )
}

idx_20v24 <- which(meta63$stratum %in% c("Normal_LCM", "SCC_LCM"))
idx_28v24 <- which(meta63$stratum %in% c("Normal_LCM", "SCC_LCM", "SCC_WholeSection"))
idx_97_53 <- which(is_scc97 | is_norm97)
idx_97_42 <- which(is_scc97 | (is_norm97 & has_explicit_micro_char97))

e63_20_off <- collapse_max_iqr(g63$mat[, idx_20v24, drop = FALSE], pm_off570)$expr
e63_28_off <- collapse_max_iqr(g63$mat[, idx_28v24, drop = FALSE], pm_off570)$expr
e97_53_off <- collapse_max_iqr(g97$mat[, idx_97_53, drop = FALSE], pm_off96)$expr
e97_42_off <- collapse_max_iqr(g97$mat[, idx_97_42, drop = FALSE], pm_off96)$expr

ovb_rows <- rbind(
  compute_ovb_with_boot("GSE63514_PureLCM_20v24", "Unified_8plus6_Common14", e63_20_off, as.integer(meta63$stratum[idx_20v24] == "SCC_LCM"), stromal_8, immune_6),
  compute_ovb_with_boot("GSE63514_PureLCM_20v24", "Official_8plus7_CD68_203507_at", e63_20_off, as.integer(meta63$stratum[idx_20v24] == "SCC_LCM"), stromal_8, immune_7),
  compute_ovb_with_boot("GSE63514_AllSCC_28v24_Overlapping", "Unified_8plus6_Common14", e63_28_off, as.integer(meta63$stratum[idx_28v24] != "Normal_LCM"), stromal_8, immune_6),
  compute_ovb_with_boot("GSE63514_AllSCC_28v24_Overlapping", "Official_8plus7_CD68_203507_at", e63_28_off, as.integer(meta63$stratum[idx_28v24] != "Normal_LCM"), stromal_8, immune_7),
  compute_ovb_with_boot("GSE9750_Microdissected_32v21", "Unified_8plus6_Common14", e97_53_off, as.integer(is_scc97[idx_97_53]), stromal_8, immune_6),
  compute_ovb_with_boot("GSE9750_Microdissected_32v21", "Official_8plus7_CD68_203507_at", e97_53_off, as.integer(is_scc97[idx_97_53]), stromal_8, immune_7),
  compute_ovb_with_boot("GSE9750_ExplicitCharNormal_32v10_Sensitivity", "Unified_8plus6_Common14", e97_42_off, as.integer(is_scc97[idx_97_42]), stromal_8, immune_6),
  compute_ovb_with_boot("GSE9750_ExplicitCharNormal_32v10_Sensitivity", "Official_8plus7_CD68_203507_at", e97_42_off, as.integer(is_scc97[idx_97_42]), stromal_8, immune_7)
)

# Pre-computed discovery-stage GSE52903 whole-biopsy summary estimates (51 primary SCC vs 17 stroma-trimmed controls; SE back-calculated at df = 64)
d_inh_u <- -1.22
d_inh_a <- -0.53
lo_inh_a <- -1.13
hi_inh_a <- 0.07
se_inh_a <- (hi_inh_a - lo_inh_a) / (2.0 * qt(0.975, df = 51 + 17 - 4))

inh_row <- data.frame(
  cohort_subset = "GSE52903_WholeBiopsy_51v17_PrecomputedSummary",
  marker_panel = "Precomputed_Discovery_Stage_Summary_NoSampleRefit_SE0p3003_from_df64_RoundedCI",
  n_stromal_markers = NA_integer_,
  n_leukocyte_markers = NA_integer_,
  n_case = 51L,
  n_control = 17L,
  pooled_sd_raw = NA_real_,
  tau_unadj_raw = NA_real_, tau_unadj_ci95_low = NA_real_, tau_unadj_ci95_high = NA_real_,
  tau_adj_raw = NA_real_, tau_adj_ci95_low = NA_real_, tau_adj_ci95_high = NA_real_,
  d_unadj = d_inh_u, d_unadj_cond_ci95_low = NA_real_, d_unadj_cond_ci95_high = NA_real_,
  d_unadj_boot_ci95_low = NA_real_, d_unadj_boot_ci95_high = NA_real_, p_unadj = NA_real_,
  d_adj = d_inh_a, se_d_adj_cond = round(se_inh_a, 6),
  d_adj_cond_ci95_low = lo_inh_a, d_adj_cond_ci95_high = hi_inh_a,
  d_adj_boot_ci95_low = NA_real_, d_adj_boot_ci95_high = NA_real_,
  p_adj = 0.084,
  retention_pct = 43.4,
  retention_boot_ci95_low_pct = NA_real_, retention_boot_ci95_high_pct = NA_real_,
  ovb_stromal_d = NA_real_, ovb_leukocyte_d = NA_real_,
  ovb_total_unadj_minus_adj_d = round(d_inh_u - d_inh_a, 2),
  ovb_closure_abs_err = NA_real_,
  max_vif = 1.48,
  auroc_unadj = 0.870,
  auroc_ci95_low = 0.782,
  auroc_ci95_high = 0.957
)
ovb_all <- rbind(ovb_rows, inh_row)
write.table(ovb_all, file.path(src_dir, "ovb_unified_8plus6_vs_8plus7_with_boot6000.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)

# 3-cohort heterogeneity (Cochran's Q & I^2) & adjusted-d Wald Z under Unified 8+6 and Official 8+7
calc_het3 <- function(d_vec, se_vec) {
  w <- 1.0 / (se_vec^2)
  d_bar <- sum(w * d_vec) / sum(w)
  Q <- sum(w * (d_vec - d_bar)^2)
  I2 <- max(0.0, (Q - 2.0) / Q) * 100.0
  list(Q = round(Q, 4), df = 2L, I2_pct = round(I2, 2), p_Q = pchisq(Q, df = 2L, lower.tail = FALSE))
}
r63_86 <- ovb_rows[ovb_rows$cohort_subset == "GSE63514_PureLCM_20v24" & ovb_rows$marker_panel == "Unified_8plus6_Common14", ]
r97_86 <- ovb_rows[ovb_rows$cohort_subset == "GSE9750_Microdissected_32v21" & ovb_rows$marker_panel == "Unified_8plus6_Common14", ]
r63_87 <- ovb_rows[ovb_rows$cohort_subset == "GSE63514_PureLCM_20v24" & ovb_rows$marker_panel == "Official_8plus7_CD68_203507_at", ]
r97_87 <- ovb_rows[ovb_rows$cohort_subset == "GSE9750_Microdissected_32v21" & ovb_rows$marker_panel == "Official_8plus7_CD68_203507_at", ]

het_3coh_86 <- calc_het3(c(r63_86$d_adj, r97_86$d_adj, d_inh_a), c(r63_86$se_d_adj_cond, r97_86$se_d_adj_cond, se_inh_a))
het_3coh_87 <- calc_het3(c(r63_87$d_adj, r97_87$d_adj, d_inh_a), c(r63_87$se_d_adj_cond, r97_87$se_d_adj_cond, se_inh_a))
wald_z_86 <- (r97_86$d_adj - d_inh_a) / sqrt(r97_86$se_d_adj_cond^2 + se_inh_a^2)
wald_p_86 <- 2.0 * pnorm(-abs(wald_z_86))
wald_z_87 <- (r97_87$d_adj - d_inh_a) / sqrt(r97_87$se_d_adj_cond^2 + se_inh_a^2)
wald_p_87 <- 2.0 * pnorm(-abs(wald_z_87))

# ANO1-ANO10 Family Specificity Table with 10-gene BH-FDR per contrast & explicit "Not measured on GPL96"
tt_h2_all <- topTable(fit_lcm120_eb, coef = "SCC_vs_CIN3", number = Inf, sort.by = "none")
tt_sn_all <- topTable(fit_lcm120_eb, coef = "SCC_vs_Normal", number = Inf, sort.by = "none")
case97_53 <- as.integer(is_scc97[idx_97_53])
tt97_all  <- topTable(eBayes(lmFit(e97_53_off, model.matrix(~ case97_53)), trend = FALSE, robust = FALSE),
                      coef = "case97_53", number = Inf, sort.by = "none")
expr63_20_leg <- collapse_max_iqr(g63$mat[, idx_20v24, drop = FALSE], pm_legacy)$expr
c97_53_leg    <- collapse_max_iqr(g97$mat[, idx_97_53, drop = FALSE], pm_off96)

fam_list <- lapply(ano_fam, function(gs) {
  p63 <- unname(c63_all$selected_probes[gs])
  fg_c <- summary(lm(as.numeric(c63_all$expr[gs, idx_cin]) ~ stage_int))$coefficients
  ov63 <- compute_ovb_with_boot("tmp63", "8+6", rbind(ANO10 = expr63_20_leg[gs, ], expr63_20_leg[setdiff(rownames(expr63_20_leg), "ANO10"), ]),
                                as.integer(meta63$stratum[idx_20v24] == "SCC_LCM"), stromal_8, immune_6, n_boot = 10L)
  in97 <- gs %in% rownames(e97_53_off)
  if (in97) {
    p97 <- unname(c97_53_leg$selected_probes[gs])
    lfc97 <- as.numeric(tt97_all[gs, "logFC"])
    pv97  <- as.numeric(tt97_all[gs, "P.Value"])
    ov97  <- compute_ovb_with_boot("tmp97", "8+6", rbind(ANO10 = e97_53_off[gs, ], e97_53_off[setdiff(rownames(e97_53_off), "ANO10"), ]),
                                   case97_53, stromal_8, immune_6, n_boot = 10L)
    d97 <- ov97$d_adj
  } else {
    p97 <- "Not measured on GPL96"
    lfc97 <- NA_real_; d97 <- NA_real_; pv97 <- NA_real_
  }
  data.frame(
    gene_symbol = gs,
    gpl570_probe = p63,
    gse63514_cin_slope = round(unname(fg_c["stage_int", "Estimate"]), 6),
    gse63514_cin_slope_p_nominal = unname(fg_c["stage_int", "Pr(>|t|)"]),
    gse63514_lcm_scc_vs_cin3_log2fc = round(as.numeric(tt_h2_all[gs, "logFC"]), 6),
    gse63514_lcm_scc_vs_cin3_p_nominal = as.numeric(tt_h2_all[gs, "P.Value"]),
    gse63514_lcm_scc_vs_norm_log2fc = round(as.numeric(tt_sn_all[gs, "logFC"]), 6),
    gse63514_lcm_scc_vs_norm_d_adj_8plus6 = round(ov63$d_adj, 6),
    gse63514_lcm_scc_vs_norm_p_nominal = as.numeric(tt_sn_all[gs, "P.Value"]),
    gpl96_probe = p97,
    gse9750_status = if (in97) "Measured on GPL96" else "Not measured on GPL96",
    gse9750_lcm_scc_vs_norm_log2fc = round(lfc97, 6),
    gse9750_lcm_scc_vs_norm_d_adj_8plus6 = round(d97, 6),
    gse9750_lcm_scc_vs_norm_p_nominal = pv97
  )
})
df_fam <- do.call(rbind, fam_list)
df_fam$gse63514_cin_slope_bh_q10 <- p.adjust(df_fam$gse63514_cin_slope_p_nominal, method = "BH")
df_fam$gse63514_lcm_scc_vs_cin3_bh_q10 <- p.adjust(df_fam$gse63514_lcm_scc_vs_cin3_p_nominal, method = "BH")
df_fam$gse63514_lcm_scc_vs_norm_bh_q10 <- p.adjust(df_fam$gse63514_lcm_scc_vs_norm_p_nominal, method = "BH")
df_fam$gse9750_lcm_scc_vs_norm_bh_q4   <- NA_real_
m97_ix <- which(!is.na(df_fam$gse9750_lcm_scc_vs_norm_p_nominal))
df_fam$gse9750_lcm_scc_vs_norm_bh_q4[m97_ix] <- p.adjust(df_fam$gse9750_lcm_scc_vs_norm_p_nominal[m97_ix], method = "BH")
write.table(df_fam, file.path(src_dir, "ano_family_specificity_with_bh.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)

# -----------------------------------------------------------------------------
# PART 3: 117-Row nlme::lme 10-Subcluster Hierarchy & Covariate Sensitivity ()
# -----------------------------------------------------------------------------
cat("[4/5] Running 117-row nlme::lme 10-subcluster model & collinear-covariate sensitivity...\n")
sub_df <- read.delim(guard_path(file.path(study_dir, "work", "M5_scrna", "donor_subcluster_pseudobulk.tsv")), sep = "\t", header = TRUE)
sub_df$meets_ge20_cells <- as.integer(sub_df$n_cells >= 20L)
write.table(sub_df, file.path(src_dir, "scrna_120rows_subcluster_pseudobulk_with_117_eligibility.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)

sub_elig <- sub_df[sub_df$n_cells >= 20L, , drop = FALSE]
keep_subs <- names(table(sub_elig$subcluster)[table(sub_elig$subcluster) >= 6L])
sub_elig <- sub_elig[sub_elig$subcluster %in% keep_subs, , drop = FALSE]
sub_elig$z_depth      <- as.numeric(scale(sub_elig$mean_log1p_nCount))
sub_elig$z_complexity <- as.numeric(scale(sub_elig$mean_log1p_nFeature))
r_dep_comp <- cor(sub_elig$z_depth, sub_elig$z_complexity)

ref_lvl <- "Basal_Keratinocyte"
other_lvls <- sort(setdiff(keep_subs, ref_lvl))
sub_elig$subcluster <- factor(sub_elig$subcluster, levels = c(ref_lvl, other_lvls))
sub_elig$donor_id   <- factor(sub_elig$donor_id)

fit_both <- nlme::lme(expr_log1p_cpm ~ subcluster + z_depth + z_complexity, random = ~ 1 | donor_id, data = sub_elig, method = "REML")
fit_dep  <- nlme::lme(expr_log1p_cpm ~ subcluster + z_depth,                random = ~ 1 | donor_id, data = sub_elig, method = "REML")
fit_cmp  <- nlme::lme(expr_log1p_cpm ~ subcluster + z_complexity,           random = ~ 1 | donor_id, data = sub_elig, method = "REML")
fit_none <- nlme::lme(expr_log1p_cpm ~ subcluster,                          random = ~ 1 | donor_id, data = sub_elig, method = "REML")

extract_lme_summary <- function(f_obj, spec_label) {
  tt <- as.data.frame(summary(f_obj)$tTable)
  bf <- nlme::fixef(f_obj); Vf <- stats::vcov(f_obj)
  lvls <- levels(sub_elig$subcluster)
  rows <- lapply(seq_along(lvls), function(k) {
    sn <- lvls[k]
    sk <- sub_elig[sub_elig$subcluster == sn, , drop = FALSE]
    wv <- rep(0.0, length(bf)); names(wv) <- names(bf); wv["(Intercept)"] <- 1.0
    cnm <- paste0("subcluster", sn)
    if (cnm %in% names(wv)) wv[cnm] <- 1.0
    em <- sum(wv * bf); sem <- sqrt(as.numeric(t(wv) %*% Vf %*% wv))
    if (k == 1L) {
      dv <- 0.0; sed <- NA_real_; dfk <- NA_real_; tk <- NA_real_; pk <- NA_real_
    } else {
      dv <- as.numeric(tt[cnm, "Value"]); sed <- as.numeric(tt[cnm, "Std.Error"])
      dfk <- as.numeric(tt[cnm, "DF"]); tk <- as.numeric(tt[cnm, "t-value"]); pk <- as.numeric(tt[cnm, "p-value"])
    }
    data.frame(model_spec = spec_label, subcluster = sn, parent_compartment = unique(sk$parent_compartment)[1],
               n_donors = nrow(sk), total_cells = sum(sk$n_cells),
               marginal_ln_cpm_1p = round(em, 6), marginal_ci95_low = round(em - 1.96 * sem, 6), marginal_ci95_high = round(em + 1.96 * sem, 6),
               raw_mean_linear_cpm = round(mean(sk$linear_cpm_ano10), 6),
               contrast_vs_basal_keratinocyte = round(dv, 6), se_contrast = round(sed, 6), df = dfk, t_value = round(tk, 6), p_nominal = pk)
  })
  dfr <- do.call(rbind, rows)
  dfr$bh_q9_vs_basal <- NA_real_
  nr <- which(!is.na(dfr$p_nominal))
  dfr$bh_q9_vs_basal[nr] <- p.adjust(dfr$p_nominal[nr], method = "BH")
  dfr[order(-dfr$marginal_ln_cpm_1p), , drop = FALSE]
}

df_lme_sens <- rbind(
  extract_lme_summary(fit_both, "Primary_Both_Depth_and_Complexity"),
  extract_lme_summary(fit_dep,  "Sensitivity_Depth_Only"),
  extract_lme_summary(fit_cmp,  "Sensitivity_Complexity_Only"),
  extract_lme_summary(fit_none, "Sensitivity_Unadjusted_RandomIntercept")
)
write.table(df_lme_sens, file.path(src_dir, "scrna_10subcluster_lme_covariate_sensitivity_summary.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)

# -----------------------------------------------------------------------------
# PART 4: Legacy Counterexample Reproduction + Order-Invariant Quadrature Mixture
# -----------------------------------------------------------------------------
cat("[5/5] Running Order-Invariant 5-Point Quadrature Mixture...\n")
em_df <- read.delim(file.path(src_dir, "donor12_linear_cpm_endmembers_full15_8plus7.tsv"), sep = "\t", header = TRUE)
d_hier <- read.delim(guard_path(file.path(study_dir, "work", "M5_scrna", "donor12_compartment_hierarchy.tsv")), sep = "\t", header = TRUE)
donors <- unique(d_hier$donor_id)
n_don  <- length(donors)

emp_theta <- d_hier$n_stromal_strict / pmax(d_hier$n_stromal_strict + d_hier$n_immune_strict, 1.0)
emp_logit_centered <- qlogis(pmin(pmax(emp_theta, 0.01), 0.99)) - mean(qlogis(pmin(pmax(emp_theta, 0.01), 0.99)))
names(emp_logit_centered) <- donors
emp_endo_share <- d_hier$n_endothelial / pmax(d_hier$n_stromal_strict, 1.0)
names(emp_endo_share) <- donors

# Calibration anchor: GSE63514 pure-LCM 20v24 unadjusted log2FC = -2.116327 (identical across 8+6 and 8+7)
lfc_anchor_ano10 <- r63_86$tau_unadj_raw
kappa_norm_epi_ano10 <- 2.0^(-lfc_anchor_ano10)

build_em_arr <- function(em_tab, donor_vec, gene_vec) {
  arr <- array(0.0, dim = c(length(donor_vec), length(gene_vec), 5L),
               dimnames = list(donor_vec, gene_vec, c("Epithelial", "Stromal", "Immune", "Endothelial", "Stromal_CAF")))
  for (i in seq_along(donor_vec)) {
    for (g in seq_along(gene_vec)) {
      sr <- em_tab[em_tab$donor_id == donor_vec[i] & em_tab$gene_symbol == gene_vec[g], , drop = FALSE]
      arr[i, g, "Epithelial"]  <- as.numeric(sr$linear_cpm_Epithelial[1])
      arr[i, g, "Stromal"]     <- as.numeric(sr$linear_cpm_Stromal[1])
      arr[i, g, "Immune"]      <- as.numeric(sr$linear_cpm_Immune[1])
      arr[i, g, "Endothelial"] <- as.numeric(sr$linear_cpm_Endothelial[1])
      arr[i, g, "Stromal_CAF"] <- as.numeric(sr$linear_cpm_Stromal_CAF[1])
    }
  }
  arr
}
all_genes_15 <- c("ANO10", stromal_8, immune_7)
em_arr_15 <- build_em_arr(em_df, donors, all_genes_15)

# Order-Invariant 5-Point Marginal Quadrature Forward Mixture Evaluator!
# Every donor d is evaluated over all K = 5 symmetric purity offsets {-0.02, -0.01, 0, +0.01, +0.02}
# independently in Tumor and Control arms, carrying its own empirical centered logit stromal offset eta_S,d.
# Mathematically symmetric across donor multisets => EXACT machine-precision permutation invariance!
quad_offsets <- c(-0.02, -0.01, 0.00, 0.01, 0.02)
K_quad <- length(quad_offsets)

eval_order_invariant_retention <- function(donor_names, fE_T, theta_S_T, fE_N, theta_S_N,
                                           strom_g = stromal_8, immun_g = immune_6,
                                           four_endmember = FALSE, endo_boost_norm = 0.0, c0_val = 1.0) {
  m <- length(donor_names)
  n_arm <- m * K_quad
  g_use <- c("ANO10", strom_g, immun_g)

  # Expand donor indices (each donor repeated K_quad = 5 times across the 5 quadrature offsets)
  d_rep <- rep(donor_names, each = K_quad)
  off_rep <- rep(quad_offsets, times = m)

  th_T_vec <- plogis(qlogis(pmin(pmax(theta_S_T, 0.015), 0.985)) + emp_logit_centered[d_rep])
  th_N_vec <- plogis(qlogis(pmin(pmax(theta_S_N, 0.015), 0.985)) + emp_logit_centered[d_rep])
  fET <- pmin(pmax(fE_T + off_rep, 0.02), 0.985)
  fEN <- pmin(pmax(fE_N + off_rep, 0.02), 0.985)
  fST <- (1.0 - fET) * th_T_vec; fIT <- (1.0 - fET) * (1.0 - th_T_vec)
  fSN <- (1.0 - fEN) * th_N_vec; fIN <- (1.0 - fEN) * (1.0 - th_N_vec)

  Y_mat <- matrix(0.0, nrow = length(g_use), ncol = 2L * n_arm, dimnames = list(g_use, NULL))
  for (gi in seq_along(g_use)) {
    gn <- g_use[gi]
    kap <- if (gn == "ANO10") kappa_norm_epi_ano10 else 1.0
    cE <- em_arr_15[d_rep, gn, "Epithelial"]
    cI <- em_arr_15[d_rep, gn, "Immune"]
    if (!four_endmember) {
      cS <- em_arr_15[d_rep, gn, "Stromal"]
      lin_T <- fET * cE + fST * cS + fIT * cI
      lin_N <- fEN * (kap * cE) + fSN * cS + fIN * cI
    } else {
      sh_en_T <- pmin(pmax(emp_endo_share[d_rep], 0.05), 0.95)
      sh_en_N <- pmin(pmax(emp_endo_share[d_rep] + endo_boost_norm, 0.05), 0.95)
      cEnd <- em_arr_15[d_rep, gn, "Endothelial"]
      cCaf <- em_arr_15[d_rep, gn, "Stromal_CAF"]
      lin_T <- fET * cE + fST * (sh_en_T * cEnd + (1.0 - sh_en_T) * cCaf) + fIT * cI
      lin_N <- fEN * (kap * cE) + fSN * (sh_en_N * cEnd + (1.0 - sh_en_N) * cCaf) + fIN * cI
    }
    Y_mat[gi, seq_len(n_arm)]          <- log2(pmax(lin_T, 0.0) + c0_val)
    Y_mat[gi, n_arm + seq_len(n_arm)]  <- log2(pmax(lin_N, 0.0) + c0_val)
  }

  isc <- c(rep(1L, n_arm), rep(0L, n_arm))
  zs <- as.numeric(scale(colMeans(t(scale(t(Y_mat[strom_g, , drop = FALSE]))), na.rm = TRUE)))
  zi <- as.numeric(scale(colMeans(t(scale(t(Y_mat[immun_g, , drop = FALSE]))), na.rm = TRUE)))
  ya <- as.numeric(Y_mat["ANO10", ])
  tu <- mean(ya[1:n_arm]) - mean(ya[(n_arm + 1):(2 * n_arm)])
  ta <- unname(coef(lm.fit(cbind(1.0, isc, zs, zi), ya))[2])
  c(tau_unadj = tu, tau_adj = ta, retention_pct = 100.0 * (ta / tu))
}

# 100-Permutation Invariance Verification at fE_T = 0.70, 0.75, 0.80, 0.92 across both regimes!
set.seed(20261207L)
ref_chk1 <- eval_order_invariant_retention(donors, 0.75, 0.98, 0.90, 0.50, stromal_8, immune_6)[["retention_pct"]]
ref_chk2 <- eval_order_invariant_retention(donors, 0.72, 0.12, 0.55, 0.88, stromal_8, immune_6)[["retention_pct"]]
max_perm_diff_1 <- 0.0
max_perm_diff_2 <- 0.0
for (p_i in 1:100) {
  dp <- sample(donors, length(donors), replace = FALSE)
  v1 <- eval_order_invariant_retention(dp, 0.75, 0.98, 0.90, 0.50, stromal_8, immune_6)[["retention_pct"]]
  v2 <- eval_order_invariant_retention(dp, 0.72, 0.12, 0.55, 0.88, stromal_8, immune_6)[["retention_pct"]]
  max_perm_diff_1 <- max(max_perm_diff_1, abs(v1 - ref_chk1))
  max_perm_diff_2 <- max(max_perm_diff_2, abs(v2 - ref_chk2))
}
stopifnot(max_perm_diff_1 < 1e-10, max_perm_diff_2 < 1e-10)
cat(sprintf("  [INVARIANCE VERIFIED] 100 random donor-row permutations max_abs_diff = %.3e pp & %.3e pp!\n",
            max_perm_diff_1, max_perm_diff_2))

# Evaluate 209-row Dual Simplex Grid under Order-Invariant Unified 8+6 (and 8+7 sensitivity)
step_grid <- seq(0.05, 0.95, by = 0.05)
grid_rows <- list()
rc <- 0L
for (fE_v in step_grid) {
  rem <- 1.0 - fE_v
  n_s_steps <- max(1L, round(rem / 0.05))
  for (s_i in 0:n_s_steps) {
    fS_v <- round(rem * (s_i / n_s_steps), 4)
    fI_v <- round(max(0.0, 1.0 - fE_v - fS_v), 4)
    th_T <- if (rem > 1e-6) pmin(pmax(fS_v / rem, 0.02), 0.98) else 0.50
    r_sym86  <- eval_order_invariant_retention(donors, fE_v, th_T, fE_v, th_T, stromal_8, immune_6)
    r_muco86 <- eval_order_invariant_retention(donors, fE_v, th_T, 0.65, 0.82, stromal_8, immune_6)
    r_trim86 <- eval_order_invariant_retention(donors, fE_v, th_T, 0.90, 0.50, stromal_8, immune_6)
    r_muco87 <- eval_order_invariant_retention(donors, fE_v, th_T, 0.65, 0.82, stromal_8, immune_7)
    r_trim87 <- eval_order_invariant_retention(donors, fE_v, th_T, 0.90, 0.50, stromal_8, immune_7)
    bx <- 0.5 * (2.0 * fI_v + fS_v)
    by <- (sqrt(3.0) / 2.0) * fS_v
    rc <- rc + 1L
    grid_rows[[rc]] <- data.frame(
      f_E_tumor = fE_v, f_S_tumor = fS_v, f_I_tumor = fI_v,
      bary_x = round(bx, 6), bary_y = round(by, 6),
      tau_unadj_symmetric = round(r_sym86[["tau_unadj"]], 6),
      tau_adj_symmetric_8plus6 = round(r_sym86[["tau_adj"]], 6),
      retention_pct_symmetric_8plus6 = round(r_sym86[["retention_pct"]], 4),
      tau_unadj_asymmetric_mucosa = round(r_muco86[["tau_unadj"]], 6),
      tau_adj_asymmetric_mucosa_8plus6 = round(r_muco86[["tau_adj"]], 6),
      retention_pct_asymmetric_mucosa_8plus6 = round(r_muco86[["retention_pct"]], 4),
      tau_unadj_posthoc_trimmed = round(r_trim86[["tau_unadj"]], 6),
      tau_adj_posthoc_trimmed_8plus6 = round(r_trim86[["tau_adj"]], 6),
      retention_pct_posthoc_trimmed_8plus6 = round(r_trim86[["retention_pct"]], 4),
      retention_pct_asymmetric_mucosa_8plus7 = round(r_muco87[["retention_pct"]], 4),
      retention_pct_posthoc_trimmed_8plus7 = round(r_trim87[["retention_pct"]], 4)
    )
  }
}
df_grid_oi <- do.call(rbind, grid_rows)
write.table(df_grid_oi, file.path(src_dir, "simplex_order_invariant_8plus6_209grid.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)

# 15-Point 1D Purity Slice with B = 5,000 Donor-Cluster Bootstrap + 12-Donor LOO + 4-Endmember (Unified 8+6)
fE_slice <- seq(0.40, 0.96, by = 0.04)
set.seed(20261129L)
boot_oi_fn <- function(d_vec, i_boot) {
  d_sel <- d_vec[i_boot]
  n_s <- length(fE_slice)
  out_v <- numeric(3L * n_s)
  for (k in seq_len(n_s)) {
    fv <- fE_slice[k]
    out_v[k]           <- eval_order_invariant_retention(d_sel, fv, 0.50, fv,   0.50, stromal_8, immune_6)[["retention_pct"]]
    out_v[n_s + k]     <- eval_order_invariant_retention(d_sel, fv, 0.12, 0.55, 0.88, stromal_8, immune_6)[["retention_pct"]]
    out_v[2L * n_s + k]<- eval_order_invariant_retention(d_sel, fv, 0.98, 0.90, 0.50, stromal_8, immune_6)[["retention_pct"]]
  }
  out_v
}
bt_oi <- boot::boot(data = donors, statistic = boot_oi_fn, R = 5000L)

n_s <- length(fE_slice)
slice_oi_rows <- list()
for (k in seq_len(n_s)) {
  fv <- fE_slice[k]
  obs_sym  <- bt_oi$t0[k]
  ci_sym   <- quantile(bt_oi$t[, k], probs = c(0.025, 0.975), na.rm = TRUE)
  obs_asym <- bt_oi$t0[n_s + k]
  ci_asym  <- quantile(bt_oi$t[, n_s + k], probs = c(0.025, 0.975), na.rm = TRUE)
  obs_trim <- bt_oi$t0[2L * n_s + k]
  ci_trim  <- quantile(bt_oi$t[, 2L * n_s + k], probs = c(0.025, 0.975), na.rm = TRUE)

  loo_asym <- vapply(seq_len(n_don), function(dj) {
    eval_order_invariant_retention(donors[-dj], fv, 0.12, 0.55, 0.88, stromal_8, immune_6)[["retention_pct"]]
  }, numeric(1))
  obs_4em <- eval_order_invariant_retention(donors, fv, 0.12, 0.55, 0.88, stromal_8, immune_6,
                                            four_endmember = TRUE, endo_boost_norm = 0.25)[["retention_pct"]]
  obs_asym_87 <- eval_order_invariant_retention(donors, fv, 0.12, 0.55, 0.88, stromal_8, immune_7)[["retention_pct"]]

  slice_oi_rows[[k]] <- data.frame(
    f_E_tumor = fv,
    sym_retention_pct = round(obs_sym, 4),
    sym_boot_ci95_low = round(unname(ci_sym[1]), 4),
    sym_boot_ci95_high = round(unname(ci_sym[2]), 4),
    asym_mucosa_retention_pct = round(obs_asym, 4),
    asym_mucosa_boot_ci95_low = round(unname(ci_asym[1]), 4),
    asym_mucosa_boot_ci95_high = round(unname(ci_asym[2]), 4),
    asym_mucosa_loo_min_pct = round(min(loo_asym), 4),
    asym_mucosa_loo_max_pct = round(max(loo_asym), 4),
    asym_mucosa_4endmember_pct = round(obs_4em, 4),
    asym_mucosa_8plus7_pct = round(obs_asym_87, 4),
    posthoc_trimmed_theta98_retention_pct = round(obs_trim, 4),
    posthoc_trimmed_theta98_boot_ci95_low = round(unname(ci_trim[1]), 4),
    posthoc_trimmed_theta98_boot_ci95_high = round(unname(ci_trim[2]), 4)
  )
}
df_slice_oi <- do.call(rbind, slice_oi_rows)
write.table(df_slice_oi, file.path(src_dir, "simplex_order_invariant_8plus6_15slice_boot5000.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)

# Pre-written 4-parameter asymmetric envelope (fE_T in [0.55, 0.85], fE_N in [0.40, 0.75], theta_S_T in {0.05,0.12,0.20}, theta_S_N in {0.75,0.88,0.95})
env_86 <- numeric(0); env_87 <- numeric(0)
for (fet in seq(0.55, 0.85, by = 0.05)) {
  for (fen in seq(0.40, 0.75, by = 0.05)) {
    for (ths_t in c(0.05, 0.12, 0.20)) {
      for (ths_n in c(0.75, 0.88, 0.95)) {
        if ((1.0 - fet) * ths_t < (1.0 - fen) * ths_n && (1.0 - fet) * (1.0 - ths_t) > (1.0 - fen) * (1.0 - ths_n)) {
          env_86 <- c(env_86, eval_order_invariant_retention(donors, fet, ths_t, fen, ths_n, stromal_8, immune_6)[["retention_pct"]])
          env_87 <- c(env_87, eval_order_invariant_retention(donors, fet, ths_t, fen, ths_n, stromal_8, immune_7)[["retention_pct"]])
        }
      }
    }
  }
}

# 6-point c0 pseudocount scan (c0 in {1, 2, 5, 10, 20, 40} CPM) at representative mucosa point (0.72, 0.12 vs 0.55, 0.88)
c0_grid <- c(1.0, 2.0, 5.0, 10.0, 20.0, 40.0)
df_c0_oi <- do.call(rbind, lapply(c0_grid, function(c0v) {
  r86 <- eval_order_invariant_retention(donors, 0.72, 0.12, 0.55, 0.88, stromal_8, immune_6, c0_val = c0v)
  r87 <- eval_order_invariant_retention(donors, 0.72, 0.12, 0.55, 0.88, stromal_8, immune_7, c0_val = c0v)
  data.frame(
    pseudocount_c0_cpm = c0v,
    tau_unadj = round(r86[["tau_unadj"]], 6),
    tau_adj_8plus6 = round(r86[["tau_adj"]], 6),
    predicted_retention_pct_8plus6 = round(r86[["retention_pct"]], 4),
    predicted_retention_pct_8plus7 = round(r87[["retention_pct"]], 4)
  )
}))
write.table(df_c0_oi, file.path(src_dir, "simplex_order_invariant_8plus6_c0_scan.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)

# Summary JSON
hi_pur <- df_slice_oi[df_slice_oi$f_E_tumor >= 0.88 & df_slice_oi$f_E_tumor <= 0.96, , drop = FALSE]
realised_th_012 <- mean(plogis(qlogis(0.12) + emp_logit_centered))
realised_th_088 <- mean(plogis(qlogis(0.88) + emp_logit_centered))
realised_th_082 <- mean(plogis(qlogis(0.82) + emp_logit_centered))
realised_th_098 <- mean(plogis(qlogis(0.98) + emp_logit_centered))

out_summary <- list(
  r_version = R.version.string,
  limma_version = as.character(packageVersion("limma")),
  nlme_version = as.character(packageVersion("nlme")),
  gse63514_contrasts = df_g63_contrasts,
  ovb_comparison = ovb_all,
  heterogeneity_3cohorts_8plus6 = het_3coh_86,
  heterogeneity_3cohorts_8plus7 = het_3coh_87,
  wald_z_gse9750_vs_gse52903_adj_d = list(
    unified_8plus6 = list(z = round(wald_z_86, 6), p = wald_p_86),
    official_8plus7 = list(z = round(wald_z_87, 6), p = wald_p_87)
  ),
  lme_117_summary = list(
    n_eligible_rows = nrow(sub_elig),
    n_excluded_lt20_rows = sum(sub_df$n_cells < 20L),
    n_excluded_lt20_cells = sum(sub_df$n_cells[sub_df$n_cells < 20L]),
    r_depth_complexity = round(r_dep_comp, 6),
    donor_icc_both = round(as.numeric(nlme::VarCorr(fit_both)[1, "Variance"]) /
                           sum(as.numeric(nlme::VarCorr(fit_both)[1:2, "Variance"])), 6)
  ),
  order_invariant_mixture_summary = list(
    fE_075_permuted_example_pct = round(leg_075_perm, 4),
      fE_080_orig_pct = round(leg_080_orig, 4),
      fE_080_permuted_example_pct = round(leg_080_perm, 4)
    ),
    order_invariant_quadrature_spec = "K = 5 symmetric purity offsets {-0.02, -0.01, 0, +0.01, +0.02} evaluated across all 12 donors independently in Tumor and Control arms with donor-matched centered logit non-epithelial stromal share (60 Tumor + 60 Control synthetic observations per evaluation)",
    permutation_invariance_100_draws_max_abs_diff_pp = c(max_perm_diff_1, max_perm_diff_2),
    realised_mean_stromal_shares_for_nominal_targets = list(
      nominal_012 = round(realised_th_012, 6),
      nominal_082 = round(realised_th_082, 6),
      nominal_088 = round(realised_th_088, 6),
      nominal_098 = round(realised_th_098, 6)
    ),
    grid_209_unified_8plus6 = list(
      symmetric_range_pct = round(range(df_grid_oi$retention_pct_symmetric_8plus6), 4),
      baseline_mucosa_range_pct = round(range(df_grid_oi$retention_pct_asymmetric_mucosa_8plus6), 4),
      posthoc_trimmed_range_pct = round(range(df_grid_oi$retention_pct_posthoc_trimmed_8plus6), 4),
      posthoc_trimmed_min_fE_ge_070_pct = round(min(df_grid_oi$retention_pct_posthoc_trimmed_8plus6[df_grid_oi$f_E_tumor >= 0.70 - 1e-9]), 4),
      posthoc_trimmed_max_fE_reaching_le_43p4 = if (any(df_grid_oi$retention_pct_posthoc_trimmed_8plus6 <= 43.4))
        max(df_grid_oi$f_E_tumor[df_grid_oi$retention_pct_posthoc_trimmed_8plus6 <= 43.4]) else NA_real_
    ),
    grid_209_official_8plus7 = list(
      baseline_mucosa_range_pct = round(range(df_grid_oi$retention_pct_asymmetric_mucosa_8plus7), 4),
      posthoc_trimmed_range_pct = round(range(df_grid_oi$retention_pct_posthoc_trimmed_8plus7), 4),
      posthoc_trimmed_min_fE_ge_070_pct = round(min(df_grid_oi$retention_pct_posthoc_trimmed_8plus7[df_grid_oi$f_E_tumor >= 0.70 - 1e-9]), 4)
    ),
    high_purity_fE_088_096_sym_point_range_8plus6_pct = round(range(hi_pur$sym_retention_pct), 4),
    high_purity_fE_088_096_sym_boot_envelope_8plus6_pct = round(c(min(hi_pur$sym_boot_ci95_low), max(hi_pur$sym_boot_ci95_high)), 4),
    asymmetric_4param_envelope_8plus6_pct = round(range(env_86), 4),
    asymmetric_4param_envelope_8plus7_pct = round(range(env_87), 4),
    c0_scan_8plus6 = df_c0_oi
  )
)

writeLines(toJSON(out_summary, auto_unbox = TRUE, pretty = TRUE, digits = 8),
           file.path(aud_dir, "bulk_ovb_and_mixture_summary.json"))
cat("STEP03_R_ALL_DONE ->", file.path(aud_dir, "bulk_ovb_and_mixture_summary.json"), "\n")
