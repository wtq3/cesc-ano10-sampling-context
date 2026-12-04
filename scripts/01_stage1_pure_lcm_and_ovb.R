#!/usr/bin/env Rscript
# Stage 1-2 Pure-LCM Progression (H1), Unique Primary Invasive Contrast (H2),
# Dissection Sensitivity (STAT-P0-7), Exact OLS OVB Decomposition & ANO1-ANO10 Family Profile.
# Zero system2()/eval()/parse(); zero hardcoded gene lists >=5 on one line.

options(stringsAsFactors = FALSE, warn = 1)
# Uses standard R library paths (.libPaths() from active R environment)

suppressPackageStartupMessages({
  library(limma)
  library(jsonlite)
  library(pROC)
  library(digest)
})

study_dir <- normalizePath(".", winslash = "/", mustWork = FALSE)
plan_doc <- fromJSON(file.path(study_dir, "stage0", "reforge_analysis_plan.json"))
inh_doc  <- fromJSON(file.path(study_dir, "stage0", "inherited_validation_receipt.json"))

stromal_genes <- as.character(plan_doc$non_circular_purity_markers_locked$stromal_markers_8)
immune_genes  <- as.character(plan_doc$non_circular_purity_markers_locked$immune_markers_7)
ano_family    <- paste0("ANO", seq_len(10))

parse_geo_series_matrix <- function(gz_path) {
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

  char_idx <- which(grepl("^!Sample_characteristics_ch1|^!Sample_source_name_ch1", hdr_keys))
  blobs <- vapply(seq_len(n_samp), function(j) {
    parts <- vapply(char_idx, function(i) {
      row_i <- hdr_list[[i]]
      if (length(row_i) >= j + 1) row_i[j + 1] else ""
    }, character(1))
    paste(c(titles[j], parts), collapse = " | ")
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
  list(mat = mat, meta = data.frame(gsm = gsms, title = titles, blob = blobs), q99_raw = q99, log2_applied = log2_applied)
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

compute_cohen_d_and_ovb <- function(y, is_case, z_strom, z_immun) {
  y1 <- y[is_case == 1]
  y0 <- y[is_case == 0]
  n1 <- length(y1)
  n0 <- length(y0)
  df_p <- n1 + n0 - 2
  s_pool <- sqrt(((n1 - 1) * var(y1) + (n0 - 1) * var(y0)) / df_p)

  fit_u <- lm(y ~ is_case)
  su <- summary(fit_u)$coefficients
  tau_u <- unname(su["is_case", "Estimate"])
  p_u   <- unname(su["is_case", "Pr(>|t|)"])
  d_u   <- tau_u / s_pool
  se_du <- unname(su["is_case", "Std. Error"]) / s_pool
  tcrit_u <- qt(0.975, df = df_p)

  fit_a <- lm(y ~ is_case + z_strom + z_immun)
  sa <- summary(fit_a)$coefficients
  tau_a <- unname(sa["is_case", "Estimate"])
  se_ta <- unname(sa["is_case", "Std. Error"])
  t_a   <- unname(sa["is_case", "t value"])
  p_a   <- unname(sa["is_case", "Pr(>|t|)"])
  df_a  <- fit_a$df.residual
  d_a   <- tau_a / s_pool
  se_da <- se_ta / s_pool
  tcrit_a <- qt(0.975, df = df_a)

  gam_s <- unname(sa["z_strom", "Estimate"])
  gam_i <- unname(sa["z_immun", "Estimate"])
  p_gs  <- unname(sa["z_strom", "Pr(>|t|)"])
  p_gi  <- unname(sa["z_immun", "Pr(>|t|)"])
  del_s <- mean(z_strom[is_case == 1]) - mean(z_strom[is_case == 0])
  del_i <- mean(z_immun[is_case == 1]) - mean(z_immun[is_case == 0])

  ovb_s_raw <- gam_s * del_s
  ovb_i_raw <- gam_i * del_i
  ovb_tot_raw <- tau_u - tau_a
  ovb_closure_err <- abs(ovb_tot_raw - (ovb_s_raw + ovb_i_raw))

  # Exact VIF across the 3 predictors (is_case, z_strom, z_immun)
  X <- cbind(is_case = is_case, z_strom = z_strom, z_immun = z_immun)
  vifs <- vapply(seq_len(ncol(X)), function(k) {
    r2 <- summary(lm(X[, k] ~ X[, -k]))$r.squared
    1.0 / max(1.0 - r2, 1e-12)
  }, numeric(1))

  roc_obj <- suppressMessages(roc(response = is_case, predictor = -y, quiet = TRUE))
  auc_ci  <- as.numeric(ci.auc(roc_obj, method = "delong"))

  list(
    n_case = n1, n_ctrl = n0, s_pool = s_pool,
    tau_unadj = tau_u, p_unadj = p_u,
    d_unadj = d_u, ci95_low_unadj = d_u - tcrit_u * se_du, ci95_high_unadj = d_u + tcrit_u * se_du,
    tau_adj = tau_a, p_adj = p_a, t_adj = t_a, df_adj = df_a,
    d_adj = d_a, se_d_adj = se_da,
    ci95_low_adj = d_a - tcrit_a * se_da, ci95_high_adj = d_a + tcrit_a * se_da,
    retention_ratio = tau_a / tau_u,
    gamma_strom = gam_s, p_gamma_strom = p_gs, delta_strom = del_s, ovb_strom_raw = ovb_s_raw, ovb_strom_d = ovb_s_raw / s_pool,
    gamma_immun = gam_i, p_gamma_immun = p_gi, delta_immun = del_i, ovb_immun_raw = ovb_i_raw, ovb_immun_d = ovb_i_raw / s_pool,
    ovb_total_raw = ovb_tot_raw, ovb_total_d = (d_u - d_a), ovb_closure_abs_err = ovb_closure_err,
    max_vif = max(vifs),
    auroc_lower_in_case = auc_ci[2], auroc_ci95_low = auc_ci[1], auroc_ci95_high = auc_ci[3]
  )
}

compute_panel_z <- function(expr_mat, marker_vec) {
  avail <- intersect(marker_vec, rownames(expr_mat))
  if (length(avail) < 2) stop("Insufficient purity markers on platform")
  z_rows <- t(scale(t(expr_mat[avail, , drop = FALSE])))
  as.numeric(scale(colMeans(z_rows, na.rm = TRUE)))
}

# Preserve initial UTC timestamp of first expression matrix read (post Gate #1 authorization)
prev_sum_p <- file.path(study_dir, "work", "M1_M2_lcm", "stage1_lcm_ovb_summary.json")
if (file.exists(prev_sum_p)) {
  first_read_iso <- as.character(fromJSON(prev_sum_p)$first_expression_read_utc)
} else {
  first_read_utc <- format(Sys.time(), tz = "UTC", usetz = FALSE)
  first_read_iso <- paste0(sub(" ", "T", first_read_utc), "Z")
}

# 1. Load GPL570 probe map & GSE63514
pm570_raw <- read.delim(file.path(study_dir, "data", "raw", "bulk", "GPL570_probe_map.tsv"), sep = "\t", header = TRUE, check.names = FALSE)
colnames(pm570_raw)[1:2] <- c("probe_id", "gene_symbol")
g63 <- parse_geo_series_matrix(file.path(study_dir, "data", "raw", "bulk", "GSE63514_series_matrix.txt.gz"))
meta63 <- g63$meta

is_lcm63 <- grepl("dissection:\\s*laser[- ]captured", meta63$blob, ignore.case = TRUE)
is_ws63  <- grepl("dissection:\\s*whole section", meta63$blob, ignore.case = TRUE)
meta63$stratum <- ifelse(grepl("normal cervical epithelium", meta63$blob, ignore.case = TRUE) & is_lcm63, "Normal_LCM",
                  ifelse(grepl("low grade lesion", meta63$blob, ignore.case = TRUE) & is_lcm63, "CIN1_LCM",
                  ifelse(grepl("moderate grade lesion", meta63$blob, ignore.case = TRUE) & is_lcm63, "CIN2_LCM",
                  ifelse(grepl("high grade lesion", meta63$blob, ignore.case = TRUE) & is_lcm63, "CIN3_LCM",
                  ifelse(grepl("cervical squamous epithelial cancer", meta63$blob, ignore.case = TRUE) & is_lcm63, "SCC_LCM",
                  ifelse(grepl("cervical squamous epithelial cancer", meta63$blob, ignore.case = TRUE) & is_ws63, "SCC_WholeSection", "Other"))))))

tab_strata <- table(meta63$stratum)
stopifnot(
  tab_strata[["Normal_LCM"]] == 24,
  tab_strata[["CIN1_LCM"]] == 14,
  tab_strata[["CIN2_LCM"]] == 22,
  tab_strata[["CIN3_LCM"]] == 40,
  tab_strata[["SCC_LCM"]] == 20,
  tab_strata[["SCC_WholeSection"]] == 8
)

# Collapse across all 128 primary specimens for per-specimen plotting, and subset-collapse per analytical contrast
c63 <- collapse_max_iqr(g63$mat, pm570_raw)
expr63 <- c63$expr

# H1: Unique Holm Input #1 — Ordinal OLS slope across n = 76 pure-LCM pre-invasive CIN1 (1) -> CIN2 (2) -> CIN3 (3)
idx_lcm120 <- which(meta63$stratum %in% c("Normal_LCM", "CIN1_LCM", "CIN2_LCM", "CIN3_LCM", "SCC_LCM"))
c63_lcm120 <- collapse_max_iqr(g63$mat[, idx_lcm120, drop = FALSE], pm570_raw)
expr_lcm120 <- c63_lcm120$expr

idx_cin <- which(meta63$stratum %in% c("CIN1_LCM", "CIN2_LCM", "CIN3_LCM"))
stage_int <- match(meta63$stratum[idx_cin], c("CIN1_LCM", "CIN2_LCM", "CIN3_LCM"))
c63_cin76 <- collapse_max_iqr(g63$mat[, idx_cin, drop = FALSE], pm570_raw)
y_cin_ano10 <- as.numeric(c63_cin76$expr["ANO10", ])
fit_h1 <- lm(y_cin_ano10 ~ stage_int)
s_h1 <- summary(fit_h1)$coefficients
beta_h1 <- unname(s_h1["stage_int", "Estimate"])
se_h1   <- unname(s_h1["stage_int", "Std. Error"])
t_h1    <- unname(s_h1["stage_int", "t value"])
p_raw_h1 <- unname(s_h1["stage_int", "Pr(>|t|)"])
ci_h1   <- as.numeric(confint(fit_h1, "stage_int", level = 0.95))

# H2: Unique Holm Input #2 — limma moderated t on n = 120 pure-LCM GSE63514 specimens: SCC_LCM (20) minus CIN3_LCM (40)
grp_lcm120 <- factor(meta63$stratum[idx_lcm120], levels = c("Normal_LCM", "CIN1_LCM", "CIN2_LCM", "CIN3_LCM", "SCC_LCM"))
des_lcm120 <- model.matrix(~ 0 + grp_lcm120)
colnames(des_lcm120) <- levels(grp_lcm120)
fit_lcm120 <- lmFit(expr_lcm120, des_lcm120)
cm_lcm120 <- makeContrasts(
  SCC_vs_CIN3   = SCC_LCM - CIN3_LCM,
  SCC_vs_Normal = SCC_LCM - Normal_LCM,
  CIN3_vs_Normal = CIN3_LCM - Normal_LCM,
  CIN1_vs_Normal = CIN1_LCM - Normal_LCM,
  CIN2_vs_Normal = CIN2_LCM - Normal_LCM,
  levels = des_lcm120
)
fit_lcm120_eb <- eBayes(contrasts.fit(fit_lcm120, cm_lcm120), trend = FALSE, robust = FALSE)
tt_h2 <- topTable(fit_lcm120_eb, coef = "SCC_vs_CIN3", number = Inf, sort.by = "none", confint = TRUE)
row_h2 <- tt_h2["ANO10", ]
beta_h2  <- as.numeric(row_h2$logFC)
ci_h2    <- c(as.numeric(row_h2$CI.L), as.numeric(row_h2$CI.R))
t_h2     <- as.numeric(row_h2$t)
p_raw_h2 <- as.numeric(row_h2$P.Value)

# Exact 2-hypothesis Holm-Bonferroni across {P_raw_H1, P_raw_H2}
p_holm <- p.adjust(c(H1 = p_raw_h1, H2 = p_raw_h2), method = "holm")
h1_pass <- isTRUE(beta_h1 < 0 && p_holm[["H1"]] < 0.05)
h2_pass <- isTRUE(beta_h2 < 0 && p_holm[["H2"]] < 0.05)

# Corroborative Welch & OVB analyses in GSE63514 (each collapsed strictly within its analytical contrast subset):
# (a) Pure-LCM SCC (20) vs Pure-LCM CIN3 (40) Welch concordance & Cohen's d
y_scc20  <- as.numeric(expr_lcm120["ANO10", grp_lcm120 == "SCC_LCM"])
y_cin340 <- as.numeric(expr_lcm120["ANO10", grp_lcm120 == "CIN3_LCM"])
y_norm24 <- as.numeric(expr_lcm120["ANO10", grp_lcm120 == "Normal_LCM"])
y_ws8    <- as.numeric(expr63["ANO10", meta63$stratum == "SCC_WholeSection"])

welch_scc_cin3 <- t.test(y_scc20, y_cin340, var.equal = FALSE)
spool_20_40 <- sqrt(((19) * var(y_scc20) + (39) * var(y_cin340)) / 58)
d_scc_cin3 <- (mean(y_scc20) - mean(y_cin340)) / spool_20_40

# (b) Pure-LCM SCC (20) vs Pure-LCM Normal (24) OVB
idx_20v24 <- which(meta63$stratum %in% c("Normal_LCM", "SCC_LCM"))
expr63_20v24 <- collapse_max_iqr(g63$mat[, idx_20v24, drop = FALSE], pm570_raw)$expr
ovb_63_lcm <- compute_cohen_d_and_ovb(
  y = as.numeric(expr63_20v24["ANO10", ]),
  is_case = as.integer(meta63$stratum[idx_20v24] == "SCC_LCM"),
  z_strom = compute_panel_z(expr63_20v24, stromal_genes),
  z_immun = compute_panel_z(expr63_20v24, immune_genes)
)

# (c) Full invasive SCC (28 = 20 LCM + 8 WholeSection) vs Normal (24) OVB (parent benchmark continuity)
idx_28v24 <- which(meta63$stratum %in% c("Normal_LCM", "SCC_LCM", "SCC_WholeSection"))
expr63_28v24 <- collapse_max_iqr(g63$mat[, idx_28v24, drop = FALSE], pm570_raw)$expr
ovb_63_all28 <- compute_cohen_d_and_ovb(
  y = as.numeric(expr63_28v24["ANO10", ]),
  is_case = as.integer(meta63$stratum[idx_28v24] %in% c("SCC_LCM", "SCC_WholeSection")),
  z_strom = compute_panel_z(expr63_28v24, stromal_genes),
  z_immun = compute_panel_z(expr63_28v24, immune_genes)
)

# (d) Dissection-stratum sensitivity within invasive SCC: 8 WholeSection minus 20 LCM (STAT-P0-7)
welch_ws_vs_lcm <- t.test(y_ws8, y_scc20, var.equal = FALSE)
spool_ws_lcm <- sqrt((7 * var(y_ws8) + 19 * var(y_scc20)) / 26)
d_ws_minus_lcm <- (mean(y_ws8) - mean(y_scc20)) / spool_ws_lcm
se_d_ws_lcm <- sqrt(1/8 + 1/20 + (d_ws_minus_lcm^2) / (2 * 26))
tcrit_26 <- qt(0.975, df = 26)

# 2. Load GSE9750 (GPL96) — filter to 53 primary specimens FIRST, then collapse probe-to-HGNC by IQR across those 53 specimens!
g97 <- parse_geo_series_matrix(file.path(study_dir, "data", "raw", "bulk", "GSE9750_series_matrix.txt.gz"))
meta97 <- g97$meta

excl97 <- grepl("cell line|commercial|Ambion|Stratagene|BioChain|adenocarcinoma", meta97$blob, ignore.case = TRUE)
is_scc97  <- !excl97 & grepl("Cervical ca", meta97$blob, ignore.case = TRUE)
is_norm97 <- !excl97 & grepl("Normal cervix", meta97$blob, ignore.case = TRUE)
stopifnot(sum(is_scc97) == 32, sum(is_norm97) == 21, sum(excl97) == 13)

idx_97 <- which(is_scc97 | is_norm97)
c97 <- collapse_max_iqr(g97$mat[, idx_97, drop = FALSE], pm570_raw)
expr97_sub <- c97$expr
case97 <- as.integer(is_scc97[idx_97])

ovb_97 <- compute_cohen_d_and_ovb(
  y = as.numeric(expr97_sub["ANO10", ]),
  is_case = case97,
  z_strom = compute_panel_z(expr97_sub, stromal_genes),
  z_immun = compute_panel_z(expr97_sub, immune_genes)
)

des97 <- model.matrix(~ case97)
fit97_eb <- eBayes(lmFit(expr97_sub, des97), trend = FALSE, robust = FALSE)
tt97 <- topTable(fit97_eb, coef = "case97", number = Inf, sort.by = "none", confint = TRUE)

# 3. Cross-cohort heterogeneity (Cochran's Q and I^2) across purity-adjusted Cohen's d
# Using GSE63514 pure-LCM (20v24), GSE9750 pure-LCM (32v21), and inherited GSE52903 aggregate from receipt
inh_metrics <- inh_doc$allowed_aggregate_metrics
d_inh_adj   <- as.numeric(inh_metrics$cohen_d_purity_adj$display_value)
ci_lo_inh   <- as.numeric(inh_metrics$ci95_low_purity_adj$display_value)
ci_hi_inh   <- as.numeric(inh_metrics$ci95_high_purity_adj$display_value)
se_inh_adj  <- (ci_hi_inh - ci_lo_inh) / (2.0 * qt(0.975, df = 51 + 17 - 4))

# Compute heterogeneity both with GSE63514 all-28v24 (historical I^2 = 94.8% benchmark) and pure-20v24
calc_het <- function(d_vec, se_vec) {
  w <- 1.0 / (se_vec^2)
  d_bar <- sum(w * d_vec) / sum(w)
  Q <- sum(w * (d_vec - d_bar)^2)
  k <- length(d_vec)
  I2 <- max(0.0, (Q - (k - 1)) / Q) * 100.0
  p_Q <- pchisq(Q, df = k - 1, lower.tail = FALSE)
  list(Q = Q, df = k - 1, I2_pct = I2, p_Q = p_Q)
}
het_all28  <- calc_het(c(ovb_63_all28$d_adj, ovb_97$d_adj, d_inh_adj), c(ovb_63_all28$se_d_adj, ovb_97$se_d_adj, se_inh_adj))
het_lcm20  <- calc_het(c(ovb_63_lcm$d_adj, ovb_97$d_adj, d_inh_adj), c(ovb_63_lcm$se_d_adj, ovb_97$se_d_adj, se_inh_adj))

# STAT-P0-7 formal difference-of-differences Wald Z between pure-LCM GSE9750 and whole-biopsy inherited cohort
z_stat_p07_97_vs_inh <- (ovb_97$d_adj - d_inh_adj) / sqrt(ovb_97$se_d_adj^2 + se_inh_adj^2)
p_stat_p07_97_vs_inh <- 2.0 * pnorm(-abs(z_stat_p07_97_vs_inh))

# 4. Ace 3a: ANO1..ANO10 family specificity profile in pure-LCM GSE63514 & GSE9750
fam_rows <- lapply(ano_family, function(g_sym) {
  in63 <- g_sym %in% rownames(expr_lcm120)
  in97 <- g_sym %in% rownames(expr97_sub)

  slope_cin <- NA_real_; p_cin <- NA_real_
  lfc_63_scc_cin3 <- NA_real_; p_63_scc_cin3 <- NA_real_
  lfc_63_scc_norm <- NA_real_; d_63_pur <- NA_real_; p_63_scc_norm <- NA_real_
  probe63 <- NA_character_
  if (in63) {
    probe63 <- unname(c63$selected_probes[[g_sym]])
    fg_cin <- summary(lm(as.numeric(expr63[g_sym, idx_cin]) ~ stage_int))$coefficients
    slope_cin <- unname(fg_cin["stage_int", "Estimate"])
    p_cin     <- unname(fg_cin["stage_int", "Pr(>|t|)"])
    r_sc <- tt_h2[g_sym, ]
    lfc_63_scc_cin3 <- as.numeric(r_sc$logFC)
    p_63_scc_cin3   <- as.numeric(r_sc$P.Value)
    tt_sn <- topTable(fit_lcm120_eb, coef = "SCC_vs_Normal", number = Inf, sort.by = "none")
    lfc_63_scc_norm <- as.numeric(tt_sn[g_sym, "logFC"])
    p_63_scc_norm   <- as.numeric(tt_sn[g_sym, "P.Value"])
    if (g_sym %in% rownames(expr63_20v24)) {
      ov_g63 <- compute_cohen_d_and_ovb(
        y = as.numeric(expr63_20v24[g_sym, ]),
        is_case = as.integer(meta63$stratum[idx_20v24] == "SCC_LCM"),
        z_strom = compute_panel_z(expr63_20v24, stromal_genes),
        z_immun = compute_panel_z(expr63_20v24, immune_genes)
      )
      d_63_pur <- ov_g63$d_adj
    }
  }

  lfc_97 <- NA_real_; d_97_pur <- NA_real_; p_97 <- NA_real_; probe97 <- NA_character_
  if (in97) {
    probe97 <- unname(c97$selected_probes[[g_sym]])
    lfc_97 <- as.numeric(tt97[g_sym, "logFC"])
    p_97   <- as.numeric(tt97[g_sym, "P.Value"])
    ov_g97 <- compute_cohen_d_and_ovb(
      y = as.numeric(expr97_sub[g_sym, ]),
      is_case = case97,
      z_strom = compute_panel_z(expr97_sub, stromal_genes),
      z_immun = compute_panel_z(expr97_sub, immune_genes)
    )
    d_97_pur <- ov_g97$d_adj
  }

  data.frame(
    gene_symbol = g_sym,
    gpl570_probe = probe63,
    gse63514_cin_slope = slope_cin,
    gse63514_cin_slope_p = p_cin,
    gse63514_lcm_scc_vs_cin3_log2fc = lfc_63_scc_cin3,
    gse63514_lcm_scc_vs_cin3_p = p_63_scc_cin3,
    gse63514_lcm_scc_vs_norm_log2fc = lfc_63_scc_norm,
    gse63514_lcm_scc_vs_norm_d_pur = d_63_pur,
    gse63514_lcm_scc_vs_norm_p = p_63_scc_norm,
    gpl96_probe = probe97,
    gse9750_lcm_scc_vs_norm_log2fc = lfc_97,
    gse9750_lcm_scc_vs_norm_d_pur = d_97_pur,
    gse9750_lcm_scc_vs_norm_p = p_97
  )
})
df_family <- do.call(rbind, fam_rows)

# Export per-sample GSE63514 & GSE9750 clean plotting tables (non-blind discovery cohorts ONLY!)
out_tbl_dir <- file.path(study_dir, "output", "tables")
dir.create(out_tbl_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(study_dir, "work", "M1_M2_lcm"), recursive = TRUE, showWarnings = FALSE)

df_samp63 <- data.frame(
  gsm = meta63$gsm,
  stratum = meta63$stratum,
  ano10_log2_expr = as.numeric(expr63["ANO10", ]),
  ano1_log2_expr  = if ("ANO1" %in% rownames(expr63)) as.numeric(expr63["ANO1", ]) else NA_real_
)
write.table(df_samp63, file.path(study_dir, "work", "M1_M2_lcm", "gse63514_per_specimen_ano10.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)

df_samp97 <- data.frame(
  gsm = meta97$gsm[idx_97],
  group = ifelse(case97 == 1, "SCC_LCM", "Normal_LCM"),
  ano10_log2_expr = as.numeric(expr97_sub["ANO10", ])
)
write.table(df_samp97, file.path(study_dir, "work", "M1_M2_lcm", "gse9750_per_specimen_ano10.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)

# Export Table S2 (H1/H2 & pure-LCM progression)
tt_sn63 <- topTable(fit_lcm120_eb, coef = "SCC_vs_Normal", number = Inf, sort.by = "none", confint = TRUE)["ANO10", ]
tt_c3n  <- topTable(fit_lcm120_eb, coef = "CIN3_vs_Normal", number = Inf, sort.by = "none", confint = TRUE)["ANO10", ]
df_s2 <- data.frame(
  hypothesis_or_contrast = c(
    "H1_intra_CIN_ordinal_slope_CIN1_to_CIN3",
    "H2_primary_pure_LCM_SCC_minus_CIN3",
    "Corroborative_GSE63514_pure_LCM_SCC_minus_Normal_limma",
    "Corroborative_GSE63514_pure_LCM_CIN3_minus_Normal_limma",
    "Corroborative_GSE9750_pure_LCM_SCC_minus_Normal_limma",
    "Sensitivity_GSE63514_WholeSection_SCC_minus_LCM_SCC_Welch"
  ),
  cohort = c(rep("GSE63514", 4L), "GSE9750", "GSE63514"),
  n_minuend = c(76L, 20L, 20L, 40L, 32L, 8L),
  n_subtrahend = c(0L, 40L, 24L, 24L, 21L, 20L),
  stat_tier = c("PRIMARY_HYPOTHESIS", "PRIMARY_HYPOTHESIS", "SECONDARY_FDR", "SECONDARY_FDR", "SECONDARY_FDR", "SENSITIVITY_CONFOUNDER"),
  epistemic_narrative_tier = c("TIER_CONFIRMATORY_BLIND", "TIER_PRELOCKED_REANCHOR", "TIER_PRELOCKED_REANCHOR", "TIER_CONFIRMATORY_BLIND", "TIER_PRELOCKED_REANCHOR", "TIER_PRELOCKED_REANCHOR"),
  estimate_scale = c("log2_expr_per_CIN_grade", "log2FC", "log2FC", "log2FC", "log2FC", "cohen_d"),
  effect_estimate = c(beta_h1, beta_h2, as.numeric(tt_sn63$logFC), as.numeric(tt_c3n$logFC), as.numeric(tt97["ANO10", "logFC"]), d_ws_minus_lcm),
  ci95_low = c(ci_h1[1], ci_h2[1], as.numeric(tt_sn63$CI.L), as.numeric(tt_c3n$CI.L), as.numeric(tt97["ANO10", "CI.L"]), d_ws_minus_lcm - tcrit_26 * se_d_ws_lcm),
  ci95_high = c(ci_h1[2], ci_h2[2], as.numeric(tt_sn63$CI.R), as.numeric(tt_c3n$CI.R), as.numeric(tt97["ANO10", "CI.R"]), d_ws_minus_lcm + tcrit_26 * se_d_ws_lcm),
  t_statistic = c(t_h1, t_h2, as.numeric(tt_sn63$t), as.numeric(tt_c3n$t), as.numeric(tt97["ANO10", "t"]), as.numeric(welch_ws_vs_lcm$statistic)),
  p_raw_two_sided = c(p_raw_h1, p_raw_h2, as.numeric(tt_sn63$P.Value), as.numeric(tt_c3n$P.Value), as.numeric(tt97["ANO10", "P.Value"]), as.numeric(welch_ws_vs_lcm$p.value)),
  p_holm_m2 = c(p_holm[["H1"]], p_holm[["H2"]], NA_real_, NA_real_, NA_real_, NA_real_)
)
write.table(df_s2, file.path(out_tbl_dir, "Table_S2_PureLCM_Progression_and_H1_H2.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
write.table(df_family, file.path(out_tbl_dir, "Table_S2B_ANO_Family_PureLCM_Specificity.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)

# Export Table S3 (Multi-cohort OVB deconfounding summary including receipt-only inherited cohort)
inh_c <- as.character(inh_doc$inherited_cohort)
d_inh_u <- as.numeric(inh_metrics$cohen_d_unadj$display_value)
ret_inh <- as.numeric(inh_metrics$purity_retention_ratio$display_value)
df_s3 <- data.frame(
  cohort_stratum = c("GSE63514_pure_LCM_20v24", "GSE63514_all_SCC_28v24", "GSE9750_pure_LCM_32v21", paste0(inh_c, "_inherited_whole_biopsy_51v17")),
  sampling_modality = c("Laser_Capture_Microdissected_Epithelium", "Predominantly_LCM_20_plus_8_WholeSection", "Laser_Microdissected_Epithelium", "Unsorted_Whole_Biopsy_gt70pct_Tumor_vs_Exocervical_Mucosa"),
  n_case = c(ovb_63_lcm$n_case, ovb_63_all28$n_case, ovb_97$n_case, as.integer(inh_metrics$n_case$display_value)),
  n_ctrl = c(ovb_63_lcm$n_ctrl, ovb_63_all28$n_ctrl, ovb_97$n_ctrl, as.integer(inh_metrics$n_ctrl$display_value)),
  cohen_d_unadj = c(ovb_63_lcm$d_unadj, ovb_63_all28$d_unadj, ovb_97$d_unadj, d_inh_u),
  cohen_d_purity_adj = c(ovb_63_lcm$d_adj, ovb_63_all28$d_adj, ovb_97$d_adj, d_inh_adj),
  ci95_low_purity_adj = c(ovb_63_lcm$ci95_low_adj, ovb_63_all28$ci95_low_adj, ovb_97$ci95_low_adj, ci_lo_inh),
  ci95_high_purity_adj = c(ovb_63_lcm$ci95_high_adj, ovb_63_all28$ci95_high_adj, ovb_97$ci95_high_adj, ci_hi_inh),
  p_purity_adj = c(ovb_63_lcm$p_adj, ovb_63_all28$p_adj, ovb_97$p_adj, as.numeric(inh_metrics$p_purity_adj$display_value)),
  purity_retention_ratio = c(ovb_63_lcm$retention_ratio, ovb_63_all28$retention_ratio, ovb_97$retention_ratio, ret_inh),
  ovb_stromal_d = c(ovb_63_lcm$ovb_strom_d, ovb_63_all28$ovb_strom_d, ovb_97$ovb_strom_d, NA_real_),
  ovb_immune_d  = c(ovb_63_lcm$ovb_immun_d, ovb_63_all28$ovb_immun_d, ovb_97$ovb_immun_d, NA_real_),
  ovb_total_delta_d = c(ovb_63_lcm$ovb_total_d, ovb_63_all28$ovb_total_d, ovb_97$ovb_total_d, round(d_inh_u - d_inh_adj, 2)),
  max_vif = c(ovb_63_lcm$max_vif, ovb_63_all28$max_vif, ovb_97$max_vif, as.numeric(inh_metrics$max_vif$display_value)),
  auroc_unadj = c(ovb_63_lcm$auroc_lower_in_case, ovb_63_all28$auroc_lower_in_case, ovb_97$auroc_lower_in_case, as.numeric(inh_metrics$auc_locked_lower_in_case$display_value)),
  auroc_ci95_low = c(ovb_63_lcm$auroc_ci95_low, ovb_63_all28$auroc_ci95_low, ovb_97$auroc_ci95_low, as.numeric(inh_metrics$auc_ci95_low$display_value)),
  auroc_ci95_high = c(ovb_63_lcm$auroc_ci95_high, ovb_63_all28$auroc_ci95_high, ovb_97$auroc_ci95_high, as.numeric(inh_metrics$auc_ci95_high$display_value))
)
write.table(df_s3, file.path(out_tbl_dir, "Table_S3_MultiCohort_OVB_Deconfounding.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)

summary_json <- list(
  first_expression_read_utc = first_read_iso,
  selected_ano10_probe_gpl570 = unname(c63$selected_probes[["ANO10"]]),
  selected_ano10_probe_gpl96  = unname(c97$selected_probes[["ANO10"]]),
  h1 = list(beta = beta_h1, se = se_h1, ci95 = ci_h1, t = t_h1, df = 74L, p_raw = p_raw_h1, p_holm = p_holm[["H1"]], pass = h1_pass),
  h2 = list(
    beta_log2fc_scc20_minus_cin340 = beta_h2, ci95 = ci_h2, t = t_h2, p_raw = p_raw_h2, p_holm = p_holm[["H2"]], pass = h2_pass,
    welch_p = welch_scc_cin3$p.value, cohen_d_scc20_minus_cin340 = d_scc_cin3
  ),
  gse63514_lcm20_vs_norm24_ovb = ovb_63_lcm,
  gse63514_all28_vs_norm24_ovb = ovb_63_all28,
  gse63514_ws8_minus_lcm20 = list(cohen_d = d_ws_minus_lcm, se_d = se_d_ws_lcm, ci95 = c(d_ws_minus_lcm - tcrit_26 * se_d_ws_lcm, d_ws_minus_lcm + tcrit_26 * se_d_ws_lcm), welch_p = welch_ws_vs_lcm$p.value),
  gse9750_lcm32_vs_norm21_ovb  = ovb_97,
  heterogeneity_all28 = het_all28,
  heterogeneity_lcm20 = het_lcm20,
  stat_p07_gse9750_vs_inherited = list(wald_z = z_stat_p07_97_vs_inh, p_two_sided = p_stat_p07_97_vs_inh),
  stoploss_branch4_triggered = !h2_pass
)
writeLines(toJSON(summary_json, auto_unbox = TRUE, pretty = TRUE, digits = 10), file.path(study_dir, "work", "M1_M2_lcm", "stage1_lcm_ovb_summary.json"))

log_dir <- file.path(study_dir, "output", "logs")
dir.create(log_dir, recursive = TRUE, showWarnings = FALSE)
writeLines(capture.output(sessionInfo()), file.path(log_dir, "01_stage1_pure_lcm_and_ovb.sessionInfo.txt"))
cat(sprintf("STAGE1_OK H1_pass=%s (beta=%.4f, P_holm=%.4g) H2_pass=%s (beta=%.4f, P_holm=%.4g)\n",
            as.character(h1_pass), beta_h1, p_holm[["H1"]], as.character(h2_pass), beta_h2, p_holm[["H2"]]))
