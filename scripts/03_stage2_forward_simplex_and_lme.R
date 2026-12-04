#!/usr/bin/env Rscript
# Stage 2-3 Ace 1 Forward 3-Endmember Biopsy Retention Simplex (boot B=5000, seed=20261129L + LOO + 4-Endmember)
# and nlme::lme Donor Random-Intercept Fine-Grained Subcluster Hierarchy.
# Listed in sim_scripts. Zero system2()/eval()/parse(); zero forbidden manifold tokens.

options(stringsAsFactors = FALSE, warn = 1)
# Uses standard R library paths (.libPaths() from active R environment)

suppressPackageStartupMessages({
  library(boot)
  library(nlme)
  library(jsonlite)
})

study_dir <- normalizePath(".", winslash = "/", mustWork = FALSE)
plan_doc  <- fromJSON(file.path(study_dir, "stage0", "reforge_analysis_plan.json"))
inh_doc   <- fromJSON(file.path(study_dir, "stage0", "inherited_validation_receipt.json"))
s1_sum    <- fromJSON(file.path(study_dir, "work", "M1_M2_lcm", "stage1_lcm_ovb_summary.json"))

stromal_genes <- as.character(plan_doc$non_circular_purity_markers_locked$stromal_markers_8)
immune_genes  <- as.character(plan_doc$non_circular_purity_markers_locked$immune_markers_7)
inh_ret_target <- as.numeric(inh_doc$allowed_aggregate_metrics$purity_retention_ratio$display_value)

# -----------------------------------------------------------------------------
# PART A: Ace 2a — nlme::lme Donor Random-Intercept Fine-Grained Subcluster Model
# -----------------------------------------------------------------------------
sub_df <- read.delim(file.path(study_dir, "work", "M5_scrna", "donor_subcluster_pseudobulk.tsv"), sep = "\t", header = TRUE)
sub_elig <- sub_df[sub_df$n_cells >= 20L, , drop = FALSE]
donor_cnts <- table(sub_elig$subcluster)
keep_subs <- names(donor_cnts[donor_cnts >= 6L])
sub_elig <- sub_elig[sub_elig$subcluster %in% keep_subs, , drop = FALSE]

sub_elig$z_log1p_nCount   <- as.numeric(scale(sub_elig$mean_log1p_nCount))
sub_elig$z_log1p_nFeature <- as.numeric(scale(sub_elig$mean_log1p_nFeature))

# Reference level = Basal_Keratinocyte (core malignant squamous epithelial compartment)
ref_lvl <- if ("Basal_Keratinocyte" %in% keep_subs) "Basal_Keratinocyte" else sort(keep_subs)[1]
other_lvls <- sort(setdiff(keep_subs, ref_lvl))
sub_elig$subcluster <- factor(sub_elig$subcluster, levels = c(ref_lvl, other_lvls))
sub_elig$donor_id   <- factor(sub_elig$donor_id)

fit_lme <- nlme::lme(
  fixed  = expr_log1p_cpm ~ subcluster + z_log1p_nCount + z_log1p_nFeature,
  random = ~ 1 | donor_id,
  data   = sub_elig,
  method = "REML"
)
tt_lme <- as.data.frame(summary(fit_lme)$tTable)
vc_mat <- nlme::VarCorr(fit_lme)
var_donor <- as.numeric(vc_mat[1, "Variance"])
var_resid <- as.numeric(vc_mat[2, "Variance"])
icc_donor <- var_donor / max(var_donor + var_resid, 1e-12)

# Compute marginal covariate-adjusted mean per subcluster + contrast vs Basal_Keratinocyte
b_fix <- nlme::fixef(fit_lme)
V_fix <- stats::vcov(fit_lme)
all_lvls <- levels(sub_elig$subcluster)

lme_rows <- lapply(seq_along(all_lvls), function(k) {
  sname <- all_lvls[k]
  sub_k <- sub_elig[sub_elig$subcluster == sname, , drop = FALSE]
  parent_comp <- unique(sub_k$parent_compartment)[1]
  # Marginal estimate at z_log1p_nCount = 0, z_log1p_nFeature = 0
  w_vec <- rep(0.0, length(b_fix))
  names(w_vec) <- names(b_fix)
  w_vec["(Intercept)"] <- 1.0
  coef_nm <- paste0("subcluster", sname)
  if (coef_nm %in% names(w_vec)) w_vec[coef_nm] <- 1.0
  est_marg <- sum(w_vec * b_fix)
  se_marg  <- sqrt(as.numeric(t(w_vec) %*% V_fix %*% w_vec))

  if (k == 1L) {
    diff_vs_ref <- 0.0; se_diff <- NA_real_; df_k <- NA_real_; t_k <- NA_real_; p_k <- NA_real_
  } else {
    diff_vs_ref <- as.numeric(tt_lme[coef_nm, "Value"])
    se_diff     <- as.numeric(tt_lme[coef_nm, "Std.Error"])
    df_k        <- as.numeric(tt_lme[coef_nm, "DF"])
    t_k         <- as.numeric(tt_lme[coef_nm, "t-value"])
    p_k         <- as.numeric(tt_lme[coef_nm, "p-value"])
  }
  data.frame(
    subcluster = sname,
    parent_compartment = parent_comp,
    n_shared_donors = nrow(sub_k),
    total_cells_in_subcluster = sum(sub_k$n_cells),
    marginal_expr_log1p_cpm = round(est_marg, 6),
    marginal_ci95_low = round(est_marg - 1.96 * se_marg, 6),
    marginal_ci95_high = round(est_marg + 1.96 * se_marg, 6),
    raw_mean_linear_cpm = round(mean(sub_k$linear_cpm_ano10), 6),
    contrast_vs_basal_keratinocyte = round(diff_vs_ref, 6),
    se_contrast = round(se_diff, 6),
    df_lme = df_k,
    t_value = round(t_k, 6),
    p_raw = p_k
  )
})
df_lme <- do.call(rbind, lme_rows)
df_lme$bh_fdr <- NA_real_
non_ref <- which(!is.na(df_lme$p_raw))
df_lme$bh_fdr[non_ref] <- p.adjust(df_lme$p_raw[non_ref], method = "BH")
df_lme <- df_lme[order(-df_lme$marginal_expr_log1p_cpm), , drop = FALSE]

write.table(df_lme, file.path(study_dir, "output", "tables", "Table_S4B_Subcluster_LME_Hierarchy.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)

# -----------------------------------------------------------------------------
# PART B: Ace 1 — 12-Donor Linear CPM 3-Endmember & 4-Endmember Forward Biopsy Simplex
# -----------------------------------------------------------------------------
em_df <- read.delim(file.path(study_dir, "work", "M5_scrna", "donor12_linear_cpm_endmembers.tsv"), sep = "\t", header = TRUE)
d_hier <- read.delim(file.path(study_dir, "work", "M5_scrna", "donor12_compartment_hierarchy.tsv"), sep = "\t", header = TRUE)
donors <- unique(d_hier$donor_id)
n_don  <- length(donors)

# Empirical donor-specific stromal share within non-epithelial cells (captures natural inter-biopsy stromal/immune variance)
emp_theta <- d_hier$n_stromal_strict / pmax(d_hier$n_stromal_strict + d_hier$n_immune_strict, 1.0)
emp_logit_centered <- qlogis(pmin(pmax(emp_theta, 0.01), 0.99)) - mean(qlogis(pmin(pmax(emp_theta, 0.01), 0.99)))
emp_endo_share <- d_hier$n_endothelial / pmax(d_hier$n_stromal_strict, 1.0)

# Calibration Anchor: GSE63514 pure-LCM SCC (20) vs Normal (24) intrinsic epithelial fold shift (zero free parameters!)
lfc_anchor_ano10 <- as.numeric(s1_sum$gse63514_lcm20_vs_norm24_ovb$tau_unadj) # -2.1163 => normal pure epi has 2^(+2.1163)x higher ANO10
kappa_norm_epi_ano10 <- 2.0^(-lfc_anchor_ano10)

build_endmember_arrays <- function(em_tab, donor_vec, gene_vec) {
  arr <- array(0.0, dim = c(length(donor_vec), length(gene_vec), 5L),
               dimnames = list(donor_vec, gene_vec, c("Epithelial", "Stromal", "Immune", "Endothelial", "Stromal_CAF")))
  for (i in seq_along(donor_vec)) {
    for (g in seq_along(gene_vec)) {
      sub_r <- em_tab[em_tab$donor_id == donor_vec[i] & em_tab$gene_symbol == gene_vec[g], , drop = FALSE]
      if (nrow(sub_r) >= 1L) {
        arr[i, g, "Epithelial"]  <- as.numeric(sub_r$linear_cpm_Epithelial[1])
        arr[i, g, "Stromal"]     <- as.numeric(sub_r$linear_cpm_Stromal[1])
        arr[i, g, "Immune"]      <- as.numeric(sub_r$linear_cpm_Immune[1])
        arr[i, g, "Endothelial"] <- as.numeric(sub_r$linear_cpm_Endothelial[1])
        arr[i, g, "Stromal_CAF"] <- as.numeric(sub_r$linear_cpm_Stromal_CAF[1])
      }
    }
  }
  arr
}

all_genes <- c("ANO10", stromal_genes, immune_genes)
em_arr <- build_endmember_arrays(em_df, donors, all_genes)

# Forward biopsy mixture evaluator on donor index vector `idx_d` (supports bootstrap & LOO directly!)
eval_forward_retention <- function(idx_d, fE_T, theta_S_T, fE_N, theta_S_N, four_endmember = FALSE, endo_boost_norm = 0.0) {
  m <- length(idx_d)
  # Individual biopsy fractions preserve exact target mean (fE, theta_S) while carrying empirical inter-donor logit dispersion
  th_T_vec <- plogis(qlogis(pmin(pmax(theta_S_T, 0.015), 0.985)) + emp_logit_centered[idx_d])
  th_N_vec <- plogis(qlogis(pmin(pmax(theta_S_N, 0.015), 0.985)) + emp_logit_centered[rev(idx_d)])
  # Gentle deterministic purity spread (+-0.025) across donors so even fE=0.96 has non-degenerate purity covariates
  fe_jit <- seq(-0.02, 0.02, length.out = m)
  fET <- pmin(pmax(fE_T + fe_jit, 0.02), 0.985)
  fEN <- pmin(pmax(fE_N - fe_jit, 0.02), 0.985)
  fST <- (1.0 - fET) * th_T_vec
  fIT <- (1.0 - fET) * (1.0 - th_T_vec)
  fSN <- (1.0 - fEN) * th_N_vec
  fIN <- (1.0 - fEN) * (1.0 - th_N_vec)

  Y_mat <- matrix(0.0, nrow = length(all_genes), ncol = 2L * m, dimnames = list(all_genes, NULL))
  for (g_i in seq_along(all_genes)) {
    gnm <- all_genes[g_i]
    kap <- if (gnm == "ANO10") kappa_norm_epi_ano10 else 1.0
    cE <- em_arr[idx_d, gnm, "Epithelial"]
    cI <- em_arr[idx_d, gnm, "Immune"]
    if (!four_endmember) {
      cS <- em_arr[idx_d, gnm, "Stromal"]
      lin_T <- fET * cE + fST * cS + fIT * cI
      lin_N <- fEN * (kap * cE) + fSN * cS + fIN * cI
    } else {
      sh_en_T <- pmin(pmax(emp_endo_share[idx_d], 0.05), 0.95)
      sh_en_N <- pmin(pmax(emp_endo_share[idx_d] + endo_boost_norm, 0.05), 0.95)
      cEnd <- em_arr[idx_d, gnm, "Endothelial"]
      cCaf <- em_arr[idx_d, gnm, "Stromal_CAF"]
      lin_T <- fET * cE + fST * (sh_en_T * cEnd + (1.0 - sh_en_T) * cCaf) + fIT * cI
      lin_N <- fEN * (kap * cE) + fSN * (sh_en_N * cEnd + (1.0 - sh_en_N) * cCaf) + fIN * cI
    }
    Y_mat[g_i, seq_len(m)]       <- log2(pmax(lin_T, 0.0) + 1.0)
    Y_mat[g_i, m + seq_len(m)]   <- log2(pmax(lin_N, 0.0) + 1.0)
  }

  is_case <- c(rep(1L, m), rep(0L, m))
  z_panel <- function(gs) {
    sub_z <- t(scale(t(Y_mat[gs, , drop = FALSE])))
    as.numeric(scale(colMeans(sub_z, na.rm = TRUE)))
  }
  zs <- z_panel(stromal_genes)
  zi <- z_panel(immune_genes)
  y_ano <- as.numeric(Y_mat["ANO10", ])

  tau_u <- unname(coef(lm(y_ano ~ is_case))["is_case"])
  tau_a <- unname(coef(lm(y_ano ~ is_case + zs + zi))["is_case"])
  ret_pct <- 100.0 * (tau_a / tau_u)
  c(tau_unadj = tau_u, tau_adj = tau_a, retention_pct = ret_pct)
}

# 1. Evaluate 2D Barycentric Simplex Grid for Tumor Biopsy Composition (fE_T, fS_T, fI_T)
# symmetric column matches normal composition point-by-point (fE_N = fE_T, theta_S_N = theta_S_T; Fig. 3c coloring);
# companion asymmetric column fixes mucosal punch reference (fE_N = 0.65, theta_S_N = 0.82 => fS_N = 0.287, fI_N = 0.063)
simplex_rows <- list()
step_grid <- seq(0.05, 0.95, by = 0.05)
idx_all <- seq_len(n_don)
row_ct <- 0L
for (fE_v in step_grid) {
  rem <- 1.0 - fE_v
  n_s_steps <- max(1L, round(rem / 0.05))
  for (s_i in 0:n_s_steps) {
    fS_v <- round(rem * (s_i / n_s_steps), 4)
    fI_v <- round(max(0.0, 1.0 - fE_v - fS_v), 4)
    th_T <- if (rem > 1e-6) pmin(pmax(fS_v / rem, 0.02), 0.98) else 0.50
    res_sym  <- eval_forward_retention(idx_all, fE_T = fE_v, theta_S_T = th_T, fE_N = fE_v, theta_S_N = th_T)
    res_muco <- eval_forward_retention(idx_all, fE_T = fE_v, theta_S_T = th_T, fE_N = 0.65, theta_S_N = 0.82)
    # Ternary Cartesian projection (barycentric_x, barycentric_y)
    bx <- 0.5 * (2.0 * fI_v + fS_v)
    by <- (sqrt(3.0) / 2.0) * fS_v
    row_ct <- row_ct + 1L
    simplex_rows[[row_ct]] <- data.frame(
      f_E_tumor = fE_v,
      f_S_tumor = fS_v,
      f_I_tumor = fI_v,
      bary_x = round(bx, 6),
      bary_y = round(by, 6),
      tau_unadj_symmetric = round(res_sym[["tau_unadj"]], 6),
      tau_adj_symmetric   = round(res_sym[["tau_adj"]], 6),
      retention_pct_symmetric = round(res_sym[["retention_pct"]], 4),
      tau_unadj_asymmetric_mucosa = round(res_muco[["tau_unadj"]], 6),
      tau_adj_asymmetric_mucosa   = round(res_muco[["tau_adj"]], 6),
      retention_pct_asymmetric_mucosa = round(res_muco[["retention_pct"]], 4)
    )
  }
}
df_simplex <- do.call(rbind, simplex_rows)
write.table(df_simplex, file.path(study_dir, "work", "M5_scrna", "forward_simplex_2d_grid.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)

# 2. 1D Purity Slice with Donor-Cluster Bootstrap (B = 5000, seed = 20261129L) + 12-Donor LOO + 4-Endmember Sensitivity
# Compare:
#   Regime 1 (Symmetric Capture: fE_N = fE_T, theta_T = theta_N = 0.50)
#   Regime 2 (Asymmetric Whole-Biopsy Capture: Tumor purity fE_T in [0.40, 0.96] with leukocyte-dominated infiltrate theta_S_T = 0.12
#             vs Exocervical Mucosa reference fE_N = 0.55 with vascular/lamina-propria stroma theta_S_N = 0.88)
fE_slice <- seq(0.40, 0.96, by = 0.04)
set.seed(20261129L)

boot_stat_fn <- function(dat_idx, i_boot) {
  d_sel <- dat_idx[i_boot]
  out_v <- numeric(2L * length(fE_slice))
  for (k in seq_along(fE_slice)) {
    fv <- fE_slice[k]
    out_v[k] <- eval_forward_retention(d_sel, fE_T = fv, theta_S_T = 0.50, fE_N = fv, theta_S_N = 0.50)[["retention_pct"]]
    out_v[length(fE_slice) + k] <- eval_forward_retention(d_sel, fE_T = fv, theta_S_T = 0.12, fE_N = 0.55, theta_S_N = 0.88)[["retention_pct"]]
  }
  out_v
}

bt_res <- boot::boot(data = idx_all, statistic = boot_stat_fn, R = 5000L)

slice_rows <- list()
for (k in seq_along(fE_slice)) {
  fv <- fE_slice[k]
  obs_sym  <- bt_res$t0[k]
  ci_sym   <- quantile(bt_res$t[, k], probs = c(0.025, 0.975), na.rm = TRUE)
  obs_asym <- bt_res$t0[length(fE_slice) + k]
  ci_asym  <- quantile(bt_res$t[, length(fE_slice) + k], probs = c(0.025, 0.975), na.rm = TRUE)

  # 12-donor LOO jackknife range
  loo_asym <- vapply(seq_len(n_don), function(drop_j) {
    eval_forward_retention(idx_all[-drop_j], fE_T = fv, theta_S_T = 0.12, fE_N = 0.55, theta_S_N = 0.88)[["retention_pct"]]
  }, numeric(1))

  # 4-endmember sensitivity (separating Endothelial vs Stromal_CAF with +0.25 mucosal vascular enrichment)
  obs_4em <- eval_forward_retention(idx_all, fE_T = fv, theta_S_T = 0.12, fE_N = 0.55, theta_S_N = 0.88,
                                    four_endmember = TRUE, endo_boost_norm = 0.25)[["retention_pct"]]

  slice_rows[[k]] <- data.frame(
    f_E_tumor = fv,
    sym_retention_pct = round(obs_sym, 4),
    sym_boot_ci95_low = round(unname(ci_sym[1]), 4),
    sym_boot_ci95_high = round(unname(ci_sym[2]), 4),
    asym_retention_pct = round(obs_asym, 4),
    asym_boot_ci95_low = round(unname(ci_asym[1]), 4),
    asym_boot_ci95_high = round(unname(ci_asym[2]), 4),
    asym_loo_min_pct = round(min(loo_asym), 4),
    asym_loo_max_pct = round(max(loo_asym), 4),
    asym_4endmember_pct = round(obs_4em, 4)
  )
}
df_slice <- do.call(rbind, slice_rows)
write.table(df_slice, file.path(study_dir, "output", "tables", "Table_S3B_Forward_Simplex_Retention_Slice.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)

# 3. Evaluate Pre-Written Quantitative Self-Consistency Criteria (locked in reforge_analysis_plan.json)
hi_pur <- df_slice[df_slice$f_E_tumor >= 0.88 & df_slice$f_E_tumor <= 0.96, , drop = FALSE]
sym_min <- min(hi_pur$sym_boot_ci95_low)
sym_max <- max(hi_pur$sym_boot_ci95_high)
sym_point_range <- range(hi_pur$sym_retention_pct)
# Criterion 1: distinguish point/CI inclusion inside [95%, 105%] vs strict outer interval coverage of [95%, 105%]
crit1_within_95_105 <- isTRUE(sym_min >= 95.0 && sym_max <= 105.0)
crit1_strict_covers_95_105 <- isTRUE(sym_min <= 95.0 && sym_max >= 105.0)
crit1_pass <- crit1_strict_covers_95_105

# Criterion 2: check full asymmetric whole-biopsy envelope (f_S,T < f_S,N and f_I,T > f_I,N across fE_T in [0.55, 0.85], fE_N in [0.40, 0.75])
env_vals <- numeric(0)
for (fet in seq(0.55, 0.85, by = 0.05)) {
  for (fen in seq(0.40, 0.75, by = 0.05)) {
    for (ths_t in c(0.05, 0.12, 0.20)) {
      for (ths_n in c(0.75, 0.88, 0.95)) {
        f_st <- (1.0 - fet) * ths_t
        f_sn <- (1.0 - fen) * ths_n
        f_it <- (1.0 - fet) * (1.0 - ths_t)
        f_in <- (1.0 - fen) * (1.0 - ths_n)
        if (f_st < f_sn && f_it > f_in) {
          rv <- eval_forward_retention(idx_all, fE_T = fet, theta_S_T = ths_t, fE_N = fen, theta_S_N = ths_n)[["retention_pct"]]
          env_vals <- c(env_vals, rv)
        }
      }
    }
  }
}
target_pct <- 100.0 * inh_ret_target # 43.4%
env_min <- min(env_vals, na.rm = TRUE)
env_max <- max(env_vals, na.rm = TRUE)
crit2_covers_43_4 <- isTRUE(env_min <= target_pct && target_pct <= env_max)

# Also compute background microarray probe floor c0 sensitivity (c0 in {1, 2, 5, 10, 20, 40} CPM) for Fig S1d!
c0_grid <- c(1.0, 2.0, 5.0, 10.0, 20.0, 40.0)
c0_rows <- lapply(c0_grid, function(c0_val) {
  # Evaluate representative whole-biopsy point (fE_T = 0.72, theta_S_T = 0.12 vs fE_N = 0.55, theta_S_N = 0.88)
  m <- n_don
  th_T_vec <- plogis(qlogis(0.12) + emp_logit_centered)
  th_N_vec <- plogis(qlogis(0.88) + rev(emp_logit_centered))
  fe_jit <- seq(-0.02, 0.02, length.out = m)
  fET <- 0.72 + fe_jit; fEN <- 0.55 - fe_jit
  fST <- (1.0 - fET) * th_T_vec; fIT <- (1.0 - fET) * (1.0 - th_T_vec)
  fSN <- (1.0 - fEN) * th_N_vec; fIN <- (1.0 - fEN) * (1.0 - th_N_vec)
  Y_m <- matrix(0.0, nrow = length(all_genes), ncol = 2L * m, dimnames = list(all_genes, NULL))
  for (g_i in seq_along(all_genes)) {
    gnm <- all_genes[g_i]
    kap <- if (gnm == "ANO10") kappa_norm_epi_ano10 else 1.0
    cE <- em_arr[, gnm, "Epithelial"]; cS <- em_arr[, gnm, "Stromal"]; cI <- em_arr[, gnm, "Immune"]
    Y_m[g_i, seq_len(m)]     <- log2(fET * cE + fST * cS + fIT * cI + c0_val)
    Y_m[g_i, m + seq_len(m)] <- log2(fEN * (kap * cE) + fSN * cS + fIN * cI + c0_val)
  }
  isc <- c(rep(1L, m), rep(0L, m))
  zs <- as.numeric(scale(colMeans(t(scale(t(Y_m[stromal_genes, , drop = FALSE]))))))
  zi <- as.numeric(scale(colMeans(t(scale(t(Y_m[immune_genes, , drop = FALSE]))))))
  ya <- as.numeric(Y_m["ANO10", ])
  tu <- unname(coef(lm(ya ~ isc))["isc"])
  ta <- unname(coef(lm(ya ~ isc + zs + zi))["isc"])
  data.frame(
    pseudocount_c0_cpm = c0_val,
    tau_unadj = round(tu, 6),
    tau_adj = round(ta, 6),
    predicted_retention_pct = round(100.0 * (ta / tu), 4)
  )
})
df_c0 <- do.call(rbind, c0_rows)
write.table(df_c0, file.path(study_dir, "work", "M5_scrna", "figs1d_cross_platform_c0_boundary.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)

simplex_lme_summary <- list(
  calibration_anchor = "GSE63514_pure_LCM_20v24",
  kappa_norm_epi_ano10 = kappa_norm_epi_ano10,
  bootstrap_replicates = 5000L,
  bootstrap_seed = 20261129L,
  self_consistency_check = list(
    slice_1d_symmetric_spec = "fE_N = fE_T, theta_S_T = theta_S_N = 0.50",
    slice_1d_asymmetric_mucosa_spec = "theta_S_T = 0.12 vs fE_N = 0.55, theta_S_N = 0.88 (fS_N = 0.396, fI_N = 0.054)",
    grid_2d_symmetric_fig3c_spec = "fE_N = fE_T, theta_S_N = theta_S_T (point-by-point composition-matched normal control used to color Fig. 3c; triangle marker at fE = 0.92, fS = 0.04, fI = 0.04)",
    grid_2d_asymmetric_mucosa_spec = "fE_N = 0.65, theta_S_N = 0.82 (fS_N = 0.287, fI_N = 0.063; companion asymmetric column in forward_simplex_2d_grid.tsv)",
    high_purity_fE_088_096_sym_point_range_pct = round(sym_point_range, 4),
    high_purity_sym_boot_ci_envelope_pct = round(c(sym_min, sym_max), 4),
    criterion_1_point_and_ci_contained_within_95_105 = crit1_within_95_105,
    criterion_1_strict_interval_covers_95_105 = crit1_strict_covers_95_105,
    asymmetric_whole_biopsy_envelope_pct = round(c(env_min, env_max), 4),
    inherited_whole_biopsy_target_pct = target_pct,
    criterion_2_asymmetric_envelope_covers_43_4 = crit2_covers_43_4
  ),
  lme_subcluster_summary = list(
    n_eligible_subclusters = nrow(df_lme),
    reference_subcluster = ref_lvl,
    donor_random_intercept_icc = round(icc_donor, 6),
    top_subcluster = df_lme$subcluster[1],
    top_marginal_expr_log1p_cpm = df_lme$marginal_expr_log1p_cpm[1]
  )
)
writeLines(toJSON(simplex_lme_summary, auto_unbox = TRUE, pretty = TRUE, digits = 8),
           file.path(study_dir, "work", "M5_scrna", "simplex_and_lme_summary.json"))

writeLines(capture.output(sessionInfo()), file.path(study_dir, "output", "logs", "03_stage2_forward_simplex_and_lme.sessionInfo.txt"))
cat(sprintf("SIMPLEX_LME_OK crit1=%s crit2=%s asym_env=[%.1f%%, %.1f%%] lme_top=%s (ICC=%.3f)\n",
            as.character(crit1_pass), as.character(crit2_covers_43_4), env_min, env_max, df_lme$subcluster[1], icc_donor))
