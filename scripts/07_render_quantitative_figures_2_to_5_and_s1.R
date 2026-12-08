#!/usr/bin/env Rscript
# Render 160-mm-native Quantitative Figures (Figs. 2-5 and Supplementary Fig. S1)
# Reads bundled row-level tables from ./source_data/ and writes PDF/SVG/1200-DPI PNG/TIFF to ./output/figures/.

options(stringsAsFactors = FALSE, warn = 1)
Sys.setenv(
  LANG = "en_US.UTF-8", LC_ALL = "en_US.UTF-8",
  OMP_NUM_THREADS = "6", OPENBLAS_NUM_THREADS = "6", MKL_NUM_THREADS = "6"
)
grDevices::pdf.options(useDingbats = FALSE)

suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
  library(grid)
  library(jsonlite)
})

args_all <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args_all, value = TRUE)
repo_root <- if (length(file_arg) > 0L) normalizePath(file.path(dirname(sub("^--file=", "", file_arg[1])), ".."), winslash = "/") else normalizePath(".", winslash = "/")
src_dir  <- file.path(repo_root, "source_data")
fig_dir  <- file.path(repo_root, "output", "figures")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

# 160-mm native journal theme (~8 pt target readability across ticks, axes, legends, and annotations)
theme_fig160 <- function(base_family = "Arial", ink_col = "#2B2D30", border = FALSE) {
  axis_lw <- 0.28
  ggplot2::theme_classic(base_size = 8.2, base_family = base_family) +
    ggplot2::theme(
      line = ggplot2::element_line(colour = ink_col, linewidth = axis_lw),
      axis.line = if (border) ggplot2::element_blank() else ggplot2::element_line(colour = ink_col, linewidth = axis_lw),
      panel.border = if (border) ggplot2::element_rect(colour = ink_col, fill = NA, linewidth = axis_lw) else ggplot2::element_blank(),
      axis.ticks = ggplot2::element_line(colour = ink_col, linewidth = axis_lw),
      axis.ticks.length = grid::unit(2.0, "pt"),
      axis.title = ggplot2::element_text(size = 8.2, colour = ink_col, face = "plain"),
      axis.text  = ggplot2::element_text(size = 7.6, colour = ink_col, face = "plain"),
      plot.title = ggplot2::element_text(size = 8.8, colour = ink_col, face = "bold", hjust = 0, margin = ggplot2::margin(b = 2.5, unit = "pt")),
      plot.subtitle = ggplot2::element_text(size = 7.5, colour = "#4A525A", face = "plain", hjust = 0, margin = ggplot2::margin(b = 2.5, unit = "pt")),
      plot.tag = ggplot2::element_text(size = 10.5, colour = ink_col, face = "bold"),
      plot.tag.position = c(0.01, 0.99),
      legend.background = ggplot2::element_blank(),
      legend.key = ggplot2::element_blank(),
      legend.box.background = ggplot2::element_blank(),
      legend.title = ggplot2::element_text(size = 7.6, colour = ink_col, face = "bold"),
      legend.text  = ggplot2::element_text(size = 7.5, colour = ink_col, face = "plain"),
      legend.key.size = grid::unit(3.0, "mm"),
      strip.background = ggplot2::element_rect(fill = "#F4EFEA", colour = NA),
      strip.text = ggplot2::element_text(size = 7.8, colour = ink_col, face = "bold", margin = ggplot2::margin(2.0, 3.5, 2.0, 3.5, unit = "pt")),
      panel.background = ggplot2::element_rect(fill = "white", colour = NA),
      plot.background  = ggplot2::element_rect(fill = "white", colour = NA),
      plot.margin = ggplot2::margin(2.2, 2.5, 2.2, 2.2, unit = "mm")
    )
}

save_fig_4fmt <- function(plot_obj, stem_name, width_mm = 160.0, height_mm = 148.0, dpi = 1200L) {
  out_stem <- file.path(fig_dir, stem_name)
  w_in <- width_mm / 25.4
  h_in <- height_mm / 25.4
  px_w <- as.integer(ceiling(w_in * dpi))
  px_h <- as.integer(ceiling(h_in * dpi))

  grDevices::cairo_pdf(paste0(out_stem, ".pdf"), width = w_in, height = h_in, family = "Arial")
  print(plot_obj)
  grDevices::dev.off()

  grDevices::svg(paste0(out_stem, ".svg"), width = w_in, height = h_in, family = "Arial")
  print(plot_obj)
  grDevices::dev.off()

  grDevices::png(paste0(out_stem, ".png"), width = px_w, height = px_h, units = "px", res = dpi, type = "cairo-png")
  print(plot_obj)
  grDevices::dev.off()

  # Export LZW TIFF at full dpi (1200 DPI for line art per Springer guidelines; LZW keeps file size compact)
  grDevices::tiff(paste0(out_stem, ".tiff"), width = px_w, height = px_h, units = "px", res = dpi, type = "cairo", compression = "lzw")
  print(plot_obj)
  grDevices::dev.off()
  cat(sprintf("Rendered %s.{pdf,svg,png,tiff} (%.1fx%.1f mm, PNG %d DPI)\n", stem_name, width_mm, height_mm, dpi))
}

# =============================================================================
# 1. FIG 2: Cross-Sectional LCM Specimen Groups, Contrasts, & ANO1-10 Matrix
# =============================================================================
cat("[1/5] Rendering Fig. 2...\n")
df63   <- read.delim(file.path(src_dir, "gse63514_per_specimen_ano10.tsv"), sep = "\t", header = TRUE)
df_g63 <- read.delim(file.path(src_dir, "gse63514_limma_and_posthoc_contrasts.tsv"), sep = "\t", header = TRUE)
df_ovb <- read.delim(file.path(src_dir, "ovb_unified_8plus6_vs_8plus7_with_boot6000.tsv"), sep = "\t", header = TRUE)
df_fam <- read.delim(file.path(src_dir, "ano_family_specificity_with_bh.tsv"), sep = "\t", header = TRUE)

lcm_keep <- c("Normal_LCM", "CIN1_LCM", "CIN2_LCM", "CIN3_LCM", "SCC_LCM")
dfa <- df63[df63$stratum %in% lcm_keep, , drop = FALSE]
stg_lbl <- c(Normal_LCM = "Normal\n(24)", CIN1_LCM = "CIN1\n(14)", CIN2_LCM = "CIN2\n(22)", CIN3_LCM = "CIN3\n(40)", SCC_LCM = "SCC\n(20)")
dfa$stage_f <- factor(stg_lbl[dfa$stratum], levels = unname(stg_lbl))
pal_5 <- c("Normal\n(24)" = "#4C6C9A", "CIN1\n(14)" = "#6BA7B7", "CIN2\n(22)" = "#A7C4A3", "CIN3\n(40)" = "#E6C78B", "SCC\n(20)" = "#C45B72")

p2a <- ggplot(dfa, aes(x = stage_f, y = ano10_log2_expr, fill = stage_f, colour = stage_f)) +
  geom_violin(alpha = 0.26, width = 0.72, trim = FALSE, linewidth = 0.30) +
  geom_boxplot(width = 0.18, outlier.shape = NA, alpha = 0.56, colour = "#2B2D30", linewidth = 0.28) +
  geom_point(position = position_jitter(width = 0.11, height = 0, seed = 20261129L), size = 0.85, alpha = 0.80) +
  scale_fill_manual(values = pal_5, guide = "none") +
  scale_colour_manual(values = pal_5, guide = "none") +
  labs(
    title = "LCM specimen groups (n = 120)",
    subtitle = expression("SCC \u2212 CIN3: \u22121.44 " * log[2] * ", Holm " * italic("P") * " = 4.70 \u00d7 " * 10^"\u22129" * "*"),
    x = NULL,
    y = expression(italic("ANO10") ~ log[2] ~ "GC-RMA")
  ) +
  theme_fig160()

dfb <- df63[df63$stratum %in% c("CIN1_LCM", "CIN2_LCM", "CIN3_LCM"), , drop = FALSE]
dfb$grade_num <- match(dfb$stratum, c("CIN1_LCM", "CIN2_LCM", "CIN3_LCM"))
fit_cin <- lm(ano10_log2_expr ~ grade_num, data = dfb)
grid_b <- data.frame(grade_num = seq(1.0, 3.0, length.out = 60L))
pr_b <- as.data.frame(predict(fit_cin, newdata = grid_b, interval = "confidence"))
grid_b$fit <- pr_b$fit; grid_b$lwr <- pr_b$lwr; grid_b$upr <- pr_b$upr
grp_b <- do.call(rbind, lapply(1:3, function(g) {
  yg <- dfb$ano10_log2_expr[dfb$grade_num == g]
  m <- mean(yg); se <- sd(yg) / sqrt(length(yg)); tc <- qt(0.975, df = length(yg) - 1L)
  data.frame(grade_num = g, mean_y = m, lo = m - tc * se, hi = m + tc * se)
}))
dfb$x_jit <- dfb$grade_num + ((seq_len(nrow(dfb)) %% 9L) - 4L) * 0.024

p2b <- ggplot() +
  geom_ribbon(data = grid_b, aes(x = grade_num, ymin = lwr, ymax = upr), fill = "#6BA7B7", alpha = 0.22) +
  geom_point(data = dfb, aes(x = x_jit, y = ano10_log2_expr), colour = "#7D9BC1", size = 0.95, alpha = 0.68) +
  geom_line(data = grid_b, aes(x = grade_num, y = fit), colour = "#4C6C9A", linewidth = 0.68) +
  geom_pointrange(data = grp_b, aes(x = grade_num, y = mean_y, ymin = lo, ymax = hi), colour = "#2B2D30", size = 0.28, linewidth = 0.42) +
  scale_x_continuous(breaks = 1:3, labels = c("CIN1 (14)", "CIN2 (22)", "CIN3 (40)"), limits = c(0.75, 3.25)) +
  labs(
    title = "Pre-invasive CIN1\u20133 slope (n = 76)",
    subtitle = expression("Slope = \u22120.18/grade, Holm " * italic("P") * " = 0.190*"),
    x = "Cross-sectional LCM CIN grade",
    y = expression(italic("ANO10") ~ log[2] ~ "GC-RMA")
  ) +
  theme_fig160()

r_h2  <- df_g63[df_g63$contrast_id == "H2_SCC_LCM_minus_CIN3_LCM", ]
r_c3n <- df_g63[df_g63$contrast_id == "CIN3_LCM_minus_Normal_LCM", ]
r_sn  <- df_g63[df_g63$contrast_id == "SCC_LCM_minus_Normal_LCM", ]
r_97  <- df_ovb[df_ovb$cohort_subset == "GSE9750_Microdissected_32v21" & df_ovb$marker_panel == "Unified_8plus6_Common14", ]

dfc2 <- data.frame(
  lbl = factor(
    c("GSE63514\nSCC \u2212 CIN3", "GSE63514\nCIN3 \u2212 Normal", "GSE63514\nSCC \u2212 Normal", "GSE9750\nSCC \u2212 Normal"),
    levels = rev(c("GSE63514\nSCC \u2212 CIN3", "GSE63514\nCIN3 \u2212 Normal", "GSE63514\nSCC \u2212 Normal", "GSE9750\nSCC \u2212 Normal"))
  ),
  est = c(r_h2$estimate, r_c3n$estimate, r_sn$estimate, r_97$tau_unadj_raw),
  lo  = c(r_h2$ci95_low, r_c3n$ci95_low, r_sn$ci95_low, r_97$tau_unadj_ci95_low),
  hi  = c(r_h2$ci95_high, r_c3n$ci95_high, r_sn$ci95_high, r_97$tau_unadj_ci95_high),
  role = c("Primary H2", "Secondary", "Secondary", "Secondary")
)
dfc2$txt <- sprintf("%.2f", dfc2$est)

p2c <- ggplot(dfc2, aes(x = est, y = lbl, colour = role)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "#8C949E", linewidth = 0.32) +
  geom_linerange(aes(xmin = lo, xmax = hi), linewidth = 0.68) +
  geom_point(size = 2.2) +
  geom_text(aes(x = hi + 0.08, label = txt), hjust = 0, size = 2.65, colour = "#2B2D30") +
  scale_colour_manual(values = c("Primary H2" = "#C45B72", "Secondary" = "#4C6C9A"), guide = "none") +
  scale_x_continuous(limits = c(-2.80, 0.55)) +
  labs(
    title = "Microdissected group differences",
    subtitle = "Minuend \u2212 subtrahend (specimen-level 95% CI*)",
    x = expression("Mean difference (" * log[2] * " units)"),
    y = NULL
  ) +
  theme_fig160()

dfd2 <- df63[df63$stratum %in% c("SCC_LCM", "SCC_WholeSection"), , drop = FALSE]
dfd2$mode_f <- factor(
  ifelse(dfd2$stratum == "SCC_LCM", "LCM SCC\n(n = 20)", ">80% tumour\nwhole-sect. (n = 8)"),
  levels = c("LCM SCC\n(n = 20)", ">80% tumour\nwhole-sect. (n = 8)")
)
p2d <- ggplot(dfd2, aes(x = mode_f, y = ano10_log2_expr, fill = mode_f, colour = mode_f)) +
  geom_violin(alpha = 0.25, width = 0.54, trim = FALSE, linewidth = 0.30) +
  geom_boxplot(width = 0.15, outlier.shape = NA, alpha = 0.55, colour = "#2B2D30", linewidth = 0.28) +
  geom_point(position = position_jitter(width = 0.09, height = 0, seed = 20261129L), size = 1.25, alpha = 0.85) +
  scale_fill_manual(values = c("LCM SCC\n(n = 20)" = "#C45B72", ">80% tumour\nwhole-sect. (n = 8)" = "#D88C9A"), guide = "none") +
  scale_colour_manual(values = c("LCM SCC\n(n = 20)" = "#C45B72", ">80% tumour\nwhole-sect. (n = 8)" = "#D88C9A"), guide = "none") +
  labs(
    title = "Pre-selected high-purity SCC strata",
    subtitle = expression("Pooled-SD " * italic("d") * " = +0.04; Welch " * italic("P") * " = 0.936"),
    x = NULL,
    y = expression(italic("ANO10") ~ log[2] ~ "GC-RMA")
  ) +
  theme_fig160()

# Panel 2e: ANO1-ANO10 matrix with explicit diagonal slash + "N/M" for 6 unmeasured GPL96 genes + "*" for nominal P < 0.05!
mat_long <- rbind(
  data.frame(gene = df_fam$gene_symbol, metric = "GSE63514 CIN1\u20133",     val = df_fam$gse63514_cin_slope,              pval = df_fam$gse63514_cin_slope_p_nominal),
  data.frame(gene = df_fam$gene_symbol, metric = "GSE63514 SCC \u2212 CIN3",   val = df_fam$gse63514_lcm_scc_vs_cin3_log2fc, pval = df_fam$gse63514_lcm_scc_vs_cin3_p_nominal),
  data.frame(gene = df_fam$gene_symbol, metric = "GSE63514 SCC \u2212 Normal", val = df_fam$gse63514_lcm_scc_vs_norm_log2fc, pval = df_fam$gse63514_lcm_scc_vs_norm_p_nominal),
  data.frame(gene = df_fam$gene_symbol, metric = "GSE9750 SCC \u2212 Normal",  val = df_fam$gse9750_lcm_scc_vs_norm_log2fc,  pval = df_fam$gse9750_lcm_scc_vs_norm_p_nominal)
)
mat_long$gene_f <- factor(mat_long$gene, levels = paste0("ANO", 1:10))
lv_m <- rev(c("GSE63514 CIN1\u20133", "GSE63514 SCC \u2212 CIN3", "GSE63514 SCC \u2212 Normal", "GSE9750 SCC \u2212 Normal"))
mat_long$metric_f <- factor(mat_long$metric, levels = lv_m)
mat_long$x_num <- as.numeric(mat_long$gene_f)
mat_long$y_num <- as.numeric(mat_long$metric_f)
mat_long$bin_cat <- ifelse(is.na(mat_long$val), "Not on GPL96",
                    ifelse(mat_long$val <= -1.0, "\u2264 \u22121.0",
                    ifelse(mat_long$val <= -0.3, "\u22121.0 to \u22120.3",
                    ifelse(mat_long$val < 0.3, "\u22120.3 to +0.3", "\u2265 +0.3"))))
mat_long$bin_f <- factor(mat_long$bin_cat, levels = c("\u2264 \u22121.0", "\u22121.0 to \u22120.3", "\u22120.3 to +0.3", "\u2265 +0.3", "Not on GPL96"))
base_num_2e <- sub("^-0\\.00$", "0.00", sprintf("%.2f", mat_long$val))
sig_star_2e <- ifelse(!is.na(mat_long$pval) & mat_long$pval < 0.05, "*", "")
mat_long$val_txt <- ifelse(is.na(mat_long$val), "N/M", paste0(base_num_2e, sig_star_2e))
mat_long$txt_col <- ifelse(is.na(mat_long$val), "#5E646C", ifelse(mat_long$val <= -1.0, "white", "#2B2D30"))
nm_sub <- mat_long[is.na(mat_long$val), , drop = FALSE]

p2e <- ggplot(mat_long, aes(x = gene_f, y = metric_f)) +
  geom_tile(aes(fill = bin_f), width = 0.78, height = 0.68, colour = "#2B2D30", linewidth = 0.22) +
  geom_segment(data = nm_sub, aes(x = x_num - 0.39, xend = x_num + 0.39, y = y_num - 0.34, yend = y_num + 0.34),
               inherit.aes = FALSE, colour = "#B0B7C0", linewidth = 0.28) +
  geom_text(aes(label = val_txt, colour = txt_col), size = 2.48) +
  scale_colour_identity() +
  scale_fill_manual(
    values = c("\u2264 \u22121.0" = "#345E78", "\u22121.0 to \u22120.3" = "#9BC4D1",
               "\u22120.3 to +0.3" = "#FAF8F6", "\u2265 +0.3" = "#E8B4BE", "Not on GPL96" = "#EAECEF"),
    name = NULL
  ) +
  labs(
    title = "ANO1\u2013ANO10 paralog profile (*nominal P < 0.05; N/M: not on GPL96)",
    x = NULL, y = NULL
  ) +
  theme_fig160() +
  theme(legend.position = "top", legend.key.size = grid::unit(2.6, "mm"),
        legend.margin = margin(0, 0, 1, 0, unit = "pt"),
        axis.text.x = ggplot2::element_text(face = "italic")) +
  guides(fill = guide_legend(nrow = 1L))

fig2 <- patchwork::wrap_plots(
  patchwork::free(p2a, type = "label", side = "l"),
  patchwork::free(p2b, type = "label", side = "l"),
  patchwork::free(p2c, type = "label", side = "l"),
  patchwork::free(p2d, type = "label", side = "l"),
  patchwork::free(p2e, type = "label", side = "l"),
  design = "AB\nCD\nEE", heights = c(1.0, 0.96, 0.78)
) + patchwork::plot_annotation(tag_levels = "a")
save_fig_4fmt(fig2, "Fig2_LCM_Progression_and_Dissection_Strata", width_mm = 160.0, height_mm = 168.0, dpi = 1200L)

# =============================================================================
# 2. FIG 3: Unified 8+6 OVB Forest & Order-Invariant 3-Endmember Mixture Bridge
# =============================================================================
cat("[2/5] Rendering Fig. 3 (Unified 8+6 + Order-Invariant Quadrature)...\n")
df_grid_oi  <- read.delim(file.path(src_dir, "simplex_order_invariant_8plus6_209grid.tsv"), sep = "\t", header = TRUE)
df_slice_oi <- read.delim(file.path(src_dir, "simplex_order_invariant_8plus6_15slice_boot5000.tsv"), sep = "\t", header = TRUE)

u63_20 <- df_ovb[df_ovb$cohort_subset == "GSE63514_PureLCM_20v24" & df_ovb$marker_panel == "Unified_8plus6_Common14", ]
u63_28 <- df_ovb[df_ovb$cohort_subset == "GSE63514_AllSCC_28v24_Overlapping" & df_ovb$marker_panel == "Unified_8plus6_Common14", ]
u97_53 <- df_ovb[df_ovb$cohort_subset == "GSE9750_Microdissected_32v21" & df_ovb$marker_panel == "Unified_8plus6_Common14", ]
u_inh  <- df_ovb[grepl("^GSE52903_WholeBiopsy_51v17", df_ovb$cohort_subset), ]

coh_lvls <- c(
  "GSE52903 whole biopsy\n(51 vs 17; summary)",
  "GSE9750 microdissected\n(32 vs 21)",
  "GSE63514 all SCC\n(28 vs 24; 44 shared)",
  "GSE63514 pure LCM\n(20 vs 24)"
)
dfa3 <- rbind(
  data.frame(cohort = coh_lvls[4], model = "Unadjusted",      d = u63_20$d_unadj, lo = u63_20$d_unadj_cond_ci95_low, hi = u63_20$d_unadj_cond_ci95_high, y_off = 0.14),
  data.frame(cohort = coh_lvls[4], model = "8+6 marker-adjusted", d = u63_20$d_adj,   lo = u63_20$d_adj_cond_ci95_low,   hi = u63_20$d_adj_cond_ci95_high,   y_off = -0.14),
  data.frame(cohort = coh_lvls[3], model = "Unadjusted",      d = u63_28$d_unadj, lo = u63_28$d_unadj_cond_ci95_low, hi = u63_28$d_unadj_cond_ci95_high, y_off = 0.14),
  data.frame(cohort = coh_lvls[3], model = "8+6 marker-adjusted", d = u63_28$d_adj,   lo = u63_28$d_adj_cond_ci95_low,   hi = u63_28$d_adj_cond_ci95_high,   y_off = -0.14),
  data.frame(cohort = coh_lvls[2], model = "Unadjusted",      d = u97_53$d_unadj, lo = u97_53$d_unadj_cond_ci95_low, hi = u97_53$d_unadj_cond_ci95_high, y_off = 0.14),
  data.frame(cohort = coh_lvls[2], model = "8+6 marker-adjusted", d = u97_53$d_adj,   lo = u97_53$d_adj_cond_ci95_low,   hi = u97_53$d_adj_cond_ci95_high,   y_off = -0.14),
  # GSE52903 unadjusted d has no sample-level CI in pre-computed discovery-stage summary
  data.frame(cohort = coh_lvls[1], model = "Unadjusted",      d = u_inh$d_unadj,  lo = NA_real_,                     hi = NA_real_,                      y_off = 0.14),
  data.frame(cohort = coh_lvls[1], model = "8+6 marker-adjusted", d = u_inh$d_adj,    lo = u_inh$d_adj_cond_ci95_low,    hi = u_inh$d_adj_cond_ci95_high,    y_off = -0.14)
)
dfa3$cohort_f <- factor(dfa3$cohort, levels = coh_lvls)
dfa3$y_pos <- as.numeric(dfa3$cohort_f) + dfa3$y_off

p3a <- ggplot(dfa3, aes(x = d, y = y_pos, colour = model, shape = model)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "#8C949E", linewidth = 0.32) +
  geom_hline(yintercept = 1.5, linetype = "dotted", colour = "#B0B7C0", linewidth = 0.30) +
  geom_linerange(data = dfa3[!is.na(dfa3$lo), ], aes(xmin = lo, xmax = hi), linewidth = 0.65) +
  geom_point(size = 2.1) +
  scale_y_continuous(breaks = 1:4, labels = coh_lvls, limits = c(0.55, 4.45)) +
  scale_colour_manual(values = c("Unadjusted" = "#4C6C9A", "8+6 marker-adjusted" = "#C45B72"), name = NULL) +
  scale_shape_manual(values = c("Unadjusted" = 16, "8+6 marker-adjusted" = 17), name = NULL) +
  labs(
    title = "Standardized SCC \u2212 control effects",
    subtitle = "3-cohort I\u00b2 = 96.4% (excl. overlapping 28v24)",
    x = "Cohen's d (conditional 95% CI)",
    y = NULL
  ) +
  theme_fig160() +
  theme(legend.position = "top", legend.margin = margin(0, 0, 1, 0, unit = "pt"))

dfb3 <- rbind(
  data.frame(grp = "GSE63514\nLCM", comp = "Net \u0394d", val = u63_20$ovb_total_unadj_minus_adj_d),
  data.frame(grp = "GSE63514\nLCM", comp = "Stromal",    val = u63_20$ovb_stromal_d),
  data.frame(grp = "GSE63514\nLCM", comp = "Leukocyte",  val = u63_20$ovb_leukocyte_d),
  data.frame(grp = "GSE9750\nmicrodiss.", comp = "Net \u0394d", val = u97_53$ovb_total_unadj_minus_adj_d),
  data.frame(grp = "GSE9750\nmicrodiss.", comp = "Stromal",    val = u97_53$ovb_stromal_d),
  data.frame(grp = "GSE9750\nmicrodiss.", comp = "Leukocyte",  val = u97_53$ovb_leukocyte_d),
  data.frame(grp = "GSE52903\nwhole",     comp = "Net \u0394d", val = u_inh$ovb_total_unadj_minus_adj_d)
)
dfb3$grp_f  <- factor(dfb3$grp, levels = c("GSE63514\nLCM", "GSE9750\nmicrodiss.", "GSE52903\nwhole"))
dfb3$comp_f <- factor(dfb3$comp, levels = c("Net \u0394d", "Stromal", "Leukocyte"))

p3b <- ggplot(dfb3, aes(x = grp_f, y = val, fill = comp_f)) +
  geom_hline(yintercept = 0, colour = "#2B2D30", linewidth = 0.30) +
  geom_col(position = position_dodge2(width = 0.72, preserve = "single"), width = 0.64, colour = "#2B2D30", linewidth = 0.22) +
  annotate("text", x = 3.0, y = 0.12, label = "Sub-terms\nnot in summary", size = 2.45, colour = "#5E646C", hjust = 0.5, vjust = 0.0, fontface = "italic") +
  scale_fill_manual(values = c("Net \u0394d" = "#6BA7B7", "Stromal" = "#A7C4A3", "Leukocyte" = "#B9A7D6"), name = NULL) +
  scale_y_continuous(limits = c(-0.82, 0.48)) +
  labs(
    title = "OVB shift (unadjusted \u2212 adjusted d)",
    subtitle = "Unified 8+6 panel; GSE52903 \u0394d = \u22120.69",
    x = NULL,
    y = "Shift in Cohen's d (\u0394d)"
  ) +
  theme_fig160() +
  theme(legend.position = "top", legend.margin = margin(0, 0, 1, 0, unit = "pt"))

# Panel 3c: Order-invariant unified 8+6 dual ternary phase surfaces
h_tri <- sqrt(3.0) / 2.0
interp_smooth_tri <- function(df_pts, val_col, grid_nx = 135L, sigma = 0.054) {
  xs <- seq(0.0, 1.0, length.out = grid_nx)
  ys <- seq(0.0, h_tri, length.out = round(grid_nx * h_tri))
  grd <- expand.grid(bx = xs, by = ys)
  grd$fS <- grd$by / h_tri
  grd$fI <- grd$bx - 0.5 * grd$fS
  grd$fE <- 1.0 - grd$fS - grd$fI
  inside <- (grd$fE >= -1e-4) & (grd$fS >= -1e-4) & (grd$fI >= -1e-4)
  px <- df_pts$bary_x; py <- df_pts$bary_y; pv <- as.numeric(df_pts[[val_col]])
  inv2s2 <- 1.0 / (2.0 * sigma * sigma)
  z_out <- rep(NA_real_, nrow(grd))
  for (i in which(inside)) {
    d2 <- (px - grd$bx[i])^2 + (py - grd$by[i])^2
    w  <- exp(-d2 * inv2s2)
    z_out[i] <- sum(w * pv) / sum(w)
  }
  grd$ret <- z_out
  grd
}

g_pre  <- interp_smooth_tri(df_grid_oi, "retention_pct_asymmetric_mucosa_8plus6")
g_post <- interp_smooth_tri(df_grid_oi, "retention_pct_posthoc_trimmed_8plus6")
g_both <- rbind(
  data.frame(bx = g_pre$bx,        by = g_pre$by,  ret = g_pre$ret,  panel = "Pre"),
  data.frame(bx = g_post$bx + 1.2, by = g_post$by, ret = g_post$ret, panel = "Post")
)
tri_both <- rbind(
  data.frame(bx = c(0.0, 1.0, 0.5, 0.0),     by = c(0.0, 0.0, h_tri, 0.0), grp = "L"),
  data.frame(bx = c(1.2, 2.2, 1.7, 1.2),     by = c(0.0, 0.0, h_tri, 0.0), grp = "R")
)
anc_bx <- 0.5 * (2.0 * 0.04 + 0.04); anc_by <- h_tri * 0.04
brks_c <- c(0, 43.4, 70, 95, 105, 130, 300)
lbls_c <- c("\u226443.4%", "43.4\u201370%", "70\u201395%", "95\u2013105%", "105\u2013130%", ">130%")
cols_c <- c("#C45B72", "#DF9AA7", "#F2D5DB", "#FAF8F6", "#A9C6DC", "#4C6C9A")

p3c <- ggplot(g_both, aes(x = bx, y = by, z = ret)) +
  geom_contour_filled(data = g_both[g_both$panel == "Pre", ],  breaks = brks_c, na.rm = TRUE) +
  geom_contour_filled(data = g_both[g_both$panel == "Post", ], breaks = brks_c, na.rm = TRUE) +
  geom_contour(data = g_both[g_both$panel == "Pre", ],  breaks = 100.0, colour = "#2B2D30", linetype = "dashed", linewidth = 0.48, na.rm = TRUE) +
  geom_contour(data = g_both[g_both$panel == "Post", ], breaks = 100.0, colour = "#2B2D30", linetype = "dashed", linewidth = 0.48, na.rm = TRUE) +
  geom_contour(data = g_both[g_both$panel == "Post", ], breaks = 43.4,  colour = "#8F1D3A", linewidth = 0.78, na.rm = TRUE) +
  geom_path(data = tri_both, aes(x = bx, y = by, group = grp), inherit.aes = FALSE, colour = "#2B2D30", linewidth = 0.48) +
  annotate("point", x = c(anc_bx, anc_bx + 1.2), y = c(anc_by, anc_by), shape = 24, size = 2.0, fill = "#C45B72", colour = "#2B2D30") +
  annotate("text", x = 0.50, y = h_tri + 0.17, label = "Baseline mucosa\n(52.5\u2013199.8%)", hjust = 0.5, vjust = 0.0, size = 2.45, fontface = "bold", colour = "#4C6C9A") +
  annotate("text", x = 1.70, y = h_tri + 0.17, label = "Post-hoc trimmed\n(20.3\u2013141.9%)", hjust = 0.5, vjust = 0.0, size = 2.45, fontface = "bold", colour = "#8F1D3A") +
  annotate("text", x = c(0.50, 1.70), y = c(h_tri + 0.03, h_tri + 0.03), label = "Stroma", hjust = 0.5, vjust = 0.0, size = 2.35, colour = "#2B2D30") +
  annotate("text", x = c(0.00, 1.20), y = c(-0.07, -0.07), label = "Epi", hjust = 0.1, vjust = 1.0, size = 2.35, colour = "#2B2D30") +
  annotate("text", x = c(1.00, 2.20), y = c(-0.07, -0.07), label = "Imm", hjust = 0.9, vjust = 1.0, size = 2.35, colour = "#2B2D30") +
  scale_fill_manual(values = cols_c, labels = lbls_c, name = NULL, drop = FALSE) +
  guides(fill = guide_legend(nrow = 2L, keywidth = grid::unit(2.6, "mm"), keyheight = grid::unit(2.4, "mm"))) +
  scale_x_continuous(limits = c(-0.08, 2.28), breaks = NULL) +
  scale_y_continuous(limits = c(-0.22, h_tri + 0.44), breaks = NULL) +
  labs(
    title = "3-endmember mixture surfaces",
    subtitle = "Triangle: illustrative 92/4/4 RNA ref.",
    x = "Assumed tumour RNA weights (Epi / Stroma / Imm)",
    y = NULL
  ) +
  theme_fig160() +
  theme(axis.line = ggplot2::element_blank(), axis.ticks = ggplot2::element_blank(),
        legend.position = "top", legend.margin = margin(0, 0, 1, 0, unit = "pt"))

# Panel 3d: Order-invariant 1D slice — observed cohort retentions plotted as HORIZONTAL REFERENCE LINES ONLY (no fake x=90/94%!)
p3d <- ggplot(df_slice_oi, aes(x = 100 * f_E_tumor)) +
  geom_hline(yintercept = 107.73, linetype = "dotted", colour = "#345E78", linewidth = 0.42) +
  geom_hline(yintercept = 98.55,  linetype = "dotdash", colour = "#4C6C9A", linewidth = 0.42) +
  geom_hline(yintercept = 43.40,  linetype = "dashed", colour = "#C45B72", linewidth = 0.52) +
  geom_ribbon(aes(ymin = asym_mucosa_boot_ci95_low, ymax = asym_mucosa_boot_ci95_high), fill = "#6BA7B7", alpha = 0.22) +
  geom_ribbon(aes(ymin = posthoc_trimmed_theta98_boot_ci95_low, ymax = posthoc_trimmed_theta98_boot_ci95_high), fill = "#D88C9A", alpha = 0.20) +
  geom_line(aes(y = sym_retention_pct, colour = "Symmetric (100%)"), linewidth = 0.62) +
  geom_line(aes(y = asym_mucosa_retention_pct, colour = "Baseline mucosa"), linewidth = 0.72) +
  geom_line(aes(y = posthoc_trimmed_theta98_retention_pct, colour = "Trimmed (\u03b8S=0.98)"), linewidth = 0.68) +
  annotate("text", x = 41, y = 232, label = "Obs. LCM: 107.7% & 98.5%", hjust = 0, size = 2.40, colour = "#345E78") +
  annotate("text", x = 67, y = 24,  label = "Obs. GSE52903: 43.4%", hjust = 0, size = 2.45, fontface = "bold", colour = "#C45B72") +
  scale_colour_manual(values = c("Symmetric (100%)" = "#4C6C9A", "Baseline mucosa" = "#3D6B6F", "Trimmed (\u03b8S=0.98)" = "#C45B72"), name = NULL) +
  coord_cartesian(ylim = c(-20, 250)) +
  labs(
    title = "Simulated retention vs RNA weight",
    subtitle = "Horizontal lines: observed cohort ratios",
    x = "Assumed tumour epithelial RNA weight (%)",
    y = "Simulated retention (%)"
  ) +
  theme_fig160() +
  theme(legend.position = "top", legend.margin = margin(0, 0, 1, 0, unit = "pt")) +
  guides(colour = guide_legend(nrow = 2L))

fig3 <- patchwork::wrap_plots(
  patchwork::free(p3a, type = "label", side = "l"),
  patchwork::free(p3b, type = "label", side = "l"),
  patchwork::free(p3c, type = "label", side = "l"),
  patchwork::free(p3d, type = "label", side = "l"),
  ncol = 2L
) + patchwork::plot_annotation(tag_levels = "a")
save_fig_4fmt(fig3, "Fig3_Biopsy_Deconfounding_and_Ternary_Bridge", width_mm = 160.0, height_mm = 158.0, dpi = 1200L)

# =============================================================================
# 3. FIG 4: 12-Donor scRNA Hierarchy & Equal-Aspect Visium Maps + All-9-Bin Shuffle
# =============================================================================
cat("[3/5] Rendering Fig. 4 (dedicated 0 tier, 1:1 physical um scale bar, all-9-bin shuffle)...\n")
df_don  <- read.delim(file.path(src_dir, "gse279998_12donor_compartment_hierarchy.tsv"), sep = "\t", header = TRUE)
df_lme_all <- read.delim(file.path(src_dir, "scrna_10subcluster_lme_covariate_sensitivity_summary.tsv"), sep = "\t", header = TRUE)
df_lme  <- df_lme_all[df_lme_all$model_spec == "Primary_Both_Depth_and_Complexity", , drop = FALSE]
df_vis  <- read.delim(file.path(src_dir, "visium_3389_spots_full_coordinates_and_scores.tsv"), sep = "\t", header = TRUE)
df_bins <- read.delim(file.path(src_dir, "visium_9bins_all_vs_epithelial_and_permutation_bounds.tsv"), sep = "\t", header = TRUE)

dfa4 <- rbind(
  data.frame(donor = df_don$donor_id, comp = "Endothelial",  val = df_don$mean_log1p_cp10k_endothelial),
  data.frame(donor = df_don$donor_id, comp = "CAF/pericyte", val = df_don$mean_log1p_cp10k_caf),
  data.frame(donor = df_don$donor_id, comp = "Epithelial",   val = df_don$mean_log1p_cp10k_epi),
  data.frame(donor = df_don$donor_id, comp = "Immune",       val = df_don$mean_log1p_cp10k_immune)
)
dfa4$comp_f <- factor(dfa4$comp, levels = c("Endothelial", "CAF/pericyte", "Epithelial", "Immune"))
pal_4a <- c("Endothelial" = "#E6C78B", "CAF/pericyte" = "#A7C4A3", "Epithelial" = "#D88C9A", "Immune" = "#B9A7D6")

p4a <- ggplot(dfa4, aes(x = comp_f, y = val)) +
  geom_line(aes(group = donor), colour = "#CBD0D6", linewidth = 0.28, alpha = 0.80) +
  geom_boxplot(aes(fill = comp_f), width = 0.34, outlier.shape = NA, alpha = 0.56, colour = "#2B2D30", linewidth = 0.28) +
  geom_point(aes(colour = comp_f), size = 1.6, alpha = 0.92) +
  scale_fill_manual(values = pal_4a, guide = "none") +
  scale_colour_manual(values = pal_4a, guide = "none") +
  labs(
    title = "Paired 12-donor SCC compartments",
    subtitle = expression("Stroma > epi: 12/12, " * italic("P") * " = 2.95 \u00d7 " * 10^"\u22124"),
    x = NULL,
    y = expression("Cell-mean " * italic("ANO10") * " ln(CP10K+1)")
  ) +
  theme_fig160() +
  theme(
    axis.text.x = ggplot2::element_text(size = 7.8, angle = 14, hjust = 1),
    plot.subtitle = ggplot2::element_text(size = 9.35, colour = "#4A525A", face = "plain", hjust = 0, margin = ggplot2::margin(b = 2.5, unit = "pt"))
  )

df_lme$clean_lbl <- gsub("_", " ", df_lme$subcluster)
df_lme$clean_f <- factor(df_lme$clean_lbl, levels = rev(df_lme$clean_lbl))
df_lme$col_grp <- ifelse(df_lme$subcluster == "Endothelial", "Endothelial",
                  ifelse(df_lme$parent_compartment == "Stromal", "CAF/pericyte",
                  ifelse(df_lme$parent_compartment == "Epithelial", "Epithelial", "Immune")))
df_lme$col_f <- factor(df_lme$col_grp, levels = names(pal_4a))

p4b <- ggplot(df_lme, aes(x = marginal_ln_cpm_1p, y = clean_f, colour = col_f)) +
  geom_vline(xintercept = df_lme$marginal_ln_cpm_1p[df_lme$subcluster == "Basal_Keratinocyte"],
             linetype = "dashed", colour = "#8C949E", linewidth = 0.34) +
  geom_linerange(aes(xmin = marginal_ci95_low, xmax = marginal_ci95_high), linewidth = 0.65) +
  geom_point(size = 2.0) +
  scale_colour_manual(values = pal_4a, name = NULL) +
  labs(
    title = "Subcluster LME (117 strata, 12 donors)",
    subtitle = "Dashed: Basal Keratinocyte reference",
    x = expression("Adjusted " * italic("ANO10") * " ln(CPM+1)"),
    y = NULL
  ) +
  theme_fig160() +
  theme(legend.position = "top", legend.margin = margin(0, 0, 1, 0, unit = "pt")) +
  guides(colour = guide_legend(nrow = 2L))

# Panel 4c: True 1:1 physical micron coordinates (coord_fixed) + dedicated 0 tier (top) + stromal quintiles (bottom) + 1 mm scale bar!
stg_ord4 <- c("HPV_Pos_Histologically_Normal", "HSIL_Precancer", "Primary_SCC")
x_offsets_um <- c(0.0, 4200.0, 11200.0)
y_row_shift_um <- 6400.0

df_vis$stg_i <- match(df_vis$histology_stage, stg_ord4)
df_vis$x_loc_um <- ave(df_vis$x_um, df_vis$slide_id, FUN = function(v) v - min(v))
df_vis$y_loc_um <- ave(df_vis$y_um, df_vis$slide_id, FUN = function(v) v - min(v))
df_vis$x_phys <- x_offsets_um[df_vis$stg_i] + df_vis$x_loc_um

ano_lvls <- c("0 (undetected)", "(0, 0.30]", "(0.30, 0.60]", "(0.60, 0.90]", ">0.90")
str_lvls <- c("Q1 (<=P20)", "Q2 (P20-P40)", "Q3 (P40-P60)", "Q4 (P60-P80)", "Q5 (>P80)")

df_top <- df_vis
df_top$y_phys <- df_top$y_loc_um + y_row_shift_um
df_top$tier_f <- factor(df_top$fig4c_ano10_tier, levels = ano_lvls)
df_top <- df_top[order(df_top$tier_f), , drop = FALSE]

df_bot <- df_vis
df_bot$y_phys <- df_bot$y_loc_um
df_bot$q_f <- factor(df_bot$fig4c_stromal_quintile_tier, levels = str_lvls)
df_bot <- df_bot[order(df_bot$q_f), , drop = FALSE]

hdr_4c <- data.frame(
  x = c(1600, 4200 + 3025, 11200 + 2025),
  y = rep(y_row_shift_um + 6550, 3L),
  lbl = c("HPV+ normal\n(1,054)", "HSIL\n(578)", "Primary SCC\n(1,757)")
)

# Use shape 21 filled circles for Bottom row (fill aesthetic) and shape 16 circles for Top row (colour aesthetic)
# so ggplot2 gives TWO independent, truthful legends (Top: ANO10 with dedicated 0; Bottom: Stromal Q1-Q5, zero '0' label)!
p4c <- ggplot() +
  geom_point(data = df_top, aes(x = x_phys, y = y_phys, colour = tier_f), shape = 16, size = 0.36, alpha = 0.92) +
  geom_point(data = df_bot, aes(x = x_phys, y = y_phys, fill = q_f), shape = 21, colour = "transparent", stroke = 0, size = 0.38, alpha = 0.92) +
  annotate("segment", x = c(3700, 10700), xend = c(3700, 10700), y = c(0, 0), yend = c(12100, 12100),
           linetype = "dotted", colour = "#B0B7C0", linewidth = 0.28) +
  annotate("segment", x = -200, xend = 15500, y = 5900, yend = 5900, colour = "#D5DAE0", linewidth = 0.30) +
  geom_text(data = hdr_4c, aes(x = x, y = y, label = lbl), size = 2.52, fontface = "bold", colour = "#2B2D30", lineheight = 0.92) +
  annotate("text", x = -350, y = y_row_shift_um + 2600, label = "ANO10", hjust = 1.0, size = 2.55, fontface = "bold.italic", colour = "#2B2D30") +
  annotate("text", x = -350, y = 2600, label = "Stroma\n(Q1\u2013Q5)", hjust = 1.0, size = 2.48, fontface = "bold", colour = "#4A525A", lineheight = 0.92) +
  # Explicit 1 mm (1,000 um) physical scale bar
  annotate("segment", x = 13600, xend = 14600, y = -450, yend = -450, colour = "#2B2D30", linewidth = 0.75) +
  annotate("text", x = 14100, y = -750, label = "1 mm", size = 2.52, fontface = "bold", colour = "#2B2D30", vjust = 1.0) +
  scale_colour_manual(
    values = c("0 (undetected)" = "#E2E6EA", "(0, 0.30]" = "#B9D4DF", "(0.30, 0.60]" = "#6BA7B7", "(0.60, 0.90]" = "#4C6C9A", ">0.90" = "#C45B72"),
    labels = c("0", "(0,0.3]", "(0.3,0.6]", "(0.6,0.9]", ">0.9"),
    name = "ANO10:"
  ) +
  scale_fill_manual(
    values = c("Q1 (<=P20)" = "#F3F5F3", "Q2 (P20-P40)" = "#D4E4D2", "Q3 (P40-P60)" = "#A7C4A3", "Q4 (P60-P80)" = "#6B9B78", "Q5 (>P80)" = "#2E5B4C"),
    labels = c("Q1", "Q2", "Q3", "Q4", "Q5"),
    name = "Stroma:"
  ) +
  guides(
    colour = guide_legend(order = 1L, nrow = 1L, override.aes = list(size = 2.1)),
    fill   = guide_legend(order = 2L, nrow = 1L, override.aes = list(size = 2.2, shape = 21, colour = "#2B2D30", stroke = 0.2))
  ) +
  coord_fixed(ratio = 1.0, xlim = c(-4100, 15600), ylim = c(-1450, 14100), clip = "on") +
  scale_x_continuous(breaks = NULL) +
  scale_y_continuous(breaks = NULL) +
  labs(
    title = "Visium sections (1:1 \u00b5m scale)",
    x = NULL, y = NULL
  ) +
  theme_fig160() +
  theme(axis.line = ggplot2::element_blank(), axis.ticks = ggplot2::element_blank(),
        legend.position = "top", legend.box = "vertical", legend.spacing.y = grid::unit(0.5, "pt"),
        legend.margin = margin(0, 0, 0.5, 0, unit = "pt"))

# Panel 4d: All 9 bins with their own 1,000-permutation 95% within-slide shuffle reference boxes!
df_b9 <- df_bins[df_bins$spot_set_definition == "All_NonStromal_Spots_2940", , drop = FALSE]
df_b9$bin_num <- match(df_b9$distance_bin, c("0_to_100_um", "100_to_200_um", "gt_200_um"))
stg_disp4 <- c(HPV_Pos_Histologically_Normal = "HPV+ normal", HSIL_Precancer = "HSIL", Primary_SCC = "Primary SCC")
df_b9$stg_f <- factor(stg_disp4[df_b9$histology_stage], levels = unname(stg_disp4))
df_b9$xmin <- df_b9$bin_num - 0.30
df_b9$xmax <- df_b9$bin_num + 0.30

p4d <- ggplot(df_b9, aes(x = bin_num, y = obs_resid_mean, colour = stg_f)) +
  geom_rect(aes(xmin = xmin, xmax = xmax, ymin = perm_resid_q025, ymax = perm_resid_q975),
            inherit.aes = FALSE, fill = "#E1E6EB", colour = "#9AA5B1", linewidth = 0.24, alpha = 0.75) +
  geom_line(aes(group = stg_f), linewidth = 0.62) +
  geom_point(size = 1.95) +
  geom_text(aes(y = -0.016, label = n_spots), size = 2.60, colour = "#4A525A", show.legend = FALSE) +
  facet_wrap(~ stg_f, nrow = 1L) +
  scale_x_continuous(breaks = 1:3, labels = c("\u2264105", "105\u2013205", ">205"), limits = c(0.50, 3.50)) +
  scale_y_continuous(limits = c(-0.035, 0.265)) +
  scale_colour_manual(values = c("HPV+ normal" = "#4C6C9A", "HSIL" = "#3D6B6F", "Primary SCC" = "#C45B72"), guide = "none") +
  labs(
    title = "Border bins & 95% shuffle",
    subtitle = "Bottom numbers: spots per bin",
    x = "Distance to nearest stromal spot (\u00b5m)",
    y = expression("Stromal-adj. " * italic("ANO10") * " ln(CP10K+1)")
  ) +
  theme_fig160() +
  theme(axis.text.x = ggplot2::element_text(size = 7.7, angle = 22, hjust = 1))

fig4 <- patchwork::wrap_plots(
  patchwork::free(p4a, type = "label", side = "l"),
  patchwork::free(p4b, type = "label", side = "l"),
  patchwork::free(p4c, type = "label", side = "l"),
  patchwork::free(p4d, type = "label", side = "l"),
  ncol = 2L, heights = c(0.96, 1.08)
) + patchwork::plot_annotation(tag_levels = "a")
save_fig_4fmt(fig4, "Fig4_Donor_scRNA_Compartment_and_Visium", width_mm = 160.0, height_mm = 152.0, dpi = 1200L)

# =============================================================================
# 4. FIG S1: Full 129,427 Barcode Flow, Exact 3 Scales, LOO vs Boot CI, & 6-pt c0
# =============================================================================
cat("[4/5] Rendering Fig. S1...\n")
df_flow <- read.delim(file.path(src_dir, "gse279998_12donor_barcode_flow_strict_gate_and_qc.tsv"), sep = "\t", header = TRUE)
df_c0   <- read.delim(file.path(src_dir, "simplex_order_invariant_8plus6_c0_scan.tsv"), sep = "\t", header = TRUE)

dfs1a <- data.frame(
  stratum = factor(
    c("Immune (4-comp.)", "Epithelial", "QC-dropped", "CAF / pericyte", "Low-marker (\u22641)", "Endothelial", "Minor non-epi", "Exact ties"),
    levels = rev(c("Immune (4-comp.)", "Epithelial", "QC-dropped", "CAF / pericyte", "Low-marker (\u22641)", "Endothelial", "Minor non-epi", "Exact ties"))
  ),
  cells = c(sum(df_flow$n_immune_4comp), sum(df_flow$n_epithelial), sum(df_flow$n_qc_dropped),
            sum(df_flow$n_fibroblast_pericyte_coarse), sum(df_flow$n_low_marker_le1_excluded),
            sum(df_flow$n_endothelial_coarse), sum(df_flow$n_minor_boundary_nonepi), sum(df_flow$n_exact_ties_excluded)),
  grp = c("Assigned (106,844)", "Assigned (106,844)", "Excluded (22,583)", "Assigned (106,844)",
          "Excluded (22,583)", "Assigned (106,844)", "Assigned (106,844)", "Excluded (22,583)")
)
ps1a <- ggplot(dfs1a, aes(x = cells / 1000.0, y = stratum, colour = grp)) +
  geom_segment(aes(x = 0, xend = cells / 1000.0, y = stratum, yend = stratum), linewidth = 0.68) +
  geom_point(size = 2.1) +
  geom_text(aes(x = cells / 1000.0 + 1.4, label = format(cells, big.mark = ",")), hjust = 0, size = 2.35, colour = "#2B2D30", show.legend = FALSE) +
  scale_colour_manual(values = c("Assigned (106,844)" = "#3F4E5C", "Excluded (22,583)" = "#A6AEB6"), name = NULL) +
  scale_x_continuous(limits = c(0, 86)) +
  labs(
    title = "129,427 raw \u2192 111,374 QC barcodes",
    subtitle = "39,171 dual-pos. assigned by higher score",
    x = "Barcodes (\u00d71,000)",
    y = NULL
  ) +
  theme_fig160() +
  theme(legend.position = "top", legend.margin = margin(0, 0, 1, 0, unit = "pt"))

d_m1 <- df_don$mean_log1p_cp10k_epi - df_don$mean_log1p_cp10k_nonepi
d_m2 <- df_don$log2_meancpm_epi - df_don$log2_meancpm_nonepi
d_m3 <- df_don$sum_umi_log2cpm_epi - df_don$sum_umi_log2cpm_nonepi
sc_lbls <- c("Cell-mean\nln(CP10K+1)", "log2(mean\ncell CPM+1)", "Sum-UMI\nlog2(CPM+1)")
dfs1b <- rbind(
  data.frame(donor = df_don$donor_id, norm_mode = sc_lbls[1], z_diff = d_m1 / sd(d_m1)),
  data.frame(donor = df_don$donor_id, norm_mode = sc_lbls[2], z_diff = d_m2 / sd(d_m2)),
  data.frame(donor = df_don$donor_id, norm_mode = sc_lbls[3], z_diff = d_m3 / sd(d_m3))
)
dfs1b$norm_f <- factor(dfs1b$norm_mode, levels = sc_lbls)

ps1b <- ggplot(dfs1b, aes(x = norm_f, y = z_diff, fill = norm_f, colour = norm_f)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "#8C949E", linewidth = 0.32) +
  geom_boxplot(width = 0.30, outlier.shape = NA, alpha = 0.45, colour = "#2B2D30", linewidth = 0.28) +
  geom_point(size = 1.5, alpha = 0.88) +
  scale_fill_manual(values = c("#3F4E5C", "#6E7B87", "#A3ADB6"), guide = "none") +
  scale_colour_manual(values = c("#3F4E5C", "#5B6874", "#7C8791"), guide = "none") +
  labs(
    title = "Three donor-level expression scales",
    subtitle = "n = 12 primary SCC donors per scale",
    x = NULL,
    y = "Epi \u2212 Non-Epi (\u0394 / SD)"
  ) +
  theme_fig160()

# S1c: Visually separate 12-donor LOO band (grey fill) vs 95% bootstrap percentile CI (dotted blue bounds) vs 4-endmember!
ps1c <- ggplot(df_slice_oi, aes(x = 100 * f_E_tumor)) +
  geom_hline(yintercept = 43.4, linetype = "dashed", colour = "#C45B72", linewidth = 0.45) +
  geom_ribbon(aes(ymin = asym_mucosa_loo_min_pct, ymax = asym_mucosa_loo_max_pct), fill = "#BCC3CA", alpha = 0.50) +
  geom_line(aes(y = asym_mucosa_boot_ci95_low, colour = "95% boot CI"), linetype = "dotted", linewidth = 0.55) +
  geom_line(aes(y = asym_mucosa_boot_ci95_high, colour = "95% boot CI"), linetype = "dotted", linewidth = 0.55) +
  geom_line(aes(y = asym_mucosa_retention_pct, colour = "3-endmember"), linewidth = 0.68) +
  geom_line(aes(y = asym_mucosa_4endmember_pct, colour = "4-endmember"), linewidth = 0.65, linetype = "twodash") +
  annotate("text", x = 41, y = 55, label = "Obs. GSE52903: 43.4%", hjust = 0, size = 2.40, colour = "#C45B72", fontface = "bold") +
  scale_colour_manual(values = c("3-endmember" = "#2B2D30", "4-endmember" = "#6BA7B7", "95% boot CI" = "#4C6C9A"), name = NULL) +
  coord_cartesian(ylim = c(25, 252)) +
  labs(
    title = "LOO band vs 95% bootstrap CI",
    subtitle = "Shaded: 12-donor LOO (baseline mucosa)",
    x = "Assumed tumour epithelial RNA weight (%)",
    y = "Simulated retention (%)"
  ) +
  theme_fig160() +
  theme(legend.position = "top", legend.margin = margin(0, 0, 1, 0, unit = "pt"))

# S1d: 6-point additive background floor c0 scan (Unified 8+6 order-invariant)
ps1d <- ggplot(df_c0, aes(x = pseudocount_c0_cpm, y = predicted_retention_pct_8plus6)) +
  geom_hline(yintercept = 43.4, linetype = "dashed", colour = "#C45B72", linewidth = 0.45) +
  geom_line(colour = "#3F4E5C", linewidth = 0.70) +
  geom_point(size = 2.2, colour = "#2B2D30") +
  annotate("text", x = 39, y = 52, label = "Obs. GSE52903: 43.4%", hjust = 1.0, size = 2.40, colour = "#C45B72", fontface = "bold") +
  scale_y_continuous(limits = c(25, 150)) +
  labs(
    title = "Background floor c0 scan (6 points)",
    subtitle = sprintf("c0 = 1\u201340 CPM: %.1f%%\u2013%.1f%%", df_c0$predicted_retention_pct_8plus6[1], df_c0$predicted_retention_pct_8plus6[6]),
    x = "Additive background floor c0 (CPM)",
    y = "Simulated retention (%)"
  ) +
  theme_fig160()

figs1 <- patchwork::wrap_plots(
  patchwork::free(ps1a, type = "label", side = "l"),
  patchwork::free(ps1b, type = "label", side = "l"),
  patchwork::free(ps1c, type = "label", side = "l"),
  patchwork::free(ps1d, type = "label", side = "l"),
  ncol = 2L
) + patchwork::plot_annotation(tag_levels = "a")
save_fig_4fmt(figs1, "FigS1_scRNA_Denominator_and_Simplex_Sensitivity", width_mm = 160.0, height_mm = 140.0, dpi = 1200L)

# =============================================================================
# 5. FIG 5: TCGA-CESC Squamous chr3p 429-Gene Track & Hyeon Exploratory Contrast
# =============================================================================
cat("[5/5] Rendering Fig. 5...\n")
df_436 <- read.delim(file.path(src_dir, "tcga_chr3p_436_universe_and_7_excluded.tsv"), sep = "\t", header = TRUE)
df_arm <- df_436[df_436$in_primary_429_set == 1L, , drop = FALSE]
df_arm$beta_meth_num <- suppressWarnings(as.numeric(df_arm$beta_meth_std))
df_hy  <- read.delim(file.path(src_dir, "hyeon2025_12donor_pseudobulk_clean.tsv"), sep = "\t", header = TRUE)

lm_syms <- c("VHL", "TGFBR2", "MLH1", "CTNNB1", "ANO10", "SETD2", "RASSF1", "BAP1", "PBRM1", "FHIT")
df_arm$role <- ifelse(df_arm$gene_symbol == "ANO10", "ANO10",
               ifelse(df_arm$gene_symbol %in% lm_syms, "chr3p benchmark", "chr3p background"))
df_lm <- df_arm[df_arm$gene_symbol %in% lm_syms, , drop = FALSE]
df_lm <- df_lm[order(df_lm$midpoint_mb), , drop = FALSE]

cut90 <- as.numeric(quantile(df_arm$beta_cnv_std, probs = 0.90))
med3p <- as.numeric(median(df_arm$beta_cnv_std))
thr_df <- data.frame(
  yint = c(cut90, med3p),
  thr_lbl = factor(c("90th percentile (0.694)", "Arm median (0.413)"), levels = c("90th percentile (0.694)", "Arm median (0.413)"))
)

df_lm$x_rail <- seq(5.5, 86.5, length.out = nrow(df_lm))
df_lm$y_rail <- ifelse(seq_len(nrow(df_lm)) %% 2L == 1L, 1.03, 1.22)
df_lm$lbl_col <- ifelse(df_lm$gene_symbol == "ANO10", "#C45B72", "#2B2D30")

p5a <- ggplot(df_arm, aes(x = midpoint_mb, y = beta_cnv_std)) +
  geom_hline(data = thr_df, aes(yintercept = yint, colour = thr_lbl, linetype = thr_lbl), linewidth = 0.44) +
  geom_point(data = df_arm[df_arm$role == "chr3p background", ], colour = "#B8C4D0", size = 1.05, alpha = 0.72) +
  geom_point(data = df_arm[df_arm$role == "chr3p benchmark", ], colour = "#4C6C9A", size = 2.05) +
  geom_point(data = df_arm[df_arm$role == "ANO10", ], shape = 24, size = 2.9, fill = "#C45B72", colour = "#2B2D30") +
  geom_segment(data = df_lm, aes(x = midpoint_mb, xend = x_rail, y = beta_cnv_std + 0.03, yend = y_rail - 0.055),
               colour = "#7A828C", linewidth = 0.26) +
  geom_text(data = df_lm, aes(x = x_rail, y = y_rail, label = gene_symbol),
            size = 2.45, fontface = "bold.italic", colour = df_lm$lbl_col) +
  scale_colour_manual(values = c("90th percentile (0.694)" = "#C45B72", "Arm median (0.413)" = "#5E646C"), name = NULL) +
  scale_linetype_manual(values = c("90th percentile (0.694)" = "dashed", "Arm median (0.413)" = "dotted"), name = NULL) +
  scale_x_continuous(limits = c(0, 92), breaks = seq(0, 90, by = 15)) +
  scale_y_continuous(limits = c(-0.22, 1.33), breaks = seq(-0.2, 1.0, by = 0.2)) +
  labs(
    title = "TCGA-CESC primary SCC chr3p copy-number slopes (429 genes, n = 244)",
    subtitle = "ANO10 \u03b2 = 0.589 (73.08th percentile of 429; 73.51st of 436)",
    x = "GRCh38 chr3p position (Mb)",
    y = "Standardized SNP6 CN slope (\u03b2)"
  ) +
  theme_fig160() +
  theme(legend.position = "top", legend.margin = margin(0, 0, 1, 0, unit = "pt"))

dfb5 <- df_arm[!is.na(df_arm$beta_meth_num), , drop = FALSE]
ano_b5 <- dfb5[dfb5$gene_symbol == "ANO10", , drop = FALSE]

p5b <- ggplot(dfb5, aes(x = beta_cnv_std, y = beta_meth_num)) +
  geom_vline(xintercept = cut90, linetype = "dashed", colour = "#C45B72", linewidth = 0.34) +
  geom_hline(yintercept = 0, linetype = "dotted", colour = "#8C949E", linewidth = 0.30) +
  geom_point(colour = "#6BA7B7", size = 1.10, alpha = 0.62) +
  geom_point(data = ano_b5, shape = 24, size = 3.0, fill = "#C45B72", colour = "#2B2D30") +
  annotate("segment", x = ano_b5$beta_cnv_std, xend = 0.65, y = ano_b5$beta_meth_num - 0.03, yend = -0.50,
           colour = "#C45B72", linewidth = 0.34) +
  annotate("text", x = 0.65, y = -0.56, label = "ANO10 (\u22120.19)", fontface = "bold.italic", size = 2.45, hjust = 0.5, colour = "#C45B72") +
  labs(
    title = "SNP6 CN vs methylation (425/429)",
    subtitle = "386 promoter + 39 gene-body fallback",
    x = "Standardized SNP6 CN slope (\u03b2)",
    y = "HM450 CpG methylation slope (\u03b2)"
  ) +
  theme_fig160()

dfc5 <- rbind(
  data.frame(donor = df_hy$donor_id, mode = "Total pseudobulk",
             s5_score = as.numeric(scale(df_hy$S5.G_total_log2cpm)),
             ano_score = as.numeric(scale(df_hy$ano10_total_pseudobulk_log2cpm))),
  data.frame(donor = df_hy$donor_id, mode = "Pure-epithelial",
             s5_score = as.numeric(scale(df_hy$S5.G_pure_epi_log2cpm)),
             ano_score = as.numeric(scale(df_hy$ano10_pure_epi_pseudobulk_log2cpm)))
)
dfc5$mode_f <- factor(dfc5$mode, levels = c("Total pseudobulk", "Pure-epithelial"))

p5c <- ggplot(dfc5, aes(x = s5_score, y = ano_score, colour = mode_f, shape = mode_f)) +
  geom_hline(yintercept = 0, linetype = "dotted", colour = "#8C949E", linewidth = 0.28) +
  geom_line(aes(group = donor), colour = "#D5DAE0", linewidth = 0.28, alpha = 0.80) +
  geom_smooth(method = "lm", se = FALSE, linewidth = 0.60) +
  geom_point(size = 2.05, alpha = 0.92) +
  scale_colour_manual(values = c("Total pseudobulk" = "#4C6C9A", "Pure-epithelial" = "#C45B72"), name = NULL) +
  scale_shape_manual(values = c("Total pseudobulk" = 16, "Pure-epithelial" = 17), name = NULL) +
  labs(
    title = "ANO10 vs S5-G RNA (12 SCC donors)",
    subtitle = "Spearman \u03c1: +0.43 vs \u22120.64 (lines: OLS)",
    x = "S5-G ECM RNA signature (z-score)",
    y = expression(italic("ANO10") * " pseudobulk (z-score)")
  ) +
  theme_fig160() +
  theme(legend.position = "top", legend.margin = margin(0, 0, 1, 0, unit = "pt"))

fig5 <- patchwork::wrap_plots(
  patchwork::free(p5a, type = "label", side = "l"),
  patchwork::free(p5b, type = "label", side = "l"),
  patchwork::free(p5c, type = "label", side = "l"),
  design = "AA\nBC", heights = c(1.05, 1.02)
) + patchwork::plot_annotation(tag_levels = "a")
save_fig_4fmt(fig5, "Fig5_TCGA_chr3p_Arm_and_Hyeon_Subtypes", width_mm = 160.0, height_mm = 144.0, dpi = 1200L)

cat("QUANTITATIVE_R_FIGURES_COMPLETE\n")
