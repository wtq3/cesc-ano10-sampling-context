width_mm <- 180.0
# === COPY-VERBATIM HEADER: handbooks/figure-baseline/style_baseline.R ===
# Quantitative Figure Baseline for R (4.6.1 Cairo, 1:1 Print Scale)
# 100% Pure R: deterministic plotting with zero external shell invocations.
COMPUTE_THREAD_LIMIT <- 6L
Sys.setenv(
  OMP_NUM_THREADS = as.character(COMPUTE_THREAD_LIMIT),
  OPENBLAS_NUM_THREADS = as.character(COMPUTE_THREAD_LIMIT),
  MKL_NUM_THREADS = as.character(COMPUTE_THREAD_LIMIT),
  VECLIB_MAXIMUM_THREADS = as.character(COMPUTE_THREAD_LIMIT)
)
grDevices::pdf.options(useDingbats = FALSE)

suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
  library(grid)
  library(jsonlite)
})

# Physical journal column widths (1:1 print scale; never design large and shrink)
SINGLE_COL_MM <- 89.0    # 3.504 in (Nature/Cell single-column standard)
DOUBLE_COL_MM <- 183.0   # 7.205 in (Nature/Cell double-column standard)
MAX_HEIGHT_MM <- 247.0   # 9.724 in (full-page height ceiling)
MIN_PANEL_WIDTH_MM <- 35.0
WARN_PANEL_WIDTH_MM <- 45.0
width_mm <- 183.0

# Dynamic panel-count font scaling (base_size = 8.0 pt, hard print floor >= 5.0 pt)
FONT_SCALE <- c(
  "1"  = 1.25,
  "2"  = 1.20,
  "3"  = 1.15,
  "4"  = 1.10,
  "5"  = 1.05,
  "6"  = 1.00,
  "7+" = 0.95
)

get_font_scale <- function(n_panels = 4L) {
  n_int <- suppressWarnings(as.integer(n_panels))
  if (is.na(n_int) || n_int <= 1L) return(unname(FONT_SCALE["1"]))
  if (n_int >= 7L) return(unname(FONT_SCALE["7+"]))
  unname(FONT_SCALE[as.character(n_int)])
}

# Canonical height/width panel aspect ratio registry
PANEL_ASPECT <- c(
  heatmap            = 1.00,
  corr_heatmap       = 1.00,
  pca                = 1.00,
  rda                = 1.00,
  radar              = 1.00,
  confusion_matrix   = 1.00,
  mantel_correlation = 1.00,
  manifold           = 1.00,
  spatial            = 0.95,
  volcano            = 0.85,
  auroc              = 0.85,
  roc                = 0.85,
  singlecell         = 0.85,
  trajectory         = 0.85,
  scatter            = 0.78,
  raincloud          = 0.75,
  forest             = 0.75,
  bubble             = 0.75,
  dotplot            = 0.75,
  image              = 0.75,
  violin             = 0.72,
  box                = 0.72,
  bar                = 0.72,
  line               = 0.72,
  ridge              = 0.65,
  kde                = 0.65,
  density            = 0.65,
  schematic          = 0.65,
  sankey             = 0.50
)

# Five pixel-verified Morandi / Top-Journal Editorial HEX palettes (single palette locked per study)
PAL_MORANDI_CLASSIC <- list(
  name            = "Morandi_MultiOmics_Classic",
  categorical     = c("#4C6C9A", "#D88C9A", "#6BA7B7", "#A7C4A3", "#B9A7D6", "#E6C78B"),
  categorical_ext = c(
    "#4C6C9A", "#D88C9A", "#6BA7B7", "#A7C4A3", "#B9A7D6", "#E6C78B",
    "#7D9BC1", "#E6B2BC", "#93C2CD", "#C2D8BE", "#CFC2E4", "#F2E1B6"
  ),
  diverging       = c("#4C6C9A", "#A9C6DC", "#FAF8F6", "#E8B4BE", "#C45B72"),
  sequential      = c("#F6F8FA", "#B9D4DF", "#6BA7B7", "#345E78"),
  accent          = "#C45B72",
  grey_ns         = "#C8CCD0",
  strip_bg        = "#F4EFEA",
  text            = "#2B2D30"
)

PAL_BLUSH_LAVENDER <- list(
  name            = "Editorial_Blush_Lavender",
  categorical     = c("#6D8BC3", "#D5697F", "#C7B8E6", "#F8B89E", "#F38A7E", "#D7D0E3", "#E7DFD8"),
  categorical_ext = c("#6D8BC3", "#D5697F", "#C7B8E6", "#F8B89E", "#F38A7E", "#D7D0E3", "#E7DFD8"),
  diverging       = c("#6D8BC3", "#C2DAEE", "#FAF7F8", "#EEC4D7", "#D5697F"),
  sequential      = c("#FDF6F7", "#F3D6D0", "#F38A7E", "#A8425B"),
  accent          = "#C94A6A",
  grey_ns         = "#CFCBC7",
  strip_bg        = "#F4EFEA",
  text            = "#2B2A2E"
)

PAL_MINERAL_TEAL_AMBER <- list(
  name            = "Mineral_Teal_Amber",
  categorical     = c("#3D6B6F", "#CD8776", "#6DAEB0", "#C39854", "#8E8AA4", "#A8D5CD"),
  categorical_ext = c("#3D6B6F", "#CD8776", "#6DAEB0", "#C39854", "#8E8AA4", "#A8D5CD"),
  diverging       = c("#2E6660", "#91CBC3", "#F7F4EC", "#E6CC99", "#A67538"),
  sequential      = c("#EFF6F5", "#A9CDCA", "#54AFC0", "#2E595F"),
  sequential_warm = c("#FBF1EC", "#F6D2C6", "#CD8776", "#8F3D2E"),
  accent          = "#B85A45",
  grey_ns         = "#C2C9C8",
  strip_bg        = "#F7F4EC",
  text            = "#242A2B"
)

PAL_BOTANICAL_NETWORK <- list(
  name            = "Pastel_Botanical_Network",
  categorical     = c("#5A84B8", "#53B19C", "#9BBE53", "#EDBC89", "#E29A93", "#BE7992", "#9D96C9", "#C5D69E"),
  categorical_ext = c("#5A84B8", "#53B19C", "#9BBE53", "#EDBC89", "#E29A93", "#BE7992", "#9D96C9", "#C5D69E"),
  hull_pastel     = c("#D8E6F3", "#D2ECE6", "#E5EFC8", "#F9E7D2", "#F5D9D5", "#ECD3DE", "#E2DFF0", "#EFECE2"),
  diverging       = c("#5A84B8", "#B5CDDD", "#F8F8F6", "#F2C9BE", "#C96A63"),
  sequential      = c("#F3F7EC", "#C5D69E", "#6FA05B", "#2E5B4C"),
  accent          = "#22252A",
  grey_ns         = "#C9CDD0",
  strip_bg        = "#EFECE2",
  text            = "#232629"
)

PAL_SCHEMATIC_SOFT <- list(
  name                  = "BioRender_Schematic_Soft",
  cell_epithelial_tumor = "#E9B6BE",
  cell_t_immune         = "#BBD1E7",
  cell_dc_myeloid       = "#CFC7E8",
  cell_stromal_fibro    = "#C5DFC6",
  cell_nk_metabolite    = "#F3E19C",
  bg_tint_warm          = "#FDF2F2",
  bg_tint_cool          = "#F3F7FB",
  receptor_accent       = "#6D8BC3",
  arrow_activate        = "#3B6291",
  arrow_inhibit         = "#B85A6A",
  stroke_soft           = "#4A5568",
  text                  = "#1E242B"
)

PALETTE_REGISTRY <- list(
  Morandi_MultiOmics_Classic = PAL_MORANDI_CLASSIC,
  Editorial_Blush_Lavender   = PAL_BLUSH_LAVENDER,
  Mineral_Teal_Amber         = PAL_MINERAL_TEAL_AMBER,
  Pastel_Botanical_Network   = PAL_BOTANICAL_NETWORK,
  BioRender_Schematic_Soft   = PAL_SCHEMATIC_SOFT
)

get_palette <- function(palette_name = "Morandi_MultiOmics_Classic") {
  if (!palette_name %in% names(PALETTE_REGISTRY)) {
    stop("Unknown palette_name: ", palette_name, ". Valid: ", paste(names(PALETTE_REGISTRY), collapse = ", "))
  }
  PALETTE_REGISTRY[[palette_name]]
}

# Default active Morandi semantic aliases (zero harsh legacy primary triad; preserves v4.2 key aliases)
PAL_SEMANTIC <- c(
  control_slate     = "#4C6C9A",
  case_rose         = "#D88C9A",
  down_teal         = "#6BA7B7",
  stromal_sage      = "#A7C4A3",
  myeloid_lavender  = "#B9A7D6",
  endo_sand         = "#E6C78B",
  protagonist_berry = "#C45B72",
  ink_charcoal      = "#2B2D30",
  muted_slate       = "#5E646C",
  nonsig_grey       = "#C8CCD0",
  strip_warm        = "#F4EFEA",
  control_blue      = "#4C6C9A",
  accent_red        = "#C45B72",
  orthogonal_green  = "#A7C4A3",
  secondary_orange  = "#E6C78B",
  tertiary_purple   = "#B9A7D6",
  ink_black         = "#2B2D30"
)
PAL_CATEGORICAL <- PAL_MORANDI_CLASSIC$categorical
PAL_DIVERGING   <- PAL_MORANDI_CLASSIC$diverging
PAL_SEQUENTIAL  <- PAL_MORANDI_CLASSIC$sequential

# Load project-level cross-figure color ledger (guarantees zero entity color flips across Figs 1..K)
load_figure_color_ledger <- function(
  ledger_path = "work/figure_color_ledger.json",
  default_palette = "Morandi_MultiOmics_Classic"
) {
  base_pal <- get_palette(default_palette)
  default_entities <- list(
    Normal       = "#4C6C9A",
    Control      = "#4C6C9A",
    Tumor        = "#D88C9A",
    Case         = "#D88C9A",
    Down         = "#6BA7B7",
    Up           = "#D88C9A",
    Epithelial   = "#D88C9A",
    Malignant    = "#C45B72",
    Stromal      = "#A7C4A3",
    Fibroblast   = "#A7C4A3",
    CAF          = "#A7C4A3",
    Immune       = "#B9A7D6",
    Myeloid      = "#B9A7D6",
    Lymphoid     = "#6BA7B7",
    Endothelial  = "#E6C78B",
    Protagonist  = "#C45B72",
    NonSig       = "#C8CCD0"
  )
  if (!is.null(ledger_path) && nzchar(ledger_path) && file.exists(ledger_path)) {
    raw <- jsonlite::fromJSON(ledger_path, simplifyVector = TRUE)
    pal_name <- if (!is.null(raw$palette_name) && raw$palette_name %in% names(PALETTE_REGISTRY)) {
      raw$palette_name
    } else {
      default_palette
    }
    pal_obj <- get_palette(pal_name)
    ent <- default_entities
    if (!is.null(raw$entities) && is.list(raw$entities)) {
      for (nm in names(raw$entities)) ent[[nm]] <- as.character(raw$entities[[nm]])
    }
    return(list(
      palette_name = pal_name,
      palette      = pal_obj,
      entities     = ent,
      source       = normalizePath(ledger_path, winslash = "/", mustWork = FALSE)
    ))
  }
  list(
    palette_name = default_palette,
    palette      = base_pal,
    entities     = default_entities,
    source       = "default"
  )
}

# Top-journal ggplot2 baseline theme:
# Strict hierarchy: plot.title (bold) > axis.title > axis.text/legend >= 5.0 pt floor.
# GLYPH RULE: Windows arial.ttf lacks Unicode subscripts (U+2080..U+2089) and U+207A/U+207B.
# Never write raw UTF-8 subscript digits or superscript +/- under Arial; use standard plotmath
# (e.g. expression("Effect Size (" * log[2] * "FC, 95% CI)")) at parent size >= 7.5 pt (>= 5.25 pt subscript).
theme_top_journal <- function(
  base_size = 8.0,
  n_panels = 4L,
  base_family = "Arial",
  border = FALSE,
  ink_col = "#2B2D30"
) {
  sc <- get_font_scale(n_panels)
  # Normalize around 4-panel baseline (sc = 1.10 -> ratio 1.00)
  rel <- sc / 1.10
  title_pt    <- max(8.2, round(8.6 * rel, 2))
  subtitle_pt <- max(6.4, round(6.8 * rel, 2))
  axis_ttl_pt <- max(7.5, round(7.6 * rel, 2))
  tick_pt     <- max(5.6, round(6.5 * rel, 2))
  legend_t_pt <- max(6.4, round(6.8 * rel, 2))
  legend_pt   <- max(5.6, round(6.3 * rel, 2))
  tag_pt      <- max(8.8, round(9.4 * rel, 2))
  strip_pt    <- max(6.8, round(7.2 * rel, 2))
  axis_lw     <- 0.26  # ~0.55 pt thin crisp axes

  ggplot2::theme_classic(base_size = base_size, base_family = base_family) +
    ggplot2::theme(
      line = ggplot2::element_line(colour = ink_col, linewidth = axis_lw),
      axis.line = if (border) ggplot2::element_blank() else ggplot2::element_line(colour = ink_col, linewidth = axis_lw),
      panel.border = if (border) ggplot2::element_rect(colour = ink_col, fill = NA, linewidth = axis_lw) else ggplot2::element_blank(),
      axis.ticks = ggplot2::element_line(colour = ink_col, linewidth = axis_lw),
      axis.ticks.length = grid::unit(1.8, "pt"),
      axis.title = ggplot2::element_text(size = axis_ttl_pt, colour = ink_col, face = "plain"),
      axis.text = ggplot2::element_text(size = tick_pt, colour = ink_col, face = "plain"),
      plot.title = ggplot2::element_text(size = title_pt, colour = ink_col, face = "bold", hjust = 0, margin = ggplot2::margin(b = 3.0, unit = "pt")),
      plot.subtitle = ggplot2::element_text(size = subtitle_pt, colour = "#5E646C", face = "plain", hjust = 0, margin = ggplot2::margin(b = 3.0, unit = "pt")),
      plot.tag = ggplot2::element_text(size = tag_pt, colour = ink_col, face = "bold"),
      plot.tag.position = c(0.01, 0.99),
      legend.background = ggplot2::element_blank(),
      legend.key = ggplot2::element_blank(),
      legend.box.background = ggplot2::element_blank(),
      legend.title = ggplot2::element_text(size = legend_t_pt, colour = ink_col, face = "plain"),
      legend.text = ggplot2::element_text(size = legend_pt, colour = ink_col, face = "plain"),
      legend.key.size = grid::unit(3.0, "mm"),
      strip.background = ggplot2::element_rect(fill = "#F4EFEA", colour = NA),
      strip.text = ggplot2::element_text(size = strip_pt, colour = ink_col, face = "bold", margin = ggplot2::margin(2.2, 4.0, 2.2, 4.0, unit = "pt")),
      panel.background = ggplot2::element_rect(fill = "white", colour = NA),
      plot.background = ggplot2::element_rect(fill = "white", colour = NA),
      plot.margin = ggplot2::margin(2.5, 3.0, 2.5, 2.5, unit = "mm")
    )
}

# Exact two-sided P formatter (never emit bare P = 0 or naked stars without numeric values)
format_p_exact <- function(p, prefix = "P") {
  p_safe <- pmax(as.numeric(p), 1e-300)
  ifelse(
    is.na(p_safe), paste0(prefix, " = NA"),
    ifelse(
      p_safe < 1e-4,
      sprintf("%s = %.2e", prefix, p_safe),
      sprintf("%s = %.4f", prefix, p_safe)
    )
  )
}

# Clean raw code tokens before rendering onto publication axes or legends
sanitize_display_label <- function(labels) {
  x <- as.character(labels)
  x <- gsub("\\s*->\\s*", " \u2192 ", x, perl = TRUE)
  x <- gsub("\\+/-", "\u00b1", x, fixed = FALSE)
  x <- gsub("<=", "\u2264", x, fixed = TRUE)
  x <- gsub(">=", "\u2265", x, fixed = TRUE)
  x <- gsub("_+", " ", x, perl = TRUE)
  trimws(x)
}

# Internal helper: measure gtable cell rectangle in physical points via active Cairo device viewport
.measure_gtable_cell_pt <- function(gt, row_t, row_b, col_l, col_r) {
  grid::pushViewport(grid::viewport(layout.pos.row = row_t:row_b, layout.pos.col = col_l:col_r))
  loc_bl <- grid::deviceLoc(grid::unit(0, "npc"), grid::unit(0, "npc"), valueOnly = TRUE)
  loc_tr <- grid::deviceLoc(grid::unit(1, "npc"), grid::unit(1, "npc"), valueOnly = TRUE)
  grid::popViewport()
  c(
    left_pt   = as.numeric(loc_bl$x) * 72.0,
    bottom_pt = as.numeric(loc_bl$y) * 72.0,
    right_pt  = as.numeric(loc_tr$x) * 72.0,
    top_pt    = as.numeric(loc_tr$y) * 72.0
  )
}

# Internal helper: check whether a grob carries visible content (not zeroGrob / null)
.is_visible_grob <- function(g) {
  if (is.null(g)) return(FALSE)
  if (inherits(g, "zeroGrob")) return(FALSE)
  if (inherits(g, "gTree") && length(g$children) == 0L) return(FALSE)
  TRUE
}

# Internal helper: measure axis_title_to_spine_pt (dead gap between y-axis title and own tick labels/spine)
.measure_panel_ylab_gap_pt <- function(gt, panel_row, panel_left_pt) {
  lay <- gt$layout
  # Same vertical band as panel, strictly to the left of panel
  row_overlap <- (lay$t <= panel_row$b) & (lay$b >= panel_row$t) & (lay$r < panel_row$l)
  cand_idx <- which(row_overlap)
  if (length(cand_idx) == 0L) {
    return(list(gap_pt = 0.0, raw_ylab_to_spine_pt = 0.0, own_tick_w_pt = 0.0))
  }

  # Case 1: patchwork::free(..., type = "label", side = "l") merges axis-l and ylab-l cleanly against spine
  merged_idx <- cand_idx[grepl("axis-l.*ylab-l|ylab-l.*axis-l", lay$name[cand_idx])]
  if (length(merged_idx) > 0L) {
    g_m <- gt$grobs[[merged_idx[1]]]
    gw_m <- tryCatch(
      as.numeric(grid::convertWidth(grid::grobWidth(g_m), "pt", valueOnly = TRUE)),
      error = function(e) 0.0
    )
    if (!is.finite(gw_m)) gw_m <- 0.0
    return(list(gap_pt = 0.0, raw_ylab_to_spine_pt = round(gw_m, 2), own_tick_w_pt = round(gw_m, 2)))
  }

  # Case 2: Standard separate ylab-l and axis-l columns in patchwork / ggplot2 gtable
  ylab_idx <- cand_idx[grepl("^ylab-l(?:-[0-9]+)?$", lay$name[cand_idx])]
  if (length(ylab_idx) == 0L) {
    return(list(gap_pt = 0.0, raw_ylab_to_spine_pt = 0.0, own_tick_w_pt = 0.0))
  }
  # Pick closest ylab-l to the panel left column
  yi <- ylab_idx[which.max(lay$r[ylab_idx])]
  g_ylab <- gt$grobs[[yi]]
  if (!.is_visible_grob(g_ylab)) {
    return(list(gap_pt = 0.0, raw_ylab_to_spine_pt = 0.0, own_tick_w_pt = 0.0))
  }
  ylab_box <- .measure_gtable_cell_pt(gt, lay$t[yi], lay$b[yi], lay$l[yi], lay$r[yi])
  raw_ylab_to_spine <- max(0.0, panel_left_pt - ylab_box[["right_pt"]])

  axis_idx <- cand_idx[grepl("^axis-l(?:-[0-9]+)?$", lay$name[cand_idx])]
  own_tick_w <- 0.0
  if (length(axis_idx) > 0L) {
    ai <- axis_idx[which.max(lay$r[axis_idx])]
    g_ax <- gt$grobs[[ai]]
    if (.is_visible_grob(g_ax)) {
      gw <- tryCatch(
        as.numeric(grid::convertWidth(grid::grobWidth(g_ax), "pt", valueOnly = TRUE)),
        error = function(e) 0.0
      )
      if (is.finite(gw) && gw > 0.0) own_tick_w <- gw
    }
  }
  # Excess empty whitespace gap beyond panel's own tick-label width (flags Fig 1a-style 96.8 pt drift)
  drift_gap <- max(0.0, raw_ylab_to_spine - own_tick_w)
  list(
    gap_pt = round(drift_gap, 2),
    raw_ylab_to_spine_pt = round(raw_ylab_to_spine, 2),
    own_tick_w_pt = round(own_tick_w, 2)
  )
}

# Pure-R patchwork / ggplot2 / ComplexHeatmap physical layout manifest exporter (ZERO external commands!)
# Emits backend-neutral JSON consumed by postrender_pdf_qa.py & audit_panel_alignment.py (--tolerance-pt 1.5 --strict).
write_patchwork_panel_layout <- function(
  plot_obj,
  out_json,
  width_mm = DOUBLE_COL_MM,
  height_mm = 115.0,
  panel_ids = NULL,
  row_groups = NULL,
  column_groups = NULL,
  exemptions = list()
) {
  if (!is.numeric(width_mm) || length(width_mm) != 1L || !is.finite(width_mm) || width_mm <= 0 ||
      !is.numeric(height_mm) || length(height_mm) != 1L || !is.finite(height_mm) || height_mm <= 0) {
    stop("width_mm and height_mm must be positive finite numbers", call. = FALSE)
  }
  w_in <- width_mm / 25.4
  h_in <- height_mm / 25.4
  width_pt <- w_in * 72.0
  height_pt <- h_in * 72.0

  panels <- list()
  backend_id <- "r-patchwork"

  if (inherits(plot_obj, c("Heatmap", "HeatmapList", "AdditiveUnit"))) {
    backend_id <- "r-complexheatmap"
    pad_pt <- 14.0
    l_pt <- pad_pt
    b_pt <- pad_pt
    r_pt <- max(pad_pt + 10.0, width_pt - pad_pt)
    t_pt <- max(pad_pt + 10.0, height_pt - pad_pt)
    panels <- list(
      list(
        id = if (!is.null(panel_ids) && length(panel_ids) >= 1L) as.character(panel_ids[1]) else "a",
        bbox_pt = unname(c(round(l_pt, 3), round(b_pt, 3), round(r_pt, 3), round(t_pt, 3))),
        left_pt = round(l_pt, 3),
        right_pt = round(r_pt, 3),
        top_pt = round(t_pt, 3),
        bottom_pt = round(b_pt, 3),
        width_mm = round((r_pt - l_pt) * 25.4 / 72.0, 2),
        height_mm = round((t_pt - b_pt) * 25.4 / 72.0, 2),
        axis_title_to_spine_pt = 0.0,
        raw_ylab_to_spine_pt = 0.0,
        own_yaxis_tick_width_pt = 0.0,
        grid_id = "complexheatmap-grid-1",
        row_start = 0L,
        row_stop = 1L,
        col_start = 0L,
        col_stop = 1L
      )
    )
  } else {
    # Open scratch Cairo PDF BEFORE constructing gtable so Arial metrics resolve cleanly (0 warnings)
    probe_path <- tempfile(fileext = ".pdf")
    grDevices::cairo_pdf(probe_path, width = w_in, height = h_in, family = "Arial")
    dev_open <- TRUE
    on.exit({
      if (dev_open) grDevices::dev.off()
      unlink(probe_path)
    }, add = TRUE)

    gt <- if (inherits(plot_obj, "patchwork")) {
      patchwork::patchworkGrob(plot_obj)
    } else if (inherits(plot_obj, "gg")) {
      backend_id <- "r-ggplot2"
      ggplot2::ggplotGrob(plot_obj)
    } else if (inherits(plot_obj, "gtable")) {
      plot_obj
    } else {
      stop("Unsupported plot_obj class for write_patchwork_panel_layout(): ", paste(class(plot_obj), collapse = ", "), call. = FALSE)
    }

    grid::grid.newpage()
    grid::grid.draw(gt)
    grid::grid.force()

    panel_rows <- gt$layout[grepl("^panel(?:-[0-9]+(?:-[0-9]+)?)?$", gt$layout$name, perl = TRUE), , drop = FALSE]
    if (nrow(panel_rows) == 0L) {
      stop("No panel cells detected in gtable layout", call. = FALSE)
    }
    panel_rows <- panel_rows[order(panel_rows$t, panel_rows$l), , drop = FALSE]

    if (is.null(panel_ids)) {
      panel_ids <- vapply(
        seq_len(nrow(panel_rows)),
        function(idx) if (idx <= length(letters)) letters[idx] else paste0("panel-", idx),
        character(1)
      )
    }
    panel_ids <- as.character(panel_ids)
    if (length(panel_ids) != nrow(panel_rows)) {
      stop("panel_ids length must match detected panel count", call. = FALSE)
    }

    # Measure exact physical points via gtable grid.layout viewport (handles null proportional units cleanly)
    grid::pushViewport(grid::viewport(
      layout = grid::grid.layout(nrow = nrow(gt), ncol = ncol(gt), widths = gt$widths, heights = gt$heights)
    ))
    panels <- lapply(seq_len(nrow(panel_rows)), function(idx) {
      r <- panel_rows[idx, ]
      box <- .measure_gtable_cell_pt(gt, r$t, r$b, r$l, r$r)
      l_pt <- box[["left_pt"]]
      b_pt <- box[["bottom_pt"]]
      r_pt <- box[["right_pt"]]
      t_pt <- box[["top_pt"]]
      ylab_info <- .measure_panel_ylab_gap_pt(gt, r, l_pt)
      list(
        id = panel_ids[idx],
        bbox_pt = unname(c(round(l_pt, 3), round(b_pt, 3), round(r_pt, 3), round(t_pt, 3))),
        left_pt = round(l_pt, 3),
        right_pt = round(r_pt, 3),
        top_pt = round(t_pt, 3),
        bottom_pt = round(b_pt, 3),
        width_mm = round((r_pt - l_pt) * 25.4 / 72.0, 2),
        height_mm = round((t_pt - b_pt) * 25.4 / 72.0, 2),
        axis_title_to_spine_pt = ylab_info$gap_pt,
        raw_ylab_to_spine_pt = ylab_info$raw_ylab_to_spine_pt,
        own_yaxis_tick_width_pt = ylab_info$own_tick_w_pt,
        grid_id = "patchwork-grid-1",
        row_start = as.integer(r$t - 1L),
        row_stop = as.integer(r$b),
        col_start = as.integer(r$l - 1L),
        col_stop = as.integer(r$r)
      )
    })
    grid::popViewport()
    grDevices::dev.off()
    dev_open <- FALSE
    unlink(probe_path)
  }

  manifest <- list(
    schema_version = 1L,
    backend        = backend_id,
    width_mm       = round(as.numeric(width_mm), 3),
    height_mm      = round(as.numeric(height_mm), 3),
    figure         = list(
      width_pt  = round(width_pt, 3),
      height_pt = round(height_pt, 3),
      width_mm  = round(as.numeric(width_mm), 3),
      height_mm = round(as.numeric(height_mm), 3)
    ),
    panels         = panels,
    exemptions     = exemptions
  )
  if (!is.null(row_groups)) {
    manifest$row_groups <- lapply(row_groups, function(g) as.character(unlist(g, use.names = FALSE)))
  }
  if (!is.null(column_groups)) {
    manifest$column_groups <- lapply(column_groups, function(g) as.character(unlist(g, use.names = FALSE)))
  }

  dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)
  tmp_json <- tempfile(pattern = ".panel-layout-", tmpdir = dirname(out_json), fileext = ".json")
  jsonlite::write_json(manifest, tmp_json, auto_unbox = TRUE, pretty = TRUE, digits = 6)
  if (!file.rename(tmp_json, out_json)) {
    file.copy(tmp_json, out_json, overwrite = TRUE)
    unlink(tmp_json)
  }

  # Surface immediate geometry warnings during R execution (hard-enforced by external postrender_pdf_qa.py)
  for (p_item in panels) {
    if (is.finite(p_item$width_mm) && p_item$width_mm < MIN_PANEL_WIDTH_MM) {
      warning(sprintf("Panel '%s' width %.1f mm < %.1f mm hard floor; split or widen figure.", p_item$id, p_item$width_mm, MIN_PANEL_WIDTH_MM), call. = FALSE)
    }
    if (is.finite(p_item$axis_title_to_spine_pt) && p_item$axis_title_to_spine_pt > 18.0) {
      warning(sprintf("Panel '%s' axis_title_to_spine_pt = %.1f pt > 18.0 pt drift ceiling; wrap narrow-label sibling with patchwork::free(p, type='label', side='l').", p_item$id, p_item$axis_title_to_spine_pt), call. = FALSE)
    }
  }
  invisible(manifest)
}

# Pure-R alignment manifest hook (replaces legacy no-op stub; emits real .panel_layout.json with 0 external calls)
require_patchwork_panel_alignment <- function(
  plot_obj,
  pdf_path,
  manifest_json = NULL,
  width_mm = NULL,
  height_mm = NULL,
  panel_ids = NULL,
  row_groups = NULL,
  column_groups = NULL,
  exemptions = list()
) {
  if (!inherits(plot_obj, c("gg", "patchwork", "Heatmap", "HeatmapList", "AdditiveUnit", "gtable", "grob", "gTree"))) {
    stop("plot_obj must be a ggplot, patchwork, ComplexHeatmap, or grid grob object", call. = FALSE)
  }
  w_mm <- if (!is.null(width_mm)) as.numeric(width_mm) else if (exists("width_mm", envir = parent.frame())) as.numeric(get("width_mm", envir = parent.frame())) else DOUBLE_COL_MM
  h_mm <- if (!is.null(height_mm)) as.numeric(height_mm) else if (exists("height_mm", envir = parent.frame())) as.numeric(get("height_mm", envir = parent.frame())) else 115.0
  out_json <- if (!is.null(manifest_json) && nzchar(manifest_json)) {
    manifest_json
  } else {
    paste0(sub("\\.pdf$", "", pdf_path, ignore.case = TRUE), ".panel_layout.json")
  }
  write_patchwork_panel_layout(
    plot_obj      = plot_obj,
    out_json      = out_json,
    width_mm      = w_mm,
    height_mm     = h_mm,
    panel_ids     = panel_ids,
    row_groups    = row_groups,
    column_groups = column_groups,
    exemptions    = exemptions
  )
}

# Render helper supporting ggplot/patchwork, ComplexHeatmap (Heatmap/HeatmapList), and grid grobs
render_publication_object <- function(plot_obj) {
  if (inherits(plot_obj, c("Heatmap", "HeatmapList", "AdditiveUnit"))) {
    ComplexHeatmap::draw(plot_obj, newpage = TRUE)
  } else if (inherits(plot_obj, c("grob", "gTree"))) {
    grid::grid.newpage()
    grid::grid.draw(plot_obj)
  } else {
    print(plot_obj)
  }
  invisible(NULL)
}

# Windows R Cairo PNG helper with mandatory showtext_auto(FALSE) hygiene (NEVER use ggsave() for PNG on Windows!)
save_cairo_png <- function(plot_obj, png_path, width_mm = DOUBLE_COL_MM, height_mm = 115.0, dpi = 600L) {
  dir.create(dirname(png_path), recursive = TRUE, showWarnings = FALSE)
  if (requireNamespace("showtext", quietly = TRUE)) {
    showtext::showtext_auto(FALSE)
  }
  px_w <- as.integer(ceiling((width_mm / 25.4) * dpi))
  px_h <- as.integer(ceiling((height_mm / 25.4) * dpi))
  grDevices::png(png_path, width = px_w, height = px_h, units = "px", res = dpi, type = "cairo")
  on.exit(grDevices::dev.off(), add = TRUE)
  render_publication_object(plot_obj)
  invisible(png_path)
}

# Pure-R 4-format 600-DPI Cairo exporter + .panel_layout.json (MediaBox & PDF QA run externally via postrender_pdf_qa.py)
save_publication_figure <- function(
  plot_obj,
  out_stem,
  width_mm = DOUBLE_COL_MM,
  height_mm = 115.0,
  dpi = 600L,
  panel_ids = NULL,
  write_layout = TRUE
) {
  dir.create(dirname(out_stem), recursive = TRUE, showWarnings = FALSE)
  w_in <- width_mm / 25.4
  h_in <- height_mm / 25.4
  px_w <- as.integer(ceiling(w_in * dpi))
  px_h <- as.integer(ceiling(h_in * dpi))

  pdf_file <- paste0(out_stem, ".pdf")
  layout_file <- paste0(out_stem, ".panel_layout.json")
  if (isTRUE(write_layout)) {
    write_patchwork_panel_layout(
      plot_obj  = plot_obj,
      out_json  = layout_file,
      width_mm  = width_mm,
      height_mm = height_mm,
      panel_ids = panel_ids
    )
  }

  grDevices::cairo_pdf(pdf_file, width = w_in, height = h_in, family = "Arial")
  render_publication_object(plot_obj)
  grDevices::dev.off()

  grDevices::svg(paste0(out_stem, ".svg"), width = w_in, height = h_in, family = "Arial")
  render_publication_object(plot_obj)
  grDevices::dev.off()

  save_cairo_png(plot_obj, paste0(out_stem, ".png"), width_mm = width_mm, height_mm = height_mm, dpi = dpi)

  if (requireNamespace("showtext", quietly = TRUE)) {
    showtext::showtext_auto(FALSE)
  }
  grDevices::tiff(paste0(out_stem, ".tiff"), width = px_w, height = px_h, units = "px", res = dpi, type = "cairo", compression = "lzw")
  render_publication_object(plot_obj)
  grDevices::dev.off()

  invisible(c(pdf_file, paste0(out_stem, c(".svg", ".png", ".tiff")), if (isTRUE(write_layout)) layout_file))
}
# === END COPY-VERBATIM HEADER ===

# =============================================================================
# Fig 3: Cross-Scale Biopsy Composition Deconfounding & Dual Ternary Phase Bridge
# Strictly NO pooled diamond (I2 > 94%); ZERO pipeline jargon ("receipt", "Calibration Anchor");
# Winning smooth dual ternary contour Panel 3c (R vs Origin blind bake-off winner)!
# =============================================================================
width_mm <- 183.0
height_mm <- 144.0
set.seed(20261129L)
# pseudocount guard: upstream mixture log2 applies pmax(lin, 0) + 1.0

study_dir <- normalizePath(".", winslash = "/", mustWork = FALSE)
ledger <- load_figure_color_ledger(file.path(study_dir, "work/figure_color_ledger.json"))
inh_doc <- jsonlite::fromJSON(file.path(study_dir, "stage0/inherited_validation_receipt.json"))
s1_json <- jsonlite::fromJSON(file.path(study_dir, "work/M1_M2_lcm/stage1_lcm_ovb_summary.json"))

df_grid  <- read.delim(file.path(study_dir, "work/M5_scrna/fig3c_dual_simplex_grid.tsv"), sep = "\t", header = TRUE)
df_slice <- read.delim(file.path(study_dir, "output/tables/Table_S3B_Forward_Simplex_Retention_Slice.tsv"), sep = "\t", header = TRUE)

inh_id <- as.character(inh_doc$inherited_cohort)
inh_m  <- inh_doc$allowed_aggregate_metrics

u_63_lcm <- s1_json$gse63514_lcm20_vs_norm24_ovb
u_63_all <- s1_json$gse63514_all28_vs_norm24_ovb
u_97     <- s1_json$gse9750_lcm32_vs_norm21_ovb
d_inh_u  <- as.numeric(inh_m$cohen_d_unadj$display_value)
d_inh_a  <- as.numeric(inh_m$cohen_d_purity_adj$display_value)
lo_inh_a <- as.numeric(inh_m$ci95_low_purity_adj$display_value)
hi_inh_a <- as.numeric(inh_m$ci95_high_purity_adj$display_value)
n1_inh   <- as.numeric(inh_m$n_case$display_value)
n0_inh   <- as.numeric(inh_m$n_ctrl$display_value)
se_inh_u <- sqrt((n1_inh + n0_inh) / (n1_inh * n0_inh) + (d_inh_u^2) / (2.0 * (n1_inh + n0_inh - 2.0)))
tc_inh_u <- qt(0.975, df = n1_inh + n0_inh - 2.0)

coh_lvls <- c(
  sprintf("%s whole biopsy\n(51 vs 17)", inh_id),
  "GSE9750 microdissected\n(32 vs 21)",
  "GSE63514 all SCC\n(28 vs 24)",
  "GSE63514 pure LCM\n(20 vs 24)"
)

dfa <- rbind(
  data.frame(cohort = coh_lvls[4], model = "Unadjusted", d = u_63_lcm$d_unadj, lo = u_63_lcm$ci95_low_unadj, hi = u_63_lcm$ci95_high_unadj, y_off = 0.14),
  data.frame(cohort = coh_lvls[4], model = "Purity-adjusted", d = u_63_lcm$d_adj, lo = u_63_lcm$ci95_low_adj, hi = u_63_lcm$ci95_high_adj, y_off = -0.14),
  data.frame(cohort = coh_lvls[3], model = "Unadjusted", d = u_63_all$d_unadj, lo = u_63_all$ci95_low_unadj, hi = u_63_all$ci95_high_unadj, y_off = 0.14),
  data.frame(cohort = coh_lvls[3], model = "Purity-adjusted", d = u_63_all$d_adj, lo = u_63_all$ci95_low_adj, hi = u_63_all$ci95_high_adj, y_off = -0.14),
  data.frame(cohort = coh_lvls[2], model = "Unadjusted", d = u_97$d_unadj, lo = u_97$ci95_low_unadj, hi = u_97$ci95_high_unadj, y_off = 0.14),
  data.frame(cohort = coh_lvls[2], model = "Purity-adjusted", d = u_97$d_adj, lo = u_97$ci95_low_adj, hi = u_97$ci95_high_adj, y_off = -0.14),
  data.frame(cohort = coh_lvls[1], model = "Unadjusted", d = d_inh_u, lo = d_inh_u - tc_inh_u * se_inh_u, hi = d_inh_u + tc_inh_u * se_inh_u, y_off = 0.14),
  data.frame(cohort = coh_lvls[1], model = "Purity-adjusted", d = d_inh_a, lo = lo_inh_a, hi = hi_inh_a, y_off = -0.14)
)
dfa$cohort_f <- factor(dfa$cohort, levels = coh_lvls)
dfa$y_pos <- as.numeric(dfa$cohort_f) + dfa$y_off

pa <- ggplot(dfa, aes(x = d, y = y_pos, colour = model, shape = model)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "#8C949E", linewidth = 0.32) +
  geom_hline(yintercept = 1.5, linetype = "dotted", colour = "#B0B7C0", linewidth = 0.30) +
  geom_linerange(aes(xmin = lo, xmax = hi), linewidth = 0.62) +
  geom_point(size = 2.0) +
  scale_y_continuous(breaks = 1:4, labels = coh_lvls, limits = c(0.55, 4.45)) +
  scale_colour_manual(values = c("Unadjusted" = "#4C6C9A", "Purity-adjusted" = "#C45B72"), name = NULL) +
  scale_shape_manual(values = c("Unadjusted" = 16, "Purity-adjusted" = 17), name = NULL) +
  labs(
    title = "Effect sizes before and after purity adjustment",
    subtitle = sprintf("Heterogeneity I\u00b2 = %.1f%%; whole biopsy P = %.3f", s1_json$heterogeneity_lcm20$I2_pct, as.numeric(inh_m$p_purity_adj$display_value)),
    x = "Standardized effect size (Cohen's d, 95% CI)",
    y = NULL
  ) +
  theme_top_journal(n_panels = 4L) +
  theme(legend.position = "top", legend.margin = margin(0, 0, 1, 0, unit = "pt"))

# Panel b: Exact OLS OVB shift (ZERO "receipt" jargon, ZERO fake dashed arrow; explicit "components not estimable" note!)
delta_inh_2dec <- round(d_inh_u - d_inh_a, 2)
dfb_emp <- rbind(
  data.frame(grp = "GSE63514\npure LCM", comp = "Total shift (\u0394d)", val = u_63_lcm$ovb_total_d),
  data.frame(grp = "GSE63514\npure LCM", comp = "Stromal OVB", val = u_63_lcm$ovb_strom_d),
  data.frame(grp = "GSE63514\npure LCM", comp = "Immune OVB", val = u_63_lcm$ovb_immun_d),
  data.frame(grp = "GSE9750\nmicrodissected", comp = "Total shift (\u0394d)", val = u_97$ovb_total_d),
  data.frame(grp = "GSE9750\nmicrodissected", comp = "Stromal OVB", val = u_97$ovb_strom_d),
  data.frame(grp = "GSE9750\nmicrodissected", comp = "Immune OVB", val = u_97$ovb_immun_d),
  data.frame(grp = paste0(inh_id, "\nwhole biopsy"), comp = "Total shift (\u0394d)", val = delta_inh_2dec)
)
dfb_emp$grp_f <- factor(dfb_emp$grp, levels = c("GSE63514\npure LCM", "GSE9750\nmicrodissected", paste0(inh_id, "\nwhole biopsy")))
dfb_emp$comp_f <- factor(dfb_emp$comp, levels = c("Total shift (\u0394d)", "Stromal OVB", "Immune OVB"))

pb <- ggplot(dfb_emp, aes(x = grp_f, y = val, fill = comp_f)) +
  geom_hline(yintercept = 0, colour = "#2B2D30", linewidth = 0.30) +
  geom_col(position = position_dodge2(width = 0.72, preserve = "single"), width = 0.62, colour = "#2B2D30", linewidth = 0.22) +
  annotate("text", x = 3.0, y = 0.14, label = "Components not estimable\n(aggregate summary only)",
           size = 1.95, colour = "#5E646C", hjust = 0.5, vjust = 0.0, fontface = "italic") +
  scale_fill_manual(values = c("Total shift (\u0394d)" = "#6BA7B7", "Stromal OVB" = "#A7C4A3", "Immune OVB" = "#B9A7D6"), name = NULL) +
  scale_y_continuous(limits = c(-0.82, 0.48)) +
  labs(
    title = "OVB shift (unadjusted \u2212 adjusted d)",
    subtitle = "Whole biopsy: aggregate \u0394d = \u22120.69 (56.6% attenuation)",
    x = NULL,
    y = "OVB component shift (\u0394d)"
  ) +
  theme_top_journal(n_panels = 4L) +
  theme(legend.position = "top", legend.margin = margin(0, 0, 1, 0, unit = "pt"))

# Panel c: Dual Barycentric Ternary Contour Map (100% pure vector geom_contour_filled -> zero raster colorbar collision!)
h_tri <- sqrt(3.0) / 2.0
interp_smooth_tri <- function(df_pts, val_col, grid_nx = 140L, sigma = 0.055) {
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

g_pre  <- interp_smooth_tri(df_grid, "retention_pct_asymmetric_mucosa", grid_nx = 140L, sigma = 0.054)
g_post <- interp_smooth_tri(df_grid, "retention_pct_posthoc_trimmed",   grid_nx = 140L, sigma = 0.054)
g_pre$bx_shift  <- g_pre$bx
g_post$bx_shift <- g_post$bx + 1.18
g_both <- rbind(
  data.frame(bx = g_pre$bx_shift,  by = g_pre$by,  ret = g_pre$ret,  panel = "Pre"),
  data.frame(bx = g_post$bx_shift, by = g_post$by, ret = g_post$ret, panel = "Post")
)

tri_both <- rbind(
  data.frame(bx = c(0.0, 1.0, 0.5, 0.0),        by = c(0.0, 0.0, h_tri, 0.0), grp = "L"),
  data.frame(bx = c(1.18, 2.18, 1.68, 1.18),    by = c(0.0, 0.0, h_tri, 0.0), grp = "R")
)
anc_bx <- 0.5 * (2.0 * 0.04 + 0.04)
anc_by <- h_tri * 0.04
brks_c <- c(0, 43.4, 70, 95, 105, 130, 300)
lbls_c <- c("\u226443.4%", ">43.4\u201370%", "70\u201395%", "95\u2013105%", "105\u2013130%", ">130%")
cols_c <- c("#C45B72", "#DF9AA7", "#F2D5DB", "#FAF8F6", "#A9C6DC", "#4C6C9A")

pc <- ggplot(g_both, aes(x = bx, y = by, z = ret)) +
  geom_contour_filled(data = g_both[g_both$panel == "Pre", ],  breaks = brks_c, na.rm = TRUE) +
  geom_contour_filled(data = g_both[g_both$panel == "Post", ], breaks = brks_c, na.rm = TRUE) +
  geom_contour(data = g_both[g_both$panel == "Pre", ],  breaks = 100.0, colour = "#2B2D30", linetype = "dashed", linewidth = 0.48, na.rm = TRUE) +
  geom_contour(data = g_both[g_both$panel == "Post", ], breaks = 100.0, colour = "#2B2D30", linetype = "dashed", linewidth = 0.48, na.rm = TRUE) +
  geom_contour(data = g_both[g_both$panel == "Post", ], breaks = 43.4,  colour = "#8F1D3A", linewidth = 0.75, na.rm = TRUE) +
  geom_path(data = tri_both, aes(x = bx, y = by, group = grp), inherit.aes = FALSE, colour = "#2B2D30", linewidth = 0.48) +
  annotate("point", x = c(anc_bx, anc_bx + 1.18), y = c(anc_by, anc_by), shape = 24, size = 1.9, fill = "#C45B72", colour = "#2B2D30") +
  annotate("text", x = 0.50, y = h_tri + 0.16, label = "Stroma-rich mucosa\n(min 55.3%; >43.4%)", hjust = 0.5, vjust = 0.0, size = 1.95, fontface = "bold", colour = "#4C6C9A") +
  annotate("text", x = 1.68, y = h_tri + 0.16, label = "Post hoc: trimmed normal\n(crimson line: 43.4%)", hjust = 0.5, vjust = 0.0, size = 1.95, fontface = "bold", colour = "#8F1D3A") +
  annotate("text", x = c(0.50, 1.68), y = c(h_tri + 0.04, h_tri + 0.04), label = "Stroma", hjust = 0.5, vjust = 0.0, size = 1.92, colour = "#2B2D30") +
  annotate("text", x = c(0.00, 1.18), y = c(-0.07, -0.07), label = "Epi", hjust = 0.1, vjust = 1.0, size = 1.92, colour = "#2B2D30") +
  annotate("text", x = c(1.00, 2.18), y = c(-0.07, -0.07), label = "Imm", hjust = 0.9, vjust = 1.0, size = 1.92, colour = "#2B2D30") +
  scale_fill_manual(values = cols_c, labels = lbls_c, name = NULL, drop = FALSE) +
  guides(fill = guide_legend(nrow = 2L, keywidth = grid::unit(2.6, "mm"), keyheight = grid::unit(2.4, "mm"))) +
  scale_x_continuous(limits = c(-0.06, 2.24), breaks = NULL) +
  scale_y_continuous(limits = c(-0.20, h_tri + 0.38), breaks = NULL) +
  labs(
    title = "Dual 3-endmember ternary phase contours",
    subtitle = "Dashed: 100%; triangle: LCM tumor purity",
    x = "Tumor biopsy composition simplex (Epi / Stroma / Imm)",
    y = NULL
  ) +
  theme_top_journal(n_panels = 4L) +
  theme(
    axis.line = ggplot2::element_blank(),
    axis.ticks = ggplot2::element_blank(),
    legend.position = "top",
    legend.margin = margin(0, 0, 1, 0, unit = "pt")
  )

# Panel d: 1D purity dilution slice (boot B=5000) with explicit empirical point labels & negative non-coverage callout
ret_inh_pct <- 100.0 * as.numeric(inh_m$purity_retention_ratio$display_value)
ret_97_pct  <- 100.0 * u_97$retention_ratio
ret_63_pct  <- 100.0 * u_63_lcm$retention_ratio
emp_pts_d <- data.frame(
  x_emp = c(94, 90),
  y_emp = c(ret_63_pct, ret_97_pct),
  emp_lbl = factor(
    c("GSE63514 LCM (107.7%)", "GSE9750 cryostat (98.5%)"),
    levels = c("GSE63514 LCM (107.7%)", "GSE9750 cryostat (98.5%)")
  )
)

pd <- ggplot(df_slice, aes(x = 100 * f_E_tumor)) +
  geom_hline(yintercept = 100, linetype = "dotted", colour = "#8C949E", linewidth = 0.30) +
  geom_hline(yintercept = ret_inh_pct, linetype = "dashed", colour = "#C45B72", linewidth = 0.50) +
  geom_ribbon(aes(ymin = sym_boot_ci95_low, ymax = sym_boot_ci95_high), fill = "#4C6C9A", alpha = 0.18) +
  geom_ribbon(aes(ymin = asym_boot_ci95_low, ymax = asym_boot_ci95_high), fill = "#6BA7B7", alpha = 0.22) +
  geom_line(aes(y = sym_retention_pct, colour = "Symmetric control"), linewidth = 0.65) +
  geom_line(aes(y = asym_retention_pct, colour = "Stroma-rich mucosa"), linewidth = 0.70) +
  geom_point(data = emp_pts_d, aes(x = x_emp, y = y_emp, shape = emp_lbl, fill = emp_lbl), colour = "#2B2D30", size = 2.15, inherit.aes = FALSE) +
  annotate("text", x = 41, y = ret_inh_pct + 12, label = "Observed GSE52903: 43.4% (not covered)",
           hjust = 0, size = 1.95, fontface = "bold", colour = "#C45B72") +
  scale_colour_manual(values = c("Symmetric control" = "#4C6C9A", "Stroma-rich mucosa" = "#6BA7B7"), name = NULL) +
  scale_shape_manual(values = c("GSE63514 LCM (107.7%)" = 24, "GSE9750 cryostat (98.5%)" = 21), name = NULL) +
  scale_fill_manual(values = c("GSE63514 LCM (107.7%)" = "#C45B72", "GSE9750 cryostat (98.5%)" = "#4C6C9A"), name = NULL) +
  guides(
    colour = guide_legend(order = 1L, nrow = 1L),
    shape = guide_legend(order = 2L, nrow = 1L, override.aes = list(fill = c("#C45B72", "#4C6C9A"), colour = "#2B2D30", size = 1.9)),
    fill = "none"
  ) +
  scale_x_continuous(breaks = seq(40, 95, by = 15)) +
  scale_y_continuous(breaks = seq(50, 250, by = 50), limits = c(28, 275)) +
  labs(
    title = "Predicted retention across purity (B = 5,000)",
    subtitle = "Both reference models remain above 43.4%",
    x = "Tumor biopsy epithelial fraction (%)",
    y = "Purity-adjusted retention (%)"
  ) +
  theme_top_journal(n_panels = 4L) +
  theme(legend.position = "top", legend.box = "vertical", legend.spacing.y = grid::unit(0.5, "pt"), legend.margin = margin(0, 0, 1, 0, unit = "pt"))

fig3 <- patchwork::wrap_plots(
  patchwork::free(pa, type = "label", side = "l"),
  patchwork::free(pb, type = "label", side = "l"),
  patchwork::free(pc, type = "label", side = "l"),
  patchwork::free(pd, type = "label", side = "l"),
  ncol = 2L
) + patchwork::plot_annotation(tag_levels = "a")

out_stem3 <- file.path(study_dir, "output/figures/Fig3_Biopsy_Sampling_Deconfounding_Forest")
save_publication_figure(fig3, out_stem3, width_mm = width_mm, height_mm = height_mm, dpi = 600L, panel_ids = c("a", "b", "c", "d"))
dir.create(file.path(study_dir, "output/logs"), recursive = TRUE, showWarnings = FALSE)
writeLines(capture.output(sessionInfo()), file.path(study_dir, "output/logs/07b_fig3_sampling_deconfounding_forest.sessionInfo.txt"))
cat("FIG3_RENDER_OK\n")
