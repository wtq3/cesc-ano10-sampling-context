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
# Fig 5: TCGA-CESC Squamous chr3p 429-Gene Whole-Arm Control & Hyeon 2025 Sub5 Decoupling
# 3-panel layout (full-width Panel a + Panels b & c bottom); old Panel 5d text table moved to Table S6 / Fig 6d!
# =============================================================================
width_mm <- 183.0
height_mm <- 134.0
# Deterministic manual landmark rail (no stochastic jitter required)
# pseudocount guard: TCGA RSEM log2 transform strictly applies pmax(rsem, 0) + 1

study_dir <- normalizePath(".", winslash = "/", mustWork = FALSE)
ledger <- load_figure_color_ledger(file.path(study_dir, "work/figure_color_ledger.json"))
has_ggrepel <- requireNamespace("ggrepel", quietly = TRUE)

df_arm <- read.delim(file.path(study_dir, "output/tables/Table_S5A_TCGA_CESC_SCC_chr3p_Arm_Regression.tsv"), sep = "\t", header = TRUE)
df_hy  <- read.delim(file.path(study_dir, "output/tables/Table_S5B_Hyeon2025_Audit_and_Pseudobulk_Decoupling.tsv"), sep = "\t", header = TRUE)
h3_json <- jsonlite::fromJSON(file.path(study_dir, "work/OI1_tcga_chr3p/tcga_chr3p_h3_summary.json"))
hy_json <- jsonlite::fromJSON(file.path(study_dir, "work/OI2_hyeon2025/hyeon2025_audit_summary.json"))

# Panel 5a: GRCh38 chr3p (0 - 90.9 Mb) physical track with non-colliding ggrepel labels & explicit threshold legend
lm_syms <- vapply(seq_len(nrow(h3_json$ordered_9_chr3p_landmarks_grch38)), function(i) {
  as.character(h3_json$ordered_9_chr3p_landmarks_grch38$gene_symbol[i])
}, character(1))
df_arm$role <- ifelse(df_arm$gene_symbol == "ANO10", "ANO10",
               ifelse(df_arm$gene_symbol %in% lm_syms, "chr3p landmark", "Arm background"))
df_lm <- df_arm[df_arm$gene_symbol %in% lm_syms, , drop = FALSE]
df_lm <- df_lm[order(df_lm$midpoint_mb), , drop = FALSE]

thr_df <- data.frame(
  yint = c(h3_json$chr3p_90th_percentile_beta_cnv_cutoff, h3_json$chr3p_median_beta_cnv_std),
  thr_lbl = factor(
    c(
      sprintf("90th percentile cutoff (\u03b2 = %.3f)", h3_json$chr3p_90th_percentile_beta_cnv_cutoff),
      sprintf("chr3p arm median (\u03b2 = %.3f)", h3_json$chr3p_median_beta_cnv_std)
    ),
    levels = c(
      sprintf("90th percentile cutoff (\u03b2 = %.3f)", h3_json$chr3p_90th_percentile_beta_cnv_cutoff),
      sprintf("chr3p arm median (\u03b2 = %.3f)", h3_json$chr3p_median_beta_cnv_std)
    )
  )
)

p5a <- ggplot(df_arm, aes(x = midpoint_mb, y = beta_cnv_std)) +
  geom_hline(data = thr_df, aes(yintercept = yint, colour = thr_lbl, linetype = thr_lbl), linewidth = 0.42) +
  geom_point(data = df_arm[df_arm$role == "Arm background", , drop = FALSE], colour = "#B8C4D0", size = 1.05, alpha = 0.72) +
  geom_point(data = df_arm[df_arm$role == "chr3p landmark", , drop = FALSE], colour = "#4C6C9A", size = 2.0) +
  geom_point(data = df_arm[df_arm$role == "ANO10", , drop = FALSE], shape = 24, size = 2.8, fill = "#C45B72", colour = "#2B2D30") +
  scale_colour_manual(values = setNames(c("#C45B72", "#5E646C"), levels(thr_df$thr_lbl)), name = NULL) +
  scale_linetype_manual(values = setNames(c("dashed", "dotted"), levels(thr_df$thr_lbl)), name = NULL) +
  scale_x_continuous(limits = c(0, 92), breaks = seq(0, 90, by = 15)) +
  scale_y_continuous(limits = c(-0.22, 1.32), breaks = seq(-0.2, 1.0, by = 0.2)) +
  labs(
    title = "TCGA-CESC squamous chr3p whole-arm cis-CNV dosage track (429 expressed genes)",
    subtitle = sprintf("ANO10 \u03b2 = %.3f (73.1st percentile; within whole-arm background below 90th-percentile focal cutoff)",
                       h3_json$ano10_result$beta_cnv_std),
    x = "GRCh38 chr3p physical position (Mb)",
    y = "Standardized cis-CNV slope (\u03b2)"
  ) +
  theme_top_journal(n_panels = 3L) +
  theme(legend.position = "top", legend.margin = margin(0, 0, 1, 0, unit = "pt"))

df_lm$x_rail <- seq(6.5, 85.5, length.out = nrow(df_lm))
df_lm$y_rail <- ifelse(seq_len(nrow(df_lm)) %% 2L == 1L, 1.02, 1.20)
df_lm$lbl_col <- ifelse(df_lm$gene_symbol == "ANO10", "#C45B72", "#2B2D30")

p5a <- p5a +
  geom_segment(
    data = df_lm,
    aes(x = midpoint_mb, xend = x_rail, y = beta_cnv_std + 0.03, yend = y_rail - 0.055),
    colour = "#7A828C", linewidth = 0.26
  ) +
  geom_text(
    data = df_lm,
    aes(x = x_rail, y = y_rail, label = gene_symbol),
    size = 2.15, fontface = "bold.italic", colour = df_lm$lbl_col
  )

# Panel 5b: Joint standardized cis-CNV vs HM450 CpG methylation across chr3p expressed genes
n_before <- nrow(df_arm)
dfb5 <- df_arm[!is.na(df_arm$beta_meth_std), , drop = FALSE]
n_after <- nrow(dfb5)
ano_b5 <- dfb5[dfb5$gene_symbol == "ANO10", , drop = FALSE]

p5b <- ggplot(dfb5, aes(x = beta_cnv_std, y = beta_meth_std)) +
  geom_vline(xintercept = h3_json$chr3p_90th_percentile_beta_cnv_cutoff, linetype = "dashed", colour = "#C45B72", linewidth = 0.34) +
  geom_hline(yintercept = 0, linetype = "dotted", colour = "#8C949E", linewidth = 0.30) +
  geom_point(colour = "#6BA7B7", size = 1.10, alpha = 0.62) +
  geom_point(data = ano_b5, shape = 24, size = 3.0, fill = "#C45B72", colour = "#2B2D30") +
  annotate("segment", x = ano_b5$beta_cnv_std, xend = 0.56, y = ano_b5$beta_meth_std - 0.03, yend = -0.56,
           colour = "#C45B72", linewidth = 0.32) +
  annotate("text", x = 0.56, y = -0.62, label = "ANO10", fontface = "bold.italic", size = 2.15, hjust = 0.5, colour = "#C45B72") +
  labs(
    title = sprintf("Joint CNV & HM450 CpG methylation (n = %d/%d)", n_after, n_before),
    subtitle = sprintf("ANO10: CNV FDR = %.1e; Meth \u03b2 = %.3f (FDR = %.1e)",
                       ano_b5$bh_fdr_cnv, ano_b5$beta_meth_std, ano_b5$bh_fdr_meth),
    x = "Standardized cis-CNV slope (\u03b2)",
    y = "HM450 CpG methylation slope (\u03b2)"
  ) +
  theme_top_journal(n_panels = 3L)

# Panel 5c: Hyeon 2025 Sub5 (S5-P/G) total-pseudobulk vs pure-epithelial decoupling across 12 donors
dfc5 <- rbind(
  data.frame(
    donor = df_hy$donor_id,
    mode = "Total pseudobulk",
    s5_score = as.numeric(scale(df_hy$S5.G_total_log2cpm)),
    ano_score = as.numeric(scale(df_hy$ano10_total_pseudobulk_log2cpm))
  ),
  data.frame(
    donor = df_hy$donor_id,
    mode = "Pure-epithelial",
    s5_score = as.numeric(scale(df_hy$S5.G_pure_epi_log2cpm)),
    ano_score = as.numeric(scale(df_hy$ano10_pure_epi_pseudobulk_log2cpm))
  )
)
dfc5$mode_f <- factor(dfc5$mode, levels = c("Total pseudobulk", "Pure-epithelial"))
r_tot <- hy_json$pseudobulk_decoupling_in_12_scc_donors$spearman_total_ANO10_vs_S5G$rho
r_epi <- hy_json$pseudobulk_decoupling_in_12_scc_donors$spearman_pure_epi_ANO10_vs_pure_epi_S5G$rho

p5c <- ggplot(dfc5, aes(x = s5_score, y = ano_score, colour = mode_f, shape = mode_f)) +
  geom_hline(yintercept = 0, linetype = "dotted", colour = "#8C949E", linewidth = 0.28) +
  geom_line(aes(group = donor), colour = "#D5DAE0", linewidth = 0.26, alpha = 0.80) +
  geom_smooth(method = "lm", se = FALSE, linewidth = 0.58) +
  geom_point(size = 2.0, alpha = 0.90) +
  scale_colour_manual(values = c("Total pseudobulk" = "#4C6C9A", "Pure-epithelial" = "#C45B72"), name = NULL) +
  scale_shape_manual(values = c("Total pseudobulk" = 16, "Pure-epithelial" = 17), name = NULL) +
  labs(
    title = "ECM-remodeling signature (S5-G) decoupling",
    subtitle = sprintf("Total \u03c1 = %+.2f (P = 0.167) vs pure-epi \u03c1 = %.2f (P = 0.026)", r_tot, r_epi),
    x = "ECM-remodeling signature S5-G (z-score)",
    y = expression(italic("ANO10") * " pseudobulk expression (z-score)")
  ) +
  theme_top_journal(n_panels = 3L) +
  theme(legend.position = "top", legend.margin = margin(0, 0, 1, 0, unit = "pt"))

fig5 <- patchwork::wrap_plots(
  patchwork::free(p5a, type = "label", side = "l"),
  patchwork::free(p5b, type = "label", side = "l"),
  patchwork::free(p5c, type = "label", side = "l"),
  design = "AA\nBC",
  heights = c(1.05, 1.0)
) + patchwork::plot_annotation(tag_levels = "a")

out_stem5 <- file.path(study_dir, "output/figures/Fig5_TCGA_chr3p_Arm_and_Hyeon_Subtypes")
save_publication_figure(fig5, out_stem5, width_mm = width_mm, height_mm = height_mm, dpi = 600L, panel_ids = c("a", "b", "c"))
dir.create(file.path(study_dir, "output/logs"), recursive = TRUE, showWarnings = FALSE)
writeLines(capture.output(sessionInfo()), file.path(study_dir, "output/logs/07d_fig5_tcga_chr3p_arm_and_hyeon_subtypes.sessionInfo.txt"))
cat("FIG5_RENDER_OK\n")
