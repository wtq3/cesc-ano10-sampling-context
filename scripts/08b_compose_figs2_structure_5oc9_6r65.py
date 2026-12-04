# === COPY-VERBATIM HEADER: handbooks/figure-baseline/style_baseline.py ===
"""Quantitative Figure Baseline for Python (1:1 Print Scale)."""
from __future__ import annotations

import json
import math
import os
import re
import sys
import tempfile
from collections.abc import Mapping, Sequence
from pathlib import Path
from typing import Any

sys.dont_write_bytecode = True

COMPUTE_THREAD_LIMIT = 6
for _thr_var in (
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
):
    os.environ[_thr_var] = str(COMPUTE_THREAD_LIMIT)

import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.transforms import ScaledTranslation

# Physical journal column widths (1:1 print scale; never design large and shrink)
SINGLE_COL_MM: float = 89.0     # 3.504 in (Nature/Cell single-column standard)
DOUBLE_COL_MM: float = 183.0    # 7.205 in (Nature/Cell double-column standard)
MAX_HEIGHT_MM: float = 247.0    # 9.724 in (full-page height ceiling)
MIN_PANEL_WIDTH_MM: float = 35.0
WARN_PANEL_WIDTH_MM: float = 45.0
width_mm = 183.0

# Dynamic panel-count font scaling (base_size = 8.0 pt, hard print floor >= 5.0 pt)
FONT_SCALE: dict[int, float] = {
    1: 1.25,
    2: 1.20,
    3: 1.15,
    4: 1.10,
    5: 1.05,
    6: 1.00,
    7: 0.95,
}


def get_font_scale(n_panels: int = 4) -> float:
    n_int = int(n_panels)
    if n_int <= 1:
        return FONT_SCALE[1]
    if n_int >= 7:
        return FONT_SCALE[7]
    return FONT_SCALE[n_int]


# Canonical height/width panel aspect ratio registry
PANEL_ASPECT: dict[str, float] = {
    "heatmap": 1.00,
    "corr_heatmap": 1.00,
    "pca": 1.00,
    "rda": 1.00,
    "radar": 1.00,
    "confusion_matrix": 1.00,
    "mantel_correlation": 1.00,
    "manifold": 1.00,
    "spatial": 0.95,
    "volcano": 0.85,
    "auroc": 0.85,
    "roc": 0.85,
    "singlecell": 0.85,
    "trajectory": 0.85,
    "scatter": 0.78,
    "raincloud": 0.75,
    "forest": 0.75,
    "bubble": 0.75,
    "dotplot": 0.75,
    "image": 0.75,
    "violin": 0.72,
    "box": 0.72,
    "bar": 0.72,
    "line": 0.72,
    "ridge": 0.65,
    "kde": 0.65,
    "density": 0.65,
    "schematic": 0.65,
    "sankey": 0.50,
}

# Five pixel-verified Morandi / Top-Journal Editorial HEX palettes (single palette locked per study)
PALETTE_MORANDI_CLASSIC: dict[str, Any] = {
    "name": "Morandi_MultiOmics_Classic",
    "categorical": ["#4C6C9A", "#D88C9A", "#6BA7B7", "#A7C4A3", "#B9A7D6", "#E6C78B"],
    "categorical_ext": [
        "#4C6C9A", "#D88C9A", "#6BA7B7", "#A7C4A3", "#B9A7D6", "#E6C78B",
        "#7D9BC1", "#E6B2BC", "#93C2CD", "#C2D8BE", "#CFC2E4", "#F2E1B6",
    ],
    "diverging": ["#4C6C9A", "#A9C6DC", "#FAF8F6", "#E8B4BE", "#C45B72"],
    "sequential": ["#F6F8FA", "#B9D4DF", "#6BA7B7", "#345E78"],
    "accent": "#C45B72",
    "grey_ns": "#C8CCD0",
    "strip_bg": "#F4EFEA",
    "text": "#2B2D30",
}

PALETTE_BLUSH_LAVENDER: dict[str, Any] = {
    "name": "Editorial_Blush_Lavender",
    "categorical": ["#6D8BC3", "#D5697F", "#C7B8E6", "#F8B89E", "#F38A7E", "#D7D0E3", "#E7DFD8"],
    "categorical_ext": ["#6D8BC3", "#D5697F", "#C7B8E6", "#F8B89E", "#F38A7E", "#D7D0E3", "#E7DFD8"],
    "diverging": ["#6D8BC3", "#C2DAEE", "#FAF7F8", "#EEC4D7", "#D5697F"],
    "sequential": ["#FDF6F7", "#F3D6D0", "#F38A7E", "#A8425B"],
    "accent": "#C94A6A",
    "grey_ns": "#CFCBC7",
    "strip_bg": "#F4EFEA",
    "text": "#2B2A2E",
}

PALETTE_MINERAL_TEAL_AMBER: dict[str, Any] = {
    "name": "Mineral_Teal_Amber",
    "categorical": ["#3D6B6F", "#CD8776", "#6DAEB0", "#C39854", "#8E8AA4", "#A8D5CD"],
    "categorical_ext": ["#3D6B6F", "#CD8776", "#6DAEB0", "#C39854", "#8E8AA4", "#A8D5CD"],
    "diverging": ["#2E6660", "#91CBC3", "#F7F4EC", "#E6CC99", "#A67538"],
    "sequential": ["#EFF6F5", "#A9CDCA", "#54AFC0", "#2E595F"],
    "sequential_warm": ["#FBF1EC", "#F6D2C6", "#CD8776", "#8F3D2E"],
    "accent": "#B85A45",
    "grey_ns": "#C2C9C8",
    "strip_bg": "#F7F4EC",
    "text": "#242A2B",
}

PALETTE_BOTANICAL_NETWORK: dict[str, Any] = {
    "name": "Pastel_Botanical_Network",
    "categorical": ["#5A84B8", "#53B19C", "#9BBE53", "#EDBC89", "#E29A93", "#BE7992", "#9D96C9", "#C5D69E"],
    "categorical_ext": ["#5A84B8", "#53B19C", "#9BBE53", "#EDBC89", "#E29A93", "#BE7992", "#9D96C9", "#C5D69E"],
    "hull_pastel": ["#D8E6F3", "#D2ECE6", "#E5EFC8", "#F9E7D2", "#F5D9D5", "#ECD3DE", "#E2DFF0", "#EFECE2"],
    "diverging": ["#5A84B8", "#B5CDDD", "#F8F8F6", "#F2C9BE", "#C96A63"],
    "sequential": ["#F3F7EC", "#C5D69E", "#6FA05B", "#2E5B4C"],
    "accent": "#22252A",
    "grey_ns": "#C9CDD0",
    "strip_bg": "#EFECE2",
    "text": "#232629",
}

PALETTE_SCHEMATIC_SOFT: dict[str, Any] = {
    "name": "BioRender_Schematic_Soft",
    "cell_epithelial_tumor": "#E9B6BE",
    "cell_t_immune": "#BBD1E7",
    "cell_dc_myeloid": "#CFC7E8",
    "cell_stromal_fibro": "#C5DFC6",
    "cell_nk_metabolite": "#F3E19C",
    "bg_tint_warm": "#FDF2F2",
    "bg_tint_cool": "#F3F7FB",
    "receptor_accent": "#6D8BC3",
    "arrow_activate": "#3B6291",
    "arrow_inhibit": "#B85A6A",
    "stroke_soft": "#4A5568",
    "text": "#1E242B",
}

PALETTE_REGISTRY: dict[str, dict[str, Any]] = {
    "Morandi_MultiOmics_Classic": PALETTE_MORANDI_CLASSIC,
    "Editorial_Blush_Lavender": PALETTE_BLUSH_LAVENDER,
    "Mineral_Teal_Amber": PALETTE_MINERAL_TEAL_AMBER,
    "Pastel_Botanical_Network": PALETTE_BOTANICAL_NETWORK,
    "BioRender_Schematic_Soft": PALETTE_SCHEMATIC_SOFT,
}


def get_palette(palette_name: str = "Morandi_MultiOmics_Classic") -> dict[str, Any]:
    if palette_name not in PALETTE_REGISTRY:
        raise KeyError(f"Unknown palette {palette_name!r}; expected one of {sorted(PALETTE_REGISTRY)}")
    return PALETTE_REGISTRY[palette_name]


# Default active Morandi semantic aliases (zero harsh legacy primary triad; preserves v4.2 key aliases)
PAL_SEMANTIC: dict[str, str] = {
    "control_slate": "#4C6C9A",
    "case_rose": "#D88C9A",
    "down_teal": "#6BA7B7",
    "stromal_sage": "#A7C4A3",
    "myeloid_lavender": "#B9A7D6",
    "endo_sand": "#E6C78B",
    "protagonist_berry": "#C45B72",
    "ink_charcoal": "#2B2D30",
    "muted_slate": "#5E646C",
    "nonsig_grey": "#C8CCD0",
    "strip_warm": "#F4EFEA",
    "control_blue": "#4C6C9A",
    "accent_red": "#C45B72",
    "orthogonal_green": "#A7C4A3",
    "secondary_orange": "#E6C78B",
    "tertiary_purple": "#B9A7D6",
    "ink_black": "#2B2D30",
}
PAL_CATEGORICAL: list[str] = list(PALETTE_MORANDI_CLASSIC["categorical"])
PAL_DIVERGING: list[str] = list(PALETTE_MORANDI_CLASSIC["diverging"])
PAL_SEQUENTIAL: list[str] = list(PALETTE_MORANDI_CLASSIC["sequential"])


def load_figure_color_ledger(
    ledger_path: str | Path = "work/figure_color_ledger.json",
    default_palette: str = "Morandi_MultiOmics_Classic",
) -> dict[str, Any]:
    """Load study-locked cross-figure entity HEX map (prevents cross-figure semantic color flips)."""
    default_entities: dict[str, str] = {
        "Normal": "#4C6C9A",
        "Control": "#4C6C9A",
        "Tumor": "#D88C9A",
        "Case": "#D88C9A",
        "Down": "#6BA7B7",
        "Up": "#D88C9A",
        "Epithelial": "#D88C9A",
        "Malignant": "#C45B72",
        "Stromal": "#A7C4A3",
        "Fibroblast": "#A7C4A3",
        "CAF": "#A7C4A3",
        "Immune": "#B9A7D6",
        "Myeloid": "#B9A7D6",
        "Lymphoid": "#6BA7B7",
        "Endothelial": "#E6C78B",
        "Protagonist": "#C45B72",
        "NonSig": "#C8CCD0",
    }
    p = Path(ledger_path) if ledger_path else None
    if p is not None and p.is_file():
        raw = json.loads(p.read_text(encoding="utf-8"))
        pal_name = str(raw.get("palette_name") or default_palette)
        if pal_name not in PALETTE_REGISTRY:
            pal_name = default_palette
        ent = dict(default_entities)
        if isinstance(raw.get("entities"), Mapping):
            for k, v in raw["entities"].items():
                ent[str(k)] = str(v)
        return {
            "palette_name": pal_name,
            "palette": get_palette(pal_name),
            "entities": ent,
            "source": str(p.resolve()),
        }
    return {
        "palette_name": default_palette,
        "palette": get_palette(default_palette),
        "entities": default_entities,
        "source": "default",
    }


def apply_top_journal_style(
    n_panels: int = 4,
    palette_name: str = "Morandi_MultiOmics_Classic",
) -> dict[str, Any]:
    """Apply strict typography hierarchy (title bold > axis.title > tick >= 5.0 pt) & clean print rcParams."""
    pal = get_palette(palette_name)
    ink = str(pal.get("text") or "#2B2D30")
    rel = get_font_scale(n_panels) / 1.10
    title_pt = max(8.2, round(8.6 * rel, 2))
    axis_pt = max(7.5, round(7.6 * rel, 2))
    tick_pt = max(5.6, round(6.5 * rel, 2))
    legend_t_pt = max(6.4, round(6.8 * rel, 2))
    legend_pt = max(5.6, round(6.3 * rel, 2))

    # GLYPH RULE: Windows arial.ttf lacks Unicode subscripts (U+2080..U+2089) and U+207A/U+207B.
    # Never emit raw UTF-8 subscript digits or superscript +/- on Arial text artists; use compliant-floor
    # mathtext (parent >= 7.5 pt so 0.7x sub/superscript >= 5.25 pt), DejaVu Sans, or clean scientific notation.
    mpl.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["Arial", "DejaVu Sans", "Liberation Sans", "Helvetica"],
            "mathtext.fontset": "custom",
            "mathtext.rm": "Arial",
            "mathtext.sf": "Arial",
            "mathtext.it": "Arial:italic",
            "mathtext.bf": "Arial:bold",
            "mathtext.default": "regular",
            "font.size": tick_pt,
            "axes.titlesize": title_pt,
            "axes.titleweight": "bold",
            "axes.titlepad": 5.0,
            "axes.labelsize": axis_pt,
            "axes.labelweight": "regular",
            "xtick.labelsize": tick_pt,
            "ytick.labelsize": tick_pt,
            "legend.fontsize": legend_pt,
            "legend.title_fontsize": legend_t_pt,
            "legend.frameon": False,
            "axes.linewidth": 0.55,
            "xtick.major.width": 0.55,
            "ytick.major.width": 0.55,
            "xtick.minor.width": 0.45,
            "ytick.minor.width": 0.45,
            "xtick.major.size": 2.2,
            "ytick.major.size": 2.2,
            "xtick.direction": "out",
            "ytick.direction": "out",
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.edgecolor": ink,
            "axes.labelcolor": ink,
            "xtick.color": ink,
            "ytick.color": ink,
            "text.color": ink,
            "axes.grid": False,
            "figure.facecolor": "white",
            "axes.facecolor": "white",
            "savefig.facecolor": "white",
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "svg.fonttype": "none",
        }
    )
    return pal


# Initialize default 4-panel Morandi editorial styling at import time
apply_top_journal_style(n_panels=4, palette_name="Morandi_MultiOmics_Classic")


def mm_to_in(mm_val: float) -> float:
    return float(mm_val) / 25.4


def tag_panel(
    ax: Any,
    letter: str,
    x_pt: float = -10.0,
    y_pt: float = 6.0,
    case: str = "lower",
    fontsize: float = 9.4,
    color: str = "#2B2D30",
) -> Any:
    """Place a fixed physical-pt panel label via ScaledTranslation (aligns cleanly across asymmetric Hero grids)."""
    lbl = letter.upper() if str(case).lower().startswith("up") else letter.lower()
    offset = ScaledTranslation(float(x_pt) / 72.0, float(y_pt) / 72.0, ax.figure.dpi_scale_trans)
    return ax.text(
        0.0,
        1.0,
        lbl,
        transform=ax.transAxes + offset,
        fontsize=float(fontsize),
        fontweight="bold",
        va="bottom",
        ha="right" if x_pt < 0 else "left",
        color=color,
    )


def format_p_unicode(p_val: float, prefix: str = "P") -> str:
    """Format exact two-sided P value in clean Arial-native scientific notation (zero mathtext shrink)."""
    p_safe = max(float(p_val), 1e-300)
    if p_safe < 1e-4:
        return f"{prefix} = {p_safe:.2e}"
    return f"{prefix} = {p_safe:.4f}"


def sanitize_display_label(text: str) -> str:
    """Replace raw code tokens (->, +/-, <=, >=, underscores) with clean publication typography."""
    s = str(text)
    s = re.sub(r"\s*->\s*", " \u2192 ", s)
    s = s.replace("+/-", "\u00b1").replace("<=", "\u2264").replace(">=", "\u2265")
    s = re.sub(r"_+", " ", s)
    return s.strip()


def _measure_ax_ylab_gap_pt(ax: Any, renderer: Any, width_pt: float, fig_w_px: float) -> tuple[float, float, float]:
    """Measure empty horizontal gap (pt) between y-axis title right edge and y-tick labels / left spine."""
    px_to_pt = width_pt / max(fig_w_px, 1e-6)
    ax_bb = ax.get_window_extent(renderer=renderer)
    spine_left_px = float(ax_bb.x0)

    ylab = ax.yaxis.label
    if not ylab.get_visible() or not (ylab.get_text() or "").strip():
        return 0.0, 0.0, 0.0
    ylab_bb = ylab.get_window_extent(renderer=renderer)
    raw_gap_pt = max(0.0, (spine_left_px - float(ylab_bb.x1)) * px_to_pt)

    tick_lefts: list[float] = []
    for tick in ax.get_yticklabels():
        if tick.get_visible() and (tick.get_text() or "").strip():
            tbb = tick.get_window_extent(renderer=renderer)
            if tbb.width > 0:
                tick_lefts.append(float(tbb.x0))
    if tick_lefts:
        ticks_left_px = min(tick_lefts)
        own_tick_w_pt = max(0.0, (spine_left_px - ticks_left_px) * px_to_pt)
        drift_gap_pt = max(0.0, (ticks_left_px - float(ylab_bb.x1)) * px_to_pt)
    else:
        own_tick_w_pt = 0.0
        drift_gap_pt = raw_gap_pt
    return round(drift_gap_pt, 2), round(raw_gap_pt, 2), round(own_tick_w_pt, 2)


def write_matplotlib_panel_layout(
    fig: Any,
    out_json: str | Path,
    *,
    axes: Sequence[Any] | None = None,
    panel_ids: Mapping[Any, str] | Sequence[str] | None = None,
    row_groups: Sequence[Any] | None = None,
    column_groups: Sequence[Any] | None = None,
    exclude_axes: Sequence[Any] = (),
    exemptions: Sequence[Mapping[str, Any]] = (),
) -> dict[str, Any]:
    """Measure final Matplotlib panel rectangles & y-title drift in physical pt/mm and write atomic JSON manifest."""
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    w_in, h_in = (float(v) for v in fig.get_size_inches())
    width_pt, height_pt = w_in * 72.0, h_in * 72.0
    w_mm, h_mm = w_in * 25.4, h_in * 25.4
    fig_w_px = float(fig.bbox.width)

    excluded = {id(ax) for ax in exclude_axes}
    candidates = list(axes) if axes is not None else list(fig.axes)
    selected: list[Any] = []
    seen_cells: set[tuple[int, int, int]] = set()
    for ax in candidates:
        if id(ax) in excluded or not ax.get_visible():
            continue
        if str(ax.get_label() or "").startswith("<colorbar"):
            continue
        sp = getattr(ax, "get_subplotspec", lambda: None)()
        if sp is not None and panel_ids is None:
            key = (id(sp.get_gridspec()), int(sp.num1), int(sp.num2))
            if key in seen_cells:
                continue
            seen_cells.add(key)
        selected.append(ax)

    if isinstance(panel_ids, Mapping):
        ids = [str(panel_ids.get(ax) or chr(ord("a") + i)) for i, ax in enumerate(selected)]
    elif panel_ids is not None:
        ids = [str(v) for v in panel_ids]
        if len(ids) != len(selected):
            raise ValueError("panel_ids length must match selected Matplotlib axes")
    else:
        ids = []
        for idx, ax in enumerate(selected):
            cand = str(ax.get_gid() or ax.get_label() or "").strip()
            ids.append(cand if cand and not cand.startswith("<") else chr(ord("a") + (idx % 26)))

    grid_ids: dict[int, str] = {}
    panels: list[dict[str, Any]] = []
    for ax, pid in zip(selected, ids):
        pos = ax.get_position(original=False)
        l_pt = round(float(pos.x0 * width_pt), 3)
        b_pt = round(float(pos.y0 * height_pt), 3)
        r_pt = round(float(pos.x1 * width_pt), 3)
        t_pt = round(float(pos.y1 * height_pt), 3)
        drift_pt, raw_ylab_pt, own_tick_pt = _measure_ax_ylab_gap_pt(ax, renderer, width_pt, fig_w_px)
        entry: dict[str, Any] = {
            "id": pid,
            "bbox_pt": [l_pt, b_pt, r_pt, t_pt],
            "left_pt": l_pt,
            "right_pt": r_pt,
            "top_pt": t_pt,
            "bottom_pt": b_pt,
            "width_mm": round((r_pt - l_pt) * 25.4 / 72.0, 2),
            "height_mm": round((t_pt - b_pt) * 25.4 / 72.0, 2),
            "axis_title_to_spine_pt": drift_pt,
            "raw_ylab_to_spine_pt": raw_ylab_pt,
            "own_yaxis_tick_width_pt": own_tick_pt,
        }
        sp = getattr(ax, "get_subplotspec", lambda: None)()
        if sp is not None:
            gs = sp.get_gridspec()
            gk = id(gs)
            if gk not in grid_ids:
                grid_ids[gk] = f"matplotlib-grid-{len(grid_ids) + 1}"
            entry.update(
                {
                    "grid_id": grid_ids[gk],
                    "row_start": int(sp.rowspan.start),
                    "row_stop": int(sp.rowspan.stop),
                    "col_start": int(sp.colspan.start),
                    "col_stop": int(sp.colspan.stop),
                }
            )
        panels.append(entry)

    manifest: dict[str, Any] = {
        "schema_version": 1,
        "backend": "python-matplotlib",
        "width_mm": round(w_mm, 3),
        "height_mm": round(h_mm, 3),
        "figure": {
            "width_pt": round(width_pt, 3),
            "height_pt": round(height_pt, 3),
            "width_mm": round(w_mm, 3),
            "height_mm": round(h_mm, 3),
        },
        "panels": panels,
        "exemptions": [dict(e) for e in exemptions],
    }
    if row_groups is not None:
        manifest["row_groups"] = list(row_groups)
    if column_groups is not None:
        manifest["column_groups"] = list(column_groups)

    out_path = Path(out_json)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fd, tmp_name = tempfile.mkstemp(prefix=f".{out_path.name}.", suffix=".tmp", dir=out_path.parent)
    tmp_path = Path(tmp_name)
    try:
        with os.fdopen(fd, "w", encoding="utf-8") as fh:
            json.dump(manifest, fh, indent=2, ensure_ascii=False)
            fh.write("\n")
        tmp_path.replace(out_path)
    except Exception:
        tmp_path.unlink(missing_ok=True)
        raise
    return manifest


def require_matplotlib_panel_alignment(
    fig: Any,
    exemptions: Sequence[dict[str, Any]] | None = None,
    exclude_axes: Sequence[Any] = (),
    layout_json: str | Path | None = None,
) -> dict[str, Any]:
    """Self-contained panel-layout manifest writer and physical-pt alignment guard (zero external imports)."""
    if layout_json is not None:
        manifest = write_matplotlib_panel_layout(fig, layout_json, exclude_axes=exclude_axes, exemptions=exemptions or [])
    else:
        fig.canvas.draw()
        return {"ready": True, "panels": []}
    panels = manifest.get("panels", [])
    for p in panels:
        if float(p["width_mm"]) < MIN_PANEL_WIDTH_MM:
            raise RuntimeError(f"Panel {p['id']} width {p['width_mm']:.2f} mm < {MIN_PANEL_WIDTH_MM:.1f} mm")
        if float(p["axis_title_to_spine_pt"]) > 18.0:
            raise RuntimeError(f"Panel {p['id']} y-title gap {p['axis_title_to_spine_pt']:.2f} pt > 18.0 pt")
    by_row: dict[tuple[int, int], list[dict[str, Any]]] = {}
    by_col: dict[tuple[int, int], list[dict[str, Any]]] = {}
    for p in panels:
        by_row.setdefault((int(p["row_start"]), int(p["row_stop"])), []).append(p)
        by_col.setdefault((int(p["col_start"]), int(p["col_stop"])), []).append(p)
    for grp in by_row.values():
        if len(grp) > 1:
            if max(float(p["top_pt"]) for p in grp) - min(float(p["top_pt"]) for p in grp) > 1.5:
                raise RuntimeError("Row top-edge spread exceeds 1.5 pt")
            if max(float(p["bottom_pt"]) for p in grp) - min(float(p["bottom_pt"]) for p in grp) > 1.5:
                raise RuntimeError("Row bottom-edge spread exceeds 1.5 pt")
    for grp in by_col.values():
        if len(grp) > 1:
            if max(float(p["left_pt"]) for p in grp) - min(float(p["left_pt"]) for p in grp) > 1.5:
                raise RuntimeError("Column left-edge spread exceeds 1.5 pt")
            if max(float(p["right_pt"]) for p in grp) - min(float(p["right_pt"]) for p in grp) > 1.5:
                raise RuntimeError("Column right-edge spread exceeds 1.5 pt")
    return {"ready": True, "panel_count": len(panels)}


def _assert_no_arial_tofu_texts(fig: Any) -> None:
    """Block U+FFFD and Arial-unsupported Unicode sub/superscripts (U+2080..U+209C, U+207A..U+207F) before export."""
    for txt_artist in fig.findobj(mpl.text.Text):
        s = txt_artist.get_text() or ""
        if not s:
            continue
        fam = ",".join(txt_artist.get_fontfamily() or []).lower()
        uses_arial = ("arial" in fam) or ("sans-serif" in fam and "dejavu" not in fam)
        for ch in s:
            cp = ord(ch)
            if cp in {0xFFFD, 0xFFFE, 0xFFFF}:
                raise ValueError(f"Replacement character U+{cp:04X} found in figure text: {s!r}")
            if uses_arial and ((0x207A <= cp <= 0x207F) or (0x2080 <= cp <= 0x209C)):
                raise ValueError(
                    f"Arial lacks glyph U+{cp:04X} ({ch!r}) in {s!r}; use >=7.5pt mathtext or fontfamily='DejaVu Sans'"
                )


def save_publication_figure(
    fig: Any,
    out_stem: str | Path,
    dpi: int = 600,
    exemptions: Sequence[dict[str, Any]] | None = None,
    exclude_axes: Sequence[Any] = (),
    write_layout: bool = True,
) -> list[Path]:
    _assert_no_arial_tofu_texts(fig)
    stem = Path(out_stem)
    stem.parent.mkdir(parents=True, exist_ok=True)
    layout_path = stem.with_suffix(".panel_layout.json") if write_layout else None
    require_matplotlib_panel_alignment(
        fig,
        exemptions=exemptions,
        exclude_axes=exclude_axes,
        layout_json=layout_path,
    )
    w_in = float(fig.get_figwidth())
    h_in = float(fig.get_figheight())
    eff_dpi = max(
        (math.ceil(w_in * float(dpi)) + 0.5) / w_in,
        (math.ceil(h_in * float(dpi)) + 0.5) / h_in,
    )
    outputs: list[Path] = []
    for ext in (".pdf", ".svg", ".png", ".tiff"):
        target = stem.with_suffix(ext)
        if ext in {".png", ".tiff"}:
            save_kw: dict[str, Any] = {"dpi": eff_dpi}
            if ext == ".tiff":
                save_kw["pil_kwargs"] = {"compression": "tiff_lzw"}
            fig.savefig(target, **save_kw)
        else:
            fig.savefig(target)
        outputs.append(target)
    if layout_path is not None:
        outputs.append(layout_path)
    return outputs
# === END COPY-VERBATIM HEADER ===

# =============================================================================
# Fig S2: Experimental TMEM16K Crystal Structures (5OC9 vs 6R65), Dual Ca2+ Pocket,
# AlphaFold Q9NW15 pLDDT + ClinVar SCAR10 Mapping & ANO1-ANO10 Ca2+-Pocket MSA
# Pure Python Matplotlib (0 subprocesses; embeds PyMOL 3.1.0 ray-traced PNGs)
# =============================================================================
import csv
import datetime as dt
import platform
import matplotlib.patheffects as pe
import numpy as np
from PIL import Image

width_mm = 180.0
height_mm = 156.0
STUDY_DIR = Path(__file__).resolve().parents[1]


def _project_world_to_px(xyz: np.ndarray, view: Sequence[float], fov_deg: float, w_px: int, h_px: int) -> tuple[float, float]:
    rot = np.asarray(view[0:9], dtype=float).reshape(3, 3)
    cam = np.asarray(view[9:12], dtype=float)
    orig = np.asarray(view[12:15], dtype=float)
    half_h = max(abs(float(cam[2])) * math.tan(math.radians(float(fov_deg) * 0.5)), 1e-6)
    half_w = half_h * (float(w_px) / float(h_px))
    cam_pt = (np.asarray(xyz, dtype=float) - orig) @ rot + cam
    u = (0.5 + 0.5 * (float(cam_pt[0]) / half_w)) * float(w_px)
    v = (0.5 - 0.5 * (float(cam_pt[1]) / half_h)) * float(h_px)
    return u, v


def _pad_img_to_aspect(img: np.ndarray, target_aspect: float) -> tuple[np.ndarray, int, int]:
    h, w, c = img.shape
    cur = float(w) / float(h)
    pad_l = pad_r = pad_t = pad_b = 0
    if cur < target_aspect:
        diff = max(0, int(round(h * target_aspect)) - w)
        pad_l = diff // 2; pad_r = diff - pad_l
    elif cur > target_aspect:
        diff = max(0, int(round(w / target_aspect)) - h)
        pad_t = diff // 2; pad_b = diff - pad_t
    if pad_l or pad_r or pad_t or pad_b:
        canvas = np.full((h + pad_t + pad_b, w + pad_l + pad_r, c), 255, dtype=img.dtype)
        canvas[pad_t : pad_t + h, pad_l : pad_l + w, :] = img
        return canvas, pad_l, pad_t
    return img, 0, 0


def _callout(ax: Any, u: float, v: float, lx: float, ly: float, label: str, col: str) -> None:
    ex = u + (lx - u) * 0.72
    ey = v + (ly - v) * 0.72
    ax.plot([u, ex], [v, ey], color="#5E646C", linewidth=0.52, zorder=4)
    ax.scatter([u], [v], s=5.5, color=col, zorder=5, linewidths=0.0)
    t = ax.text(lx, ly, label, fontsize=8.8, fontweight="bold", ha="center", va="center", color=col, zorder=6)
    t.set_path_effects([pe.withStroke(linewidth=2.0, foreground="white")])


def main() -> int:
    (STUDY_DIR / "output" / "figures").mkdir(parents=True, exist_ok=True)
    (STUDY_DIR / "output" / "logs").mkdir(parents=True, exist_ok=True)
    apply_top_journal_style(n_panels=6, palette_name="Morandi_MultiOmics_Classic")
    mpl.rcParams.update({
        "font.size": 8.8,
        "xtick.labelsize": 8.8,
        "ytick.labelsize": 8.8,
        "legend.fontsize": 8.8,
        "axes.labelsize": 9.0,
        "axes.titlesize": 9.4,
    })
    meta = json.loads((STUDY_DIR / "work/M_pymol/render_meta.json").read_text(encoding="utf-8"))
    st_sum = json.loads((STUDY_DIR / "work/M_pymol/structure_5oc9_6r65_summary.json").read_text(encoding="utf-8"))

    with (STUDY_DIR / "work/M_pymol/tmem16k_5oc9_6r65_af_profile.tsv").open("r", encoding="utf-8") as fh:
        prof_rows = list(csv.DictReader(fh, delimiter="\t"))
    with (STUDY_DIR / "output/tables/Table_S7A_TMEM16K_Ca2_Pocket_Geometry.tsv").open("r", encoding="utf-8") as fh:
        ca_rows = list(csv.DictReader(fh, delimiter="\t"))
    with (STUDY_DIR / "output/tables/Table_S7B_ClinVar_SCAR10_Structural_Mapping.tsv").open("r", encoding="utf-8") as fh:
        scar_rows = list(csv.DictReader(fh, delimiter="\t"))
    with (STUDY_DIR / "output/tables/Table_S7C_ANO_Family_Ca2_Pocket_MSA.tsv").open("r", encoding="utf-8") as fh:
        msa_rows = list(csv.DictReader(fh, delimiter="\t"))

    fig = plt.figure(figsize=(width_mm / 25.4, height_mm / 25.4))
    gs = fig.add_gridspec(2, 3, left=0.105, right=0.985, bottom=0.095, top=0.900, wspace=0.42, hspace=0.48)

    axes = [fig.add_subplot(gs[r, c]) for r in range(2) for c in range(3)]
    for ax, tag in zip(axes, ("a", "b", "c", "d", "e", "f")):
        ax.text(-0.18, 1.14, tag, transform=ax.transAxes, fontsize=10.0, fontweight="bold", va="top", ha="left", color="#2B2D30")

    # Panel a: PyMOL 3.1.0 Homodimer Superposition (5OC9 3.20 A + 6R65 3.50 A)
    ax_a = axes[0]
    v_ov = meta["views"]["homodimer_overview"]
    img_a = np.asarray(Image.open(Path(v_ov["out_png"]) if Path(v_ov["out_png"]).is_absolute() else STUDY_DIR / Path(v_ov["out_png"])).convert("RGB"))
    pos_a = ax_a.get_position()
    cell_asp_a = (pos_a.width * width_mm) / (pos_a.height * height_mm)
    pad_a, pl_a, pt_a = _pad_img_to_aspect(img_a, cell_asp_a)
    ax_a.imshow(pad_a, aspect="auto")
    ax_a.set_xticks([]); ax_a.set_yticks([])
    for sp in ax_a.spines.values():
        sp.set_visible(False)
    H_a, W_a = pad_a.shape[:2]
    for pk, lbl_s, lx_f, ly_f, col_s in [
        ("nterm", "Ferredoxin", 0.24, 0.87, "#7B68A6"),
        ("groove", "TM3\u2013TM6", 0.22, 0.14, "#C45B72"),
        ("pocket", "Calcium site", 0.76, 0.86, "#B07C28"),
        ("chainB", "Chain B", 0.78, 0.14, "#4C6C9A"),
    ]:
        if pk in v_ov["probe_coords"]:
            u, v = _project_world_to_px(np.array(v_ov["probe_coords"][pk]), v_ov["view"], v_ov["fov"], v_ov["width_px"], v_ov["height_px"])
            _callout(ax_a, u + pl_a, v + pt_a, lx_f * W_a, ly_f * H_a, lbl_s, col_s)
    ax_a.set_title("5OC9 (3.20 \u00c5) vs 6R65", fontsize=9.4, fontweight="bold", loc="left")
    ax_a.set_xlabel("Open-groove crystal forms", fontsize=9.0)

    # Panel b: Dual Ca2+ Pocket Zoom (CA 701 & CA 702 + acidic pentad)
    ax_b = axes[1]
    v_pk = meta["views"]["ca2_pocket_zoom"]
    img_b = np.asarray(Image.open(Path(v_pk["out_png"]) if Path(v_pk["out_png"]).is_absolute() else STUDY_DIR / Path(v_pk["out_png"])).convert("RGB"))
    pos_b = ax_b.get_position()
    cell_asp_b = (pos_b.width * width_mm) / (pos_b.height * height_mm)
    pad_b, pl_b, pt_b = _pad_img_to_aspect(img_b, cell_asp_b)
    ax_b.imshow(pad_b, aspect="auto")
    ax_b.set_xticks([]); ax_b.set_yticks([])
    for sp in ax_b.spines.values():
        sp.set_visible(False)
    H_b, W_b = pad_b.shape[:2]
    for pk, lbl_s, lx_f, ly_f, col_s in [
        ("ca701", "Ion 701", 0.19, 0.10, "#B07C28"),
        ("ca702", "Ion 702", 0.79, 0.11, "#B07C28"),
        ("e448", "E448", 0.18, 0.88, "#4C6C9A"),
        ("d533", "D533", 0.82, 0.88, "#3D6B6F"),
    ]:
        if pk in v_pk["probe_coords"]:
            u, v = _project_world_to_px(np.array(v_pk["probe_coords"][pk]), v_pk["view"], v_pk["fov"], v_pk["width_px"], v_pk["height_px"])
            _callout(ax_b, u + pl_b, v + pt_b, lx_f * W_b, ly_f * H_b, lbl_s, col_s)
    ax_b.set_title("Dual calcium pocket", fontsize=9.4, fontweight="bold", loc="left")
    ax_b.set_xlabel("5OC9 coordination cage", fontsize=9.0)

    # Panel c: Kabsch C-alpha displacement profile (generous upper headroom so legend never touches trace!)
    ax_c = axes[2]
    disp_pts = [(int(r["res_num"]), float(r["ca_displacement_5oc9_vs_6r65_A"])) for r in prof_rows if r["ca_displacement_5oc9_vs_6r65_A"] != "NA"]
    rx = np.array([p[0] for p in disp_pts], dtype=float)
    ry = np.array([p[1] for p in disp_pts], dtype=float)
    ax_c.fill_between(rx, 0.0, ry, color="#6BA7B7", alpha=0.22)
    ax_c.plot(rx, ry, color="#4C6C9A", linewidth=0.65)
    grv_m = (rx >= 354) & (rx <= 468)
    ax_c.plot(rx[grv_m], ry[grv_m], color="#C45B72", linewidth=0.85, label="TM3\u2013TM6")
    ax_c.axhline(st_sum["kabsch_chain_a_rmsd_A"], linestyle="--", color="#5E646C", linewidth=0.45, label=f"RMSD {st_sum['kabsch_chain_a_rmsd_A']:.2f} \u00c5")
    ax_c.set_ylim(0.0, float(np.max(ry)) * 1.72)
    ax_c.set_title("LCP vs VD C\u03b1 shift", fontsize=9.4, fontweight="bold", loc="left")
    ax_c.set_xlabel("Residue index", fontsize=9.0)
    ax_c.set_ylabel("C\u03b1 shift (\u00c5)", fontsize=9.0)
    ax_c.legend(frameon=False, fontsize=8.8, loc="upper left", handlelength=1.1)

    # Panel d: Dual Ca2+ heavy-atom coordination distances (generous right x-headroom for clean legend!)
    ax_d = axes[3]
    yi = np.arange(len(ca_rows), dtype=float)
    d701 = np.array([float(r["dist_5oc9_CA701_A"]) for r in ca_rows])
    d702 = np.array([float(r["dist_5oc9_CA702_A"]) for r in ca_rows])
    lbls_d = [f"{r['residue_label']}" for r in ca_rows]
    for idx_r in range(len(ca_rows)):
        ax_d.plot([min(d701[idx_r], d702[idx_r]), max(d701[idx_r], d702[idx_r])], [yi[idx_r], yi[idx_r]], color="#CFD5DC", linewidth=0.75)
    ax_d.scatter(d701, yi, color="#4C6C9A", s=16, label="701", zorder=3)
    ax_d.scatter(d702, yi, color="#C45B72", s=16, marker="^", label="702", zorder=3)
    ax_d.axvline(2.6, linestyle="--", color="#A7C4A3", linewidth=0.55)
    ax_d.set_yticks(yi)
    ax_d.set_yticklabels(lbls_d, fontsize=8.8)
    ax_d.set_xlim(1.8, 9.8)
    ax_d.set_ylim(-0.6, len(ca_rows) + 1.8)
    ax_d.set_title("Pocket O-distances", fontsize=9.4, fontweight="bold", loc="left")
    ax_d.set_xlabel("Distance (\u00c5)", fontsize=9.0)
    ax_d.set_ylabel("Coordinator", fontsize=9.0)
    ax_d.legend(frameon=False, fontsize=8.8, loc="upper right", ncol=2, handletextpad=0.3, columnspacing=0.6)

    # Panel e: AlphaFold Q9NW15 pLDDT confidence + ClinVar SCAR10 pathogenic missense sites
    ax_e = axes[4]
    af_pts = [(int(r["res_num"]), float(r["alphafold_q9nw15_plddt"])) for r in prof_rows if r["alphafold_q9nw15_plddt"] != "NA"]
    ax_x = np.array([p[0] for p in af_pts], dtype=float)
    ax_y = np.array([p[1] for p in af_pts], dtype=float)
    ax_e.plot(ax_x, ax_y, color="#4C6C9A", linewidth=0.60, label="Q9NW15")
    ax_e.axhline(70.0, linestyle=":", color="#8C949E", linewidth=0.45)
    if scar_rows:
        sx = [float(r["res_num"]) for r in scar_rows if r["alphafold_plddt"] != "NA"]
        sy = [float(r["alphafold_plddt"]) for r in scar_rows if r["alphafold_plddt"] != "NA"]
        ax_e.plot(sx, sy, linestyle="none", marker="o", markersize=4.2, color="#C45B72", zorder=4, label="Mapped VUS")
    ax_e.set_ylim(10, 104)
    ax_e.set_yticks([20, 40, 60, 80, 100])
    ax_e.set_title("pLDDT & ClinVar sites", fontsize=9.4, fontweight="bold", loc="left")
    ax_e.set_xlabel("Residue (1\u2013660)", fontsize=9.0)
    ax_e.set_ylabel("pLDDT score", fontsize=9.0)
    ax_e.legend(frameon=False, fontsize=8.8, loc="lower right", ncol=1, handlelength=1.2, handletextpad=0.5)

    # Panel f: ANO1-ANO10 Ca2+-pocket acidic coordinator conservation dot-matrix
    ax_f = axes[5]
    cols_k = ["pos444_eq", "pos448_eq", "pos497_eq", "pos500_eq", "pos529_eq", "pos533_eq"]
    col_hdrs = ["444", "448", "497", "500", "529", "533"]
    n_par = len(msa_rows)
    xs_f, ys_f, cs_f, tx_f = [], [], [], []
    for r_i, row in enumerate(msa_rows):
        y_pos = float(n_par - 1 - r_i)
        for c_i, ck in enumerate(cols_k):
            aa = str(row[ck])
            xs_f.append(float(c_i))
            ys_f.append(y_pos)
            tx_f.append(aa)
            cs_f.append("#C45B72" if aa in ("D", "E") else ("#6BA7B7" if aa in ("N", "Q") else "#D5DAE0"))
    ax_f.scatter(xs_f, ys_f, c=cs_f, marker="s", s=132, edgecolors="#2B2D30", linewidths=0.25, zorder=2)
    for xv, yv, tv, cv in zip(xs_f, ys_f, tx_f, cs_f):
        ax_f.text(xv, yv, tv, ha="center", va="center", fontsize=8.8, fontweight="bold",
                  color="white" if cv == "#C45B72" else "#2B2D30", zorder=3)
    ax_f.set_xticks(range(len(col_hdrs)))
    ax_f.set_xticklabels(col_hdrs, fontsize=8.8)
    ax_f.set_yticks(range(n_par))
    ax_f.set_yticklabels([msa_rows[n_par - 1 - i]["gene_symbol"] for i in range(n_par)], fontsize=8.8, fontstyle="italic")
    ax_f.set_xlim(-0.65, len(col_hdrs) - 0.35)
    ax_f.set_ylim(-0.65, n_par - 0.35)
    ax_f.set_title("ANO1\u201310 pocket motif", fontsize=9.4, fontweight="bold", loc="left")
    ax_f.set_xlabel("Coordinator site", fontsize=9.0)
    ax_f.set_ylabel("Paralog", fontsize=9.0)

    out_stem = STUDY_DIR / "output/figures/FigS2_TMEM16K_5OC9_6R65_SCAR10_Structure"
    save_publication_figure(fig, out_stem, dpi=600)
    plt.close(fig)

    log_p = STUDY_DIR / "output/logs/08b_compose_figs2_structure_5oc9_6r65.sessionInfo.txt"
    log_p.parent.mkdir(parents=True, exist_ok=True)
    log_p.write_text(
        f"Script: 08b_compose_figs2_structure_5oc9_6r65.py\n"
        f"UTC: {dt.datetime.now(dt.timezone.utc).isoformat()}\n"
        f"Python: {sys.version.splitlines()[0]}\n"
        f"Platform: {platform.platform()}\n"
        f"Packages: numpy=={np.__version__}, matplotlib=={mpl.__version__}\n",
        encoding="utf-8",
    )
    print("FIGS2_RENDER_OK")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
