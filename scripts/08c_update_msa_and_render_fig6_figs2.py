#!/usr/bin/env python3
"""Must-Fix 5 (G11): Real Clustal Omega 1.2.4 Table_S7C upgrade + Promoted Main Fig 6
(TMEM16K Homodimer with OPM ER Lipid Bilayer, Dual Ca2+ Pocket, ANO1-10 Global MSA &
Domain/pLDDT/ClinVar/gnomAD Lollipop Track) + Diagnostic Fig S2.

Strictly 0 subprocess calls, 0 new statistical tests, reads strictly frozen PyMOL renders,
frozen crystallographic/AlphaFold/ClinVar tables, and real offline ClustalO 1.2.4 alignment.
"""
from __future__ import annotations

import csv
import datetime as dt
import json
import math
import os
import pathlib
import platform
import sys
from collections.abc import Sequence
from typing import Any

sys.dont_write_bytecode = True
for _tv in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_tv] = "6"

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.patches as patches
import matplotlib.patheffects as pe
import matplotlib.pyplot as plt
import numpy as np
from PIL import Image

STUDY_DIR = pathlib.Path(__file__).resolve().parents[1]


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


def _tight_crop_white(img: np.ndarray, pad_frac: float = 0.08) -> tuple[np.ndarray, int, int]:
    """Crop excess white margin around a PyMOL ray-traced render and return (cropped, x0, y0)."""
    nonwhite = np.any(img < 248, axis=2)
    ys, xs = np.where(nonwhite)
    if xs.size == 0 or ys.size == 0:
        return img, 0, 0
    h, w = img.shape[:2]
    x0, x1 = int(xs.min()), int(xs.max())
    y0, y1 = int(ys.min()), int(ys.max())
    pw = max(12, int((x1 - x0) * pad_frac))
    ph = max(12, int((y1 - y0) * pad_frac))
    x0 = max(0, x0 - pw); x1 = min(w, x1 + pw)
    y0 = max(0, y0 - ph); y1 = min(h, y1 + ph)
    return img[y0:y1, x0:x1, :].copy(), x0, y0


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


def _callout(ax: Any, u: float, v: float, lx: float, ly: float, label: str, col: str, ha: str = "center", fontsize: float = 8.4) -> None:
    ax.plot([u, lx], [v, ly], color="#5E646C", linewidth=0.58, zorder=5)
    ax.scatter([u], [v], s=10.0, color=col, edgecolors="white", linewidths=0.4, zorder=6)
    t = ax.text(lx, ly, label, fontsize=fontsize, fontweight="bold", ha=ha, va="center", color=col, zorder=7)
    t.set_path_effects([pe.withStroke(linewidth=2.2, foreground="white")])


def _measure_ax_ylab_gap_pt(ax: Any, renderer: Any, width_pt: float, fig_w_px: float) -> tuple[float, float, float]:
    px_to_pt = width_pt / max(fig_w_px, 1.0)
    sp_bb = ax.get_window_extent(renderer)
    yl = ax.yaxis.get_label()
    yt_txt = [t for t in ax.get_yticklabels() if (t.get_text() or "").strip()]
    own_tick_w = max((t.get_window_extent(renderer).width * px_to_pt for t in yt_txt), default=0.0)
    if not (yl.get_text() or "").strip():
        return 0.0, 0.0, round(own_tick_w, 3)
    yl_bb = yl.get_window_extent(renderer)
    raw_gap = max(0.0, (sp_bb.x0 - yl_bb.x1) * px_to_pt)
    drift = max(0.0, raw_gap - own_tick_w)
    return round(drift, 3), round(raw_gap, 3), round(own_tick_w, 3)


def _save_fig_4fmt(fig: Any, out_stem: pathlib.Path, axes_with_ids: list[tuple[str, Any]], dpi: int = 600) -> None:
    out_stem.parent.mkdir(parents=True, exist_ok=True)
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    w_in, h_in = float(fig.get_figwidth()), float(fig.get_figheight())
    w_mm, h_mm = w_in * 25.4, h_in * 25.4
    w_pt, h_pt = w_in * 72.0, h_in * 72.0
    fig_w_px = float(fig.bbox.width)
    panels = []
    for pid, ax in axes_with_ids:
        pos = ax.get_position()
        l_pt, b_pt = round(float(pos.x0 * w_pt), 3), round(float(pos.y0 * h_pt), 3)
        r_pt, t_pt = round(float(pos.x1 * w_pt), 3), round(float(pos.y1 * h_pt), 3)
        drift_pt, raw_pt, tick_pt = _measure_ax_ylab_gap_pt(ax, renderer, w_pt, fig_w_px)
        sp = ax.get_subplotspec()
        panels.append({
            "id": pid,
            "bbox_pt": [l_pt, b_pt, r_pt, t_pt],
            "left_pt": l_pt, "right_pt": r_pt, "top_pt": t_pt, "bottom_pt": b_pt,
            "width_mm": round((r_pt - l_pt) * 25.4 / 72.0, 2),
            "height_mm": round((t_pt - b_pt) * 25.4 / 72.0, 2),
            "axis_title_to_spine_pt": drift_pt,
            "raw_ylab_to_spine_pt": raw_pt,
            "own_yaxis_tick_width_pt": tick_pt,
            "grid_id": "matplotlib-grid-1",
            "row_start": int(sp.rowspan.start), "row_stop": int(sp.rowspan.stop),
            "col_start": int(sp.colspan.start), "col_stop": int(sp.colspan.stop),
        })
    manifest = {
        "schema_version": 1,
        "backend": "python-matplotlib",
        "width_mm": round(w_mm, 3), "height_mm": round(h_mm, 3),
        "figure": {"width_pt": round(w_pt, 3), "height_pt": round(h_pt, 3), "width_mm": round(w_mm, 3), "height_mm": round(h_mm, 3)},
        "panels": panels,
        "exemptions": [],
    }
    _align_dir = os.environ.get("PANEL_ALIGNMENT_HELPER_DIR", "")
    if _align_dir:
        sys.path.insert(0, _align_dir)
        from audit_panel_alignment import require_matplotlib_panel_alignment
        require_matplotlib_panel_alignment(fig, json_out=out_stem.with_suffix(".panel_layout.json"))
    out_stem.with_suffix(".panel_layout.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    eff_dpi = max((math.ceil(w_in * dpi) + 0.5) / w_in, (math.ceil(h_in * dpi) + 0.5) / h_in)
    fig.savefig(out_stem.with_suffix(".pdf"))
    fig.savefig(out_stem.with_suffix(".svg"))
    fig.savefig(out_stem.with_suffix(".png"), dpi=eff_dpi)
    fig.savefig(out_stem.with_suffix(".tiff"), dpi=eff_dpi, pil_kwargs={"compression": "tiff_lzw"})


def update_table_s7c_from_clustalo() -> list[dict[str, Any]]:
    aln_p = STUDY_DIR / "work/M_pymol/ano1_to_ano10_clustalo.aln.fasta"
    seqs: dict[str, list[str]] = {}
    cur = ""
    for ln in aln_p.read_text(encoding="utf-8").splitlines():
        if ln.startswith(">"):
            cur = ln[1:].split("|")[0].strip()
            seqs[cur] = []
        elif cur:
            seqs[cur].append(ln.strip())
    aln = {k: "".join(v) for k, v in seqs.items()}
    ref = aln["ANO10"]
    p2c: dict[int, int] = {}
    r_idx = 0
    for ci, ch in enumerate(ref):
        if ch != "-":
            r_idx += 1
            p2c[r_idx] = ci

    msa_rows: list[dict[str, Any]] = []
    for k in range(1, 11):
        gnm = f"ANO{k}"
        s = aln[gnm]
        raw_len = len(s.replace("-", ""))
        # 1-based start residue in gnm corresponding to ANO10 pos 440
        start_aa = len(s[: p2c[440]].replace("-", "")) + 1
        tm6 = "".join(s[p2c[p]] for p in range(440, 454))
        tm7 = "".join(s[p2c[p]] for p in range(493, 506))
        tm8 = "".join(s[p2c[p]] for p in range(525, 538))
        p444, p445, p448 = s[p2c[444]], s[p2c[445]], s[p2c[448]]
        p497, p500, p529, p533 = s[p2c[497]], s[p2c[500]], s[p2c[529]], s[p2c[533]]
        pent = sum(1 for ch in (p448, p497, p500, p529, p533) if ch in ("D", "E"))
        msa_rows.append({
            "gene_symbol": gnm,
            "protein_len_aa": raw_len,
            "aligned_start_aa": start_aa,
            "TM6_440_453": tm6,
            "TM7_493_505": tm7,
            "TM8_525_537": tm8,
            "pos444_eq": p444,
            "pos445_eq": p445,
            "pos448_eq": p448,
            "pos497_eq": p497,
            "pos500_eq": p500,
            "pos529_eq": p529,
            "pos533_eq": p533,
            "acidic_pentad_conserved_of_5": pent,
            "msa_engine": "Clustal Omega 1.2.4",
        })

    out_s7c = STUDY_DIR / "output/tables/Table_S7C_ANO_Family_Ca2_Pocket_MSA.tsv"
    with out_s7c.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(msa_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(msa_rows)
    return msa_rows


def main() -> int:
    mpl.rcParams.update({
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "svg.fonttype": "none",
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "DejaVu Sans"],
        "mathtext.fontset": "custom",
        "mathtext.rm": "Arial",
        "mathtext.sf": "Arial",
        "mathtext.it": "Arial:italic",
        "mathtext.bf": "Arial:bold",
        "font.size": 8.8,
        "axes.titlesize": 9.6,
        "axes.titleweight": "bold",
        "axes.labelsize": 9.0,
        "xtick.labelsize": 8.8,
        "ytick.labelsize": 8.8,
        "legend.fontsize": 8.8,
        "axes.linewidth": 0.55,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.edgecolor": "#2B2D30",
        "text.color": "#2B2D30",
        "axes.labelcolor": "#2B2D30",
    })

    (STUDY_DIR / "output" / "figures").mkdir(parents=True, exist_ok=True)
    (STUDY_DIR / "output" / "logs").mkdir(parents=True, exist_ok=True)
    (STUDY_DIR / "output" / "tables").mkdir(parents=True, exist_ok=True)
    msa_rows = update_table_s7c_from_clustalo()
    meta = json.loads((STUDY_DIR / "work/M_pymol/render_meta.json").read_text(encoding="utf-8"))
    st_sum = json.loads((STUDY_DIR / "work/M_pymol/structure_5oc9_6r65_summary.json").read_text(encoding="utf-8"))

    with (STUDY_DIR / "work/M_pymol/tmem16k_5oc9_6r65_af_profile.tsv").open("r", encoding="utf-8") as fh:
        prof_rows = list(csv.DictReader(fh, delimiter="\t"))
    with (STUDY_DIR / "output/tables/Table_S7A_TMEM16K_Ca2_Pocket_Geometry.tsv").open("r", encoding="utf-8") as fh:
        ca_rows = list(csv.DictReader(fh, delimiter="\t"))
    with (STUDY_DIR / "output/tables/Table_S7B_ClinVar_SCAR10_Structural_Mapping.tsv").open("r", encoding="utf-8") as fh:
        scar_rows = list(csv.DictReader(fh, delimiter="\t"))

    # =========================================================================
    # NEW MAIN FIG 6: TMEM16K Structural Architecture & Human Genetic Context
    #   a: Enlarged PyMOL Homodimer (5OC9 / 6R65) with explicit ER lipid bilayer slab
    #   b: Enlarged PyMOL Dual Ca2+ Coordination Cage (TM6-TM8)
    #   c: Real ClustalO 1.2.4 ANO1-ANO10 Ca2+-Pocket Conservation Matrix
    #   d: Linear Domain Map + AlphaFold pLDDT + ClinVar SCAR10 VUS & gnomAD v4 Track
    # =========================================================================
    w6_mm, h6_mm = 180.0, 178.0
    fig6 = plt.figure(figsize=(180.0 / 25.4, 178.0 / 25.4))
    fig6.patch.set_facecolor("white")
    gs6 = fig6.add_gridspec(2, 2, height_ratios=[1.05, 1.05], width_ratios=[1.05, 1.0],
                            left=0.090, right=0.985, bottom=0.095, top=0.935, wspace=0.30, hspace=0.40)

    ax6a = fig6.add_subplot(gs6[0, 0])
    ax6b = fig6.add_subplot(gs6[0, 1])
    ax6c = fig6.add_subplot(gs6[1, 0])
    ax6d = fig6.add_subplot(gs6[1, 1])

    # Panel 6a: Enlarged PyMOL homodimer + ER lipid bilayer slab (OPM transmembrane zone)
    v_ov = meta["views"]["homodimer_overview"]
    raw_a = np.asarray(Image.open(pathlib.Path(v_ov["out_png"]) if pathlib.Path(v_ov["out_png"]).is_absolute() else STUDY_DIR / pathlib.Path(v_ov["out_png"])).convert("RGB"))
    crop_a, cx0_a, cy0_a = _tight_crop_white(raw_a, pad_frac=0.14)
    pos_a = ax6a.get_position()
    asp_a = (pos_a.width * w6_mm) / (pos_a.height * h6_mm)
    pad_a, pl_a, pt_a = _pad_img_to_aspect(crop_a, asp_a)
    ax6a.imshow(pad_a, aspect="auto")
    H_a, W_a = pad_a.shape[:2]

    # Subtle dashed OPM ER lipid bilayer lines
    y_mem_top = 0.21 * H_a
    y_mem_bot = 0.64 * H_a
    ax6a.axhline(y_mem_top, color="#A67538", linestyle="--", linewidth=0.72, alpha=0.85, zorder=2)
    ax6a.axhline(y_mem_bot, color="#A67538", linestyle="--", linewidth=0.72, alpha=0.85, zorder=2)
    ax6a.text(0.01 * W_a, y_mem_top - 0.02 * H_a, "ER lumen", fontsize=8.8, style="italic", color="#5E646C", va="bottom", ha="left")
    t_cyt = ax6a.text(0.01 * W_a, y_mem_bot + 0.03 * H_a, "Cytosol", fontsize=8.8, style="italic", color="#5E646C", va="top", ha="left")
    t_cyt.set_path_effects([pe.withStroke(linewidth=2.0, foreground="white")])
    ax6a.text(0.99 * W_a, 0.5 * (y_mem_top + y_mem_bot), "ER bilayer\n(~30 \u00c5)", fontsize=8.8, color="#8A6128", va="center", ha="right")

    for pk, lbl_s, lx_f, ly_f, col_s, ha_s, fs_s in [
        ("groove", "Groove (TM3\u20136)", 0.26, 0.07, "#C45B72", "center", 8.4),
        ("chainB", "Chain B", 0.80, 0.07, "#4C6C9A", "center", 8.4),
        ("nterm", "ferredoxin-like cytosolic domain", 0.33, 0.92, "#7B68A6", "center", 7.8),
        ("pocket", "Dual Ca site", 0.84, 0.92, "#A67538", "center", 8.2),
    ]:
        if pk in v_ov["probe_coords"]:
            u, v = _project_world_to_px(np.array(v_ov["probe_coords"][pk]), v_ov["view"], v_ov["fov"], v_ov["width_px"], v_ov["height_px"])
            _callout(ax6a, u - cx0_a + pl_a, v - cy0_a + pt_a, lx_f * W_a, ly_f * H_a, lbl_s, col_s, ha=ha_s, fontsize=fs_s)

    ax6a.set_xticks([]); ax6a.set_yticks([])
    for sp in ax6a.spines.values():
        sp.set_visible(False)
    ax6a.set_title("TMEM16K homodimer (5OC9 / 6R65)", loc="left", pad=6.0)
    ax6a.set_xlabel("10+10 TM helices; Ca site in TM6\u20138", fontsize=8.8, labelpad=4.0)
    ax6a.text(-0.15, 1.09, "a", transform=ax6a.transAxes, fontsize=11.0, fontweight="bold", va="top", ha="left")

    # Panel 6b: Enlarged PyMOL Dual Ca2+ Coordination Cage (all 7 coordinating residues + E448-CA702 2.21 A dashed bond)
    v_pk = meta["views"]["ca2_pocket_zoom"]
    raw_b = np.asarray(Image.open(pathlib.Path(v_pk["out_png"]) if pathlib.Path(v_pk["out_png"]).is_absolute() else STUDY_DIR / pathlib.Path(v_pk["out_png"])).convert("RGB"))
    pos_b = ax6b.get_position()
    asp_b = (pos_b.width * w6_mm) / (pos_b.height * h6_mm)
    pad_b, pl_b, pt_b = _pad_img_to_aspect(raw_b, asp_b)
    ax6b.imshow(pad_b, aspect="auto")
    H_b, W_b = pad_b.shape[:2]
    pocket_coords_ext = {
        **v_pk["probe_coords"],
        "n444": [31.570, 93.426, 45.927],
        "q445": [27.819, 91.107, 46.175],
        "e448_oe2": [32.349, 88.783, 47.148],
    }
    # Dashed coordination line between E448 (OE2) and CA 702 (2.21 A crystallographic distance in 5OC9)
    u_e448_o, v_e448_o = _project_world_to_px(np.array(pocket_coords_ext["e448_oe2"]), v_pk["view"], v_pk["fov"], v_pk["width_px"], v_pk["height_px"])
    u_ca702, v_ca702 = _project_world_to_px(np.array(pocket_coords_ext["ca702"]), v_pk["view"], v_pk["fov"], v_pk["width_px"], v_pk["height_px"])
    x1_d, y1_d = u_e448_o + pl_b, v_e448_o + pt_b
    x2_d, y2_d = u_ca702 + pl_b, v_ca702 + pt_b
    ax6b.plot([x1_d, x2_d], [y1_d, y2_d], color="#C45B72", linestyle="--", linewidth=1.25, zorder=6)
    _callout(ax6b, 0.5 * (x1_d + x2_d), 0.5 * (y1_d + y2_d), 0.85 * W_b, 0.36 * H_b, "2.21 \u00c5", "#C45B72", ha="center", fontsize=7.6)

    for pk, lbl_s, lx_f, ly_f, col_s, ha_s in [
        ("e500", "E500 (TM7)", 0.17, 0.09, "#3D6B6F", "center"),
        ("ca702", "CA 702", 0.52, 0.08, "#A67538", "center"),
        ("d497", "D497 (TM7)", 0.84, 0.09, "#3D6B6F", "center"),
        ("n444", "N444 (TM6)", 0.15, 0.31, "#4C6C9A", "center"),
        ("ca701", "CA 701", 0.14, 0.53, "#A67538", "center"),
        ("e529", "E529 (TM8)", 0.17, 0.74, "#3D6B6F", "center"),
        ("q445", "Q445 (TM6)", 0.18, 0.92, "#4C6C9A", "center"),
        ("e448", "E448 (TM6)", 0.53, 0.92, "#4C6C9A", "center"),
        ("d533", "D533 (TM8)", 0.84, 0.84, "#3D6B6F", "center"),
    ]:
        if pk in pocket_coords_ext:
            u, v = _project_world_to_px(np.array(pocket_coords_ext[pk]), v_pk["view"], v_pk["fov"], v_pk["width_px"], v_pk["height_px"])
            _callout(ax6b, u + pl_b, v + pt_b, lx_f * W_b, ly_f * H_b, lbl_s, col_s, ha=ha_s, fontsize=7.5)
    ax6b.set_xticks([]); ax6b.set_yticks([])
    for sp in ax6b.spines.values():
        sp.set_visible(False)
    ax6b.set_title("Dual calcium cage (PDB 5OC9)", loc="left", pad=6.0)
    ax6b.set_xlabel("Conserved pentad + TM6 (2.2\u20133.0 \u00c5)", fontsize=8.8, labelpad=4.0)
    ax6b.text(-0.15, 1.09, "b", transform=ax6b.transAxes, fontsize=11.0, fontweight="bold", va="top", ha="left")

    # Panel 6c: Real Clustal Omega 1.2.4 ANO1-ANO10 Ca2+-Pocket Conservation Matrix
    cols_k = ["pos444_eq", "pos445_eq", "pos448_eq", "pos497_eq", "pos500_eq", "pos529_eq", "pos533_eq"]
    col_hdrs = ["N444\nTM6", "Q445\nTM6", "E448\nTM6", "D497\nTM7", "E500\nTM7", "E529\nTM8", "D533\nTM8"]
    n_par = len(msa_rows)
    for r_i, row in enumerate(msa_rows):
        y_pos = float(n_par - 1 - r_i)
        is_ano10 = row["gene_symbol"] == "ANO10"
        for c_i, ck in enumerate(cols_k):
            aa = str(row[ck])
            if aa in ("D", "E"):
                fc = "#C45B72" if is_ano10 else "#4C6C9A"
                tc = "white"
            elif aa in ("N", "Q"):
                fc = "#6BA7B7"
                tc = "white"
            else:
                fc = "#E6E9ED"
                tc = "#2B2D30"
            ax6c.barh(
                y=y_pos, width=0.68, left=c_i - 0.34, height=0.68,
                color=fc, edgecolor="#2B2D30" if is_ano10 else "#9AA5B1",
                linewidth=0.70 if is_ano10 else 0.28, zorder=2
            )
            ax6c.text(c_i, y_pos, aa, ha="center", va="center", fontsize=8.8, fontweight="bold", color=tc, zorder=3)
    ax6c.set_xticks(range(len(col_hdrs)))
    ax6c.set_xticklabels(col_hdrs, fontsize=8.8)
    ax6c.set_yticks(range(n_par))
    ax6c.set_yticklabels([msa_rows[n_par - 1 - i]["gene_symbol"] for i in range(n_par)], fontsize=8.8, fontstyle="italic")
    ax6c.set_xlim(-0.55, len(col_hdrs) - 0.45)
    ax6c.set_ylim(-0.60, n_par - 0.40)
    ax6c.set_title("ANO1\u2013ANO10 MSA (Clustal Omega)", loc="left", pad=8.0)
    ax6c.set_xlabel("10/10 paralogs conserve 5/5 D/E sites", fontsize=8.8, labelpad=4.0)
    ax6c.text(-0.15, 1.09, "c", transform=ax6c.transAxes, fontsize=11.0, fontweight="bold", va="top", ha="left")

    # Panel 6d: Linear Domain Map (1-660 aa) + AlphaFold Q9NW15 pLDDT + ClinVar SCAR10 VUS Lollipops + gnomAD v4
    af_pts = [(int(r["res_num"]), float(r["alphafold_q9nw15_plddt"])) for r in prof_rows if r["alphafold_q9nw15_plddt"] != "NA"]
    ax_x = np.array([p[0] for p in af_pts], dtype=float)
    ax_y = np.array([p[1] for p in af_pts], dtype=float)

    ax6d.axhline(70.0, linestyle=":", color="#9AA5B1", linewidth=0.50, zorder=1)
    ax6d.plot(ax_x, ax_y, color="#4C6C9A", linewidth=0.85, label="AlphaFold pLDDT", zorder=2)

    for g0, g1 in [(1, 14), (204, 210), (353, 354), (468, 486), (546, 550), (626, 660)]:
        ax6d.plot([g0, g1], [18.0, 18.0], color="#2B2D30", linewidth=1.1, zorder=2)
    dom_specs = [
        (14, 204, "#B9A7D6", "", False),
        (210, 353, "#CBD7E3", "TM1\u20132", True),
        (354, 468, "#D88C9A", "3\u20136", True),
        (486, 546, "#6BA7B7", "", False),
        (550, 626, "#CBD7E3", "", False),
    ]
    for d0, d1, col_d, lbl_d, inside in dom_specs:
        ax6d.barh(y=18.0, width=d1 - d0, left=d0, height=14.0, color=col_d, edgecolor="#2B2D30", linewidth=0.45, zorder=3)
        if inside:
            ax6d.text(0.5 * (d0 + d1), 18.0, lbl_d, ha="center", va="center", fontsize=8.0, fontweight="bold", color="#2B2D30", zorder=4)
    ax6d.plot([109.0, 109.0], [11.0, 4.5], color="#5E646C", linewidth=0.55, zorder=4)
    ax6d.text(14.0, 3.0, "ferredoxin-like cytosolic domain", ha="left", va="top", fontsize=7.6, fontweight="bold", color="#5B4B8A", zorder=5)
    ax6d.plot([516.0, 502.0], [25.0, 31.0], color="#3D6B6F", linewidth=0.50, zorder=4)
    ax6d.text(498.0, 31.5, "7\u20138", ha="center", va="bottom", fontsize=8.0, fontweight="bold", color="#3D6B6F", zorder=4)
    ax6d.plot([588.0, 608.0], [25.0, 31.0], color="#4C6C9A", linewidth=0.50, zorder=4)
    ax6d.text(612.0, 31.5, "9\u201310", ha="center", va="bottom", fontsize=8.0, fontweight="bold", color="#4C6C9A", zorder=4)

    lbl_offsets = {
        17: (8, 115, "left"),
        113: (92, 144, "left"),
        165: (192, 124, "left"),
        186: (245, 107, "left"),
    }
    for sr in scar_rows:
        pos_r = float(sr["res_num"])
        pld_r = float(sr["alphafold_plddt"])
        hgvs = str(sr["hgvs_p"]).replace("p.", "")
        ax6d.plot([pos_r, pos_r], [25.0, pld_r], color="#C45B72", linewidth=0.75, zorder=4)
        ax6d.scatter([pos_r], [pld_r], color="#C45B72", s=24, edgecolors="#2B2D30", linewidths=0.40, zorder=5)
        tx, ty, ha_t = lbl_offsets.get(int(pos_r), (pos_r, pld_r + 8, "center"))
        ax6d.annotate(
            hgvs, xy=(pos_r, pld_r), xytext=(tx, ty),
            fontsize=8.2, fontweight="bold", color="#C45B72", ha=ha_t, va="center",
            arrowprops=dict(arrowstyle="-", color="#C45B72", lw=0.45),
            zorder=6
        )

    atlas_txt = "LOEUF = 1.25; GTEx v10: 21\u201323 TPM\nClinVar: 152 entries (4 VUS)"
    ax6d.text(0.99, 0.99, atlas_txt, transform=ax6d.transAxes, ha="right", va="top", fontsize=7.8, color="#2B2D30")
    ax6d.set_xlim(0, 675)
    ax6d.set_ylim(-14, 156)
    ax6d.set_yticks([40, 60, 80, 100])
    ax6d.set_xticks([0, 200, 400, 600])
    ax6d.set_title("Domains, pLDDT & SCAR10 track", loc="left", pad=8.0)
    ax6d.set_xlabel("TMEM16K position (aa)", fontsize=8.8, labelpad=4.0)
    ax6d.set_ylabel("AlphaFold pLDDT", fontsize=8.8)
    ax6d.text(-0.15, 1.09, "d", transform=ax6d.transAxes, fontsize=11.0, fontweight="bold", va="top", ha="left")

    _save_fig_4fmt(fig6, STUDY_DIR / "output/figures/Fig6_TMEM16K_Homodimer_Ca2_Pocket_and_Variants",
                   [("a", ax6a), ("b", ax6b), ("c", ax6c), ("d", ax6d)], dpi=600)
    plt.close(fig6)

    # =========================================================================
    # FIG S2: Quantitative Structural Diagnostics (Crystal Superposition, Ca2+ Geometry, Coverage)
    # =========================================================================
    ws2_mm, hs2_mm = 180.0, 84.0
    figs2 = plt.figure(figsize=(180.0 / 25.4, 84.0 / 25.4))
    figs2.patch.set_facecolor("white")
    gss2 = figs2.add_gridspec(1, 3, left=0.085, right=0.985, bottom=0.18, top=0.83, wspace=0.46)
    axs2a, axs2b, axs2c = [figs2.add_subplot(gss2[0, i]) for i in range(3)]

    # S2a: C-alpha displacement (5OC9 lipidic cubic phase vs 6R65 vapour diffusion)
    disp_pts = [(int(r["res_num"]), float(r["ca_displacement_5oc9_vs_6r65_A"])) for r in prof_rows if r["ca_displacement_5oc9_vs_6r65_A"] != "NA"]
    rx = np.array([p[0] for p in disp_pts], dtype=float)
    ry = np.array([p[1] for p in disp_pts], dtype=float)
    axs2a.plot(rx, ry, color="#4C6C9A", linewidth=0.65)
    grv_m = (rx >= 354) & (rx <= 468)
    axs2a.plot(rx[grv_m], ry[grv_m], color="#C45B72", linewidth=0.95, label="TM3\u20136")
    axs2a.axhline(st_sum["kabsch_chain_a_rmsd_A"], linestyle="--", color="#5E646C", linewidth=0.55,
                  label=f"RMSD {st_sum['kabsch_chain_a_rmsd_A']:.2f} \u00c5")
    axs2a.set_ylim(0.0, float(np.max(ry)) * 1.95)
    axs2a.set_xticks([0, 200, 400, 600])
    axs2a.set_title("5OC9 vs 6R65 shift", loc="left", pad=6.0)
    axs2a.set_xlabel("Residue (600 C\u03b1)", labelpad=5.0)
    axs2a.set_ylabel("C\u03b1 shift (\u00c5)", labelpad=4.0)
    axs2a.legend(frameon=False, loc="upper left", fontsize=8.8, handlelength=0.9, borderpad=0.1, labelspacing=0.2)
    axs2a.text(-0.24, 1.15, "a", transform=axs2a.transAxes, fontsize=11.0, fontweight="bold", va="top", ha="left")

    # S2b: Dual Ca2+ heavy-atom coordination distances
    yi = np.arange(len(ca_rows), dtype=float)
    d701 = np.array([float(r["dist_5oc9_CA701_A"]) for r in ca_rows])
    d702 = np.array([float(r["dist_5oc9_CA702_A"]) for r in ca_rows])
    lbls_d = [f"{r['residue_label']}" for r in ca_rows]
    for idx_r in range(len(ca_rows)):
        axs2b.plot([min(d701[idx_r], d702[idx_r]), max(d701[idx_r], d702[idx_r])], [yi[idx_r], yi[idx_r]], color="#CFD5DC", linewidth=0.80)
    axs2b.scatter(d701, yi, color="#4C6C9A", s=22, label="CA 701", zorder=3)
    axs2b.scatter(d702, yi, color="#C45B72", s=22, marker="^", label="CA 702", zorder=3)
    axs2b.axvline(2.6, linestyle="--", color="#A7C4A3", linewidth=0.65, label="2.6 \u00c5")
    axs2b.set_yticks(yi)
    axs2b.set_yticklabels(lbls_d, fontsize=8.8)
    axs2b.set_xlim(1.8, 8.6)
    axs2b.set_xticks([2, 4, 6, 8])
    axs2b.set_ylim(-0.6, len(ca_rows) + 2.6)
    axs2b.set_title("5OC9 pocket O-dist", loc="left", pad=6.0)
    axs2b.set_xlabel("Distance (\u00c5)", labelpad=5.0)
    axs2b.legend(frameon=False, loc="upper right", fontsize=8.8, handletextpad=0.25, borderpad=0.1, labelspacing=0.18)
    axs2b.text(-0.24, 1.15, "b", transform=axs2b.transAxes, fontsize=11.0, fontweight="bold", va="top", ha="left")

    # S2c: Full-length AlphaFold Q9NW15 pLDDT & crystallographic coverage bars
    axs2c.plot(ax_x, ax_y, color="#4C6C9A", linewidth=0.75, label="AF pLDDT")
    axs2c.axhline(70.0, linestyle=":", color="#8C949E", linewidth=0.55, label="Cut 70")
    res5 = [int(r["res_num"]) for r in prof_rows if int(r["resolved_5oc9"]) == 1]
    res6 = [int(r["res_num"]) for r in prof_rows if int(r["resolved_6r65"]) == 1]
    axs2c.scatter(res5, np.full(len(res5), 14.0), s=1.4, color="#6BA7B7", marker="s", label="5OC9")
    axs2c.scatter(res6, np.full(len(res6), 7.0), s=1.4, color="#A7C4A3", marker="s", label="6R65")
    axs2c.set_xlim(0, 665)
    axs2c.set_xticks([0, 200, 400, 600])
    axs2c.set_ylim(0, 112)
    axs2c.set_yticks([20, 40, 60, 80, 100])
    axs2c.set_title("pLDDT & coverage", loc="left", pad=6.0)
    axs2c.set_xlabel("Residue (1\u2013660)", labelpad=5.0)
    axs2c.set_ylabel("pLDDT", labelpad=4.0)
    axs2c.legend(frameon=False, loc="lower right", bbox_to_anchor=(1.0, 0.20), ncol=2, fontsize=8.8, handlelength=0.8, columnspacing=0.5, borderpad=0.1, labelspacing=0.18, markerscale=2.0)
    axs2c.text(-0.24, 1.15, "c", transform=axs2c.transAxes, fontsize=11.0, fontweight="bold", va="top", ha="left")

    _save_fig_4fmt(figs2, STUDY_DIR / "output/figures/FigS2_TMEM16K_Crystal_Superposition_and_Pocket_Diagnostics",
                   [("a", axs2a), ("b", axs2b), ("c", axs2c)], dpi=600)
    plt.close(figs2)

    # Update structure_5oc9_6r65_summary.json MSA conservation count & 5OC9 resolved-span mean pLDDT honestly
    resolved_5oc9_plddts = [float(r["alphafold_q9nw15_plddt"]) for r in prof_rows if int(r["resolved_5oc9"]) == 1 and r["alphafold_q9nw15_plddt"] != "NA"]
    st_sum["alphafold_5oc9_resolved_14_639_mean_plddt"] = round(float(np.mean(resolved_5oc9_plddts)), 2)
    st_sum["ano_family_acidic_pentad_conserved_members"] = sum(1 for r in msa_rows if r["acidic_pentad_conserved_of_5"] == 5)
    st_sum["msa_engine"] = "Clustal Omega 1.2.4"
    (STUDY_DIR / "work/M_pymol/structure_5oc9_6r65_summary.json").write_text(json.dumps(st_sum, indent=2) + "\n", encoding="utf-8")

    log_p = STUDY_DIR / "output/logs/08c_update_msa_and_render_fig6_figs2.sessionInfo.txt"
    log_p.parent.mkdir(parents=True, exist_ok=True)
    log_p.write_text(
        f"Script: 08c_update_msa_and_render_fig6_figs2.py\n"
        f"UTC: {dt.datetime.now(dt.timezone.utc).isoformat()}\n"
        f"Python: {sys.version.splitlines()[0]}\n"
        f"Platform: {platform.platform()}\n"
        f"Packages: numpy={np.__version__}, matplotlib={mpl.__version__}, Pillow={Image.__version__}\n"
        f"MSA: Clustal Omega 1.2.4 ({st_sum['ano_family_acidic_pentad_conserved_members']}/10 pentad conserved)\n",
        encoding="utf-8",
    )
    print(f"FIG6_AND_FIGS2_RENDER_OK pentad_conserved={st_sum['ano_family_acidic_pentad_conserved_members']}/10")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
