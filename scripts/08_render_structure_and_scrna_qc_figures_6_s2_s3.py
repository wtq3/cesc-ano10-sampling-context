#!/usr/bin/env python3
"""
Render 160-mm-native Structural and Single-Cell QC Figures (Fig. 6, Supplementary Figs. S2 and S3).
Reads bundled tables from ./source_data/ and PyMOL renders from ./work/M_pymol/, writing outputs to ./output/figures/.
"""
from __future__ import annotations

import csv
import json
import math
import os
import shutil
import sys
from collections.abc import Sequence
from pathlib import Path
from typing import Any

for _tv in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_tv] = "6"

import matplotlib as mpl
mpl.use("Agg")
from matplotlib.colors import LinearSegmentedColormap
import matplotlib.patheffects as pe
import matplotlib.pyplot as plt
import numpy as np
from PIL import Image

sys.stdout.reconfigure(encoding="utf-8")

REPO_ROOT = Path(__file__).resolve().parent.parent
SRC_TBL = REPO_ROOT / "source_data"
PYMOL_DIR = REPO_ROOT / "work" / "M_pymol"
FIG_OUT = REPO_ROOT / "output" / "figures"
FIG_OUT.mkdir(parents=True, exist_ok=True)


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


def _callout(ax: Any, u: float, v: float, lx: float, ly: float, label: str, col: str, ha: str = "center", fontsize: float = 8.0) -> None:
    ax.plot([u, lx], [v, ly], color="#5E646C", linewidth=0.60, zorder=5)
    ax.scatter([u], [v], s=11.0, color=col, edgecolors="white", linewidths=0.45, zorder=6)
    t = ax.text(lx, ly, label, fontsize=fontsize, fontweight="bold", ha=ha, va="center", color=col, zorder=7)
    t.set_path_effects([pe.withStroke(linewidth=2.2, foreground="white")])


def save_4fmt(fig: Any, out_stem: Path, dpi: int = 600) -> None:
    out_stem.parent.mkdir(parents=True, exist_ok=True)
    w_in, h_in = float(fig.get_figwidth()), float(fig.get_figheight())
    eff_dpi = max((math.ceil(w_in * dpi) + 0.5) / w_in, (math.ceil(h_in * dpi) + 0.5) / h_in)
    fig.savefig(out_stem.with_suffix(".pdf"))
    fig.savefig(out_stem.with_suffix(".svg"))
    fig.savefig(out_stem.with_suffix(".png"), dpi=eff_dpi)
    fig.savefig(out_stem.with_suffix(".tiff"), dpi=eff_dpi, pil_kwargs={"compression": "tiff_lzw"})
    print(f"Rendered {out_stem.name}.{{pdf,svg,png,tiff}} ({dpi} DPI, {w_in*25.4:.1f}x{h_in*25.4:.1f} mm)")


def contiguous_segments(indices: list[int]) -> list[tuple[int, int]]:
    if not indices:
        return []
    s = sorted(indices)
    segs = []
    st = pv = s[0]
    for x in s[1:]:
        if x == pv + 1:
            pv = x
        else:
            segs.append((st, pv))
            st = pv = x
    segs.append((st, pv))
    return segs


def render_fig6_and_figs2() -> None:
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
        "font.size": 8.2,
        "axes.titlesize": 9.0,
        "axes.titleweight": "bold",
        "axes.labelsize": 8.4,
        "xtick.labelsize": 8.0,
        "ytick.labelsize": 8.0,
        "legend.fontsize": 7.8,
        "axes.linewidth": 0.55,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.edgecolor": "#2B2D30",
        "text.color": "#2B2D30",
        "axes.labelcolor": "#2B2D30",
    })

    pm_dir = PYMOL_DIR
    meta = json.loads((pm_dir / "render_meta.json").read_text(encoding="utf-8"))
    with (SRC_TBL / "structure_660res_5oc9_6r65_af_plddt.tsv").open("r", encoding="utf-8") as f:
        prof_rows = list(csv.DictReader(f, delimiter="\t"))
    with (SRC_TBL / "structure_14pair_ca2_oxygen_distances.tsv").open("r", encoding="utf-8") as f:
        pair14_rows = list(csv.DictReader(f, delimiter="\t"))
    with (SRC_TBL / "ano_family_ca2_pocket_msa_acidic_conservation.tsv").open("r", encoding="utf-8") as f:
        msa_rows = list(csv.DictReader(f, delimiter="\t"))
    with (SRC_TBL / "clinvar_ano10_4vus_records.tsv").open("r", encoding="utf-8") as f:
        scar_rows = list(csv.DictReader(f, delimiter="\t"))

    # =========================================================================
    # FIG 6 (160 mm x 164 mm native 1:1 Word width — combination art 600 DPI)
    # =========================================================================
    w6_mm, h6_mm = 160.0, 164.0
    fig6 = plt.figure(figsize=(w6_mm / 25.4, h6_mm / 25.4))
    fig6.patch.set_facecolor("white")
    gs6 = fig6.add_gridspec(2, 2, height_ratios=[1.02, 1.08], width_ratios=[1.04, 1.0],
                            left=0.095, right=0.985, bottom=0.095, top=0.935, wspace=0.32, hspace=0.42)
    ax6a = fig6.add_subplot(gs6[0, 0])
    ax6b = fig6.add_subplot(gs6[0, 1])
    ax6c = fig6.add_subplot(gs6[1, 0])
    ax6d = fig6.add_subplot(gs6[1, 1])

    # 6a: Homodimer 5OC9 (A+B) + 6R65 (A) open-groove superposition
    v_ov = meta["views"]["homodimer_overview"]
    raw_a = np.asarray(Image.open(pm_dir / "tmem16k_homodimer_overview.png").convert("RGB"))
    crop_a, cx0_a, cy0_a = _tight_crop_white(raw_a, pad_frac=0.14)
    pos_a = ax6a.get_position()
    asp_a = (pos_a.width * w6_mm) / (pos_a.height * h6_mm)
    pad_a, pl_a, pt_a = _pad_img_to_aspect(crop_a, asp_a)
    ax6a.imshow(pad_a, aspect="auto")
    H_a, W_a = pad_a.shape[:2]

    y_mem_top, y_mem_bot = 0.21 * H_a, 0.64 * H_a
    ax6a.axhline(y_mem_top, color="#A67538", linestyle="--", linewidth=0.72, alpha=0.85, zorder=2)
    ax6a.axhline(y_mem_bot, color="#A67538", linestyle="--", linewidth=0.72, alpha=0.85, zorder=2)
    ax6a.text(0.01 * W_a, y_mem_top - 0.02 * H_a, "ER lumen", fontsize=8.0, style="italic", color="#5E646C", va="bottom", ha="left")
    t_cyt = ax6a.text(0.01 * W_a, y_mem_bot + 0.03 * H_a, "Cytosol", fontsize=8.0, style="italic", color="#5E646C", va="top", ha="left")
    t_cyt.set_path_effects([pe.withStroke(linewidth=2.0, foreground="white")])
    ax6a.text(0.99 * W_a, 0.5 * (y_mem_top + y_mem_bot), "ER bilayer\n(~30 \u00c5)", fontsize=7.8, color="#8A6128", va="center", ha="right")

    for pk, lbl_s, lx_f, ly_f, col_s, ha_s, fs_s in [
        ("groove", "Open groove (TM3\u20136)", 0.28, 0.07, "#C45B72", "center", 7.8),
        ("chainB", "5OC9 Chain B", 0.80, 0.07, "#4C6C9A", "center", 7.8),
        ("nterm", "Cytosolic ferredoxin-like", 0.34, 0.92, "#7B68A6", "center", 7.6),
        ("pocket", "Dual Ca$^{2+}$", 0.85, 0.92, "#A67538", "center", 7.8),
    ]:
        if pk in v_ov["probe_coords"]:
            u, v = _project_world_to_px(np.array(v_ov["probe_coords"][pk]), v_ov["view"], v_ov["fov"], v_ov["width_px"], v_ov["height_px"])
            _callout(ax6a, u - cx0_a + pl_a, v - cy0_a + pt_a, lx_f * W_a, ly_f * H_a, lbl_s, col_s, ha=ha_s, fontsize=fs_s)

    ax6a.set_xticks([]); ax6a.set_yticks([])
    for sp in ax6a.spines.values():
        sp.set_visible(False)
    ax6a.set_title("TMEM16K open crystals (5OC9 / 6R65)", loc="left", pad=5.0)
    ax6a.set_xlabel("Chain A 600-C\u03b1 RMSD = 0.55 \u00c5", fontsize=8.0, labelpad=3.5)
    ax6a.text(-0.16, 1.09, "a", transform=ax6a.transAxes, fontsize=10.5, fontweight="bold", va="top", ha="left")

    # 6b: Dual Ca2+ coordination cage (5OC9) with explicit O-Ca 2.21 A label
    v_pk = meta["views"]["ca2_pocket_zoom"]
    raw_b = np.asarray(Image.open(pm_dir / "tmem16k_ca2_pocket_zoom.png").convert("RGB"))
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
    u_e448_o, v_e448_o = _project_world_to_px(np.array(pocket_coords_ext["e448_oe2"]), v_pk["view"], v_pk["fov"], v_pk["width_px"], v_pk["height_px"])
    u_ca702, v_ca702 = _project_world_to_px(np.array(pocket_coords_ext["ca702"]), v_pk["view"], v_pk["fov"], v_pk["width_px"], v_pk["height_px"])
    x1_d, y1_d = u_e448_o + pl_b, v_e448_o + pt_b
    x2_d, y2_d = u_ca702 + pl_b, v_ca702 + pt_b
    ax6b.plot([x1_d, x2_d], [y1_d, y2_d], color="#C45B72", linestyle="--", linewidth=1.25, zorder=6)
    _callout(ax6b, 0.5 * (x1_d + x2_d), 0.5 * (y1_d + y2_d), 0.82 * W_b, 0.36 * H_b, "O\u2013Ca 2.21 \u00c5", "#C45B72", ha="center", fontsize=7.5)

    for pk, lbl_s, lx_f, ly_f, col_s, ha_s in [
        ("e500", "E500 (TM7)", 0.18, 0.09, "#3D6B6F", "center"),
        ("ca702", "Ca702", 0.53, 0.08, "#A67538", "center"),
        ("d497", "D497 (TM7)", 0.83, 0.09, "#3D6B6F", "center"),
        ("n444", "N444 (TM6)", 0.16, 0.31, "#4C6C9A", "center"),
        ("ca701", "Ca701", 0.14, 0.53, "#A67538", "center"),
        ("e529", "E529 (TM8)", 0.18, 0.74, "#3D6B6F", "center"),
        ("q445", "Q445 (TM6)", 0.19, 0.92, "#4C6C9A", "center"),
        ("e448", "E448 (TM6)", 0.54, 0.92, "#4C6C9A", "center"),
        ("d533", "D533 (TM8)", 0.84, 0.84, "#3D6B6F", "center"),
    ]:
        u, v = _project_world_to_px(np.array(pocket_coords_ext[pk]), v_pk["view"], v_pk["fov"], v_pk["width_px"], v_pk["height_px"])
        _callout(ax6b, u + pl_b, v + pt_b, lx_f * W_b, ly_f * H_b, lbl_s, col_s, ha=ha_s, fontsize=7.4)

    ax6b.set_xticks([]); ax6b.set_yticks([])
    for sp in ax6b.spines.values():
        sp.set_visible(False)
    ax6b.set_title("Dual Ca$^{2+}$ site (PDB 5OC9 Chain A)", loc="left", pad=5.0)
    ax6b.set_xlabel("10 direct O\u2013Ca contacts: 2.21\u20133.03 \u00c5", fontsize=8.0, labelpad=3.5)
    ax6b.text(-0.15, 1.09, "b", transform=ax6b.transAxes, fontsize=10.5, fontweight="bold", va="top", ha="left")

    # 6c: ANO1-ANO10 MSA (explicitly noting acidic D/E conservation, 8E/2D at D497)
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
                fc = "#6BA7B7"; tc = "white"
            else:
                fc = "#E6E9ED"; tc = "#2B2D30"
            ax6c.barh(y=y_pos, width=0.70, left=c_i - 0.35, height=0.70,
                      color=fc, edgecolor="#2B2D30" if is_ano10 else "#9AA5B1",
                      linewidth=0.75 if is_ano10 else 0.28, zorder=2)
            ax6c.text(c_i, y_pos, aa, ha="center", va="center", fontsize=8.0, fontweight="bold", color=tc, zorder=3)
    ax6c.set_xticks(range(len(col_hdrs)))
    ax6c.set_xticklabels(col_hdrs, fontsize=7.6)
    ax6c.set_yticks(range(n_par))
    ax6c.set_yticklabels([msa_rows[n_par - 1 - i]["gene_symbol"] for i in range(n_par)], fontsize=8.0, fontstyle="italic")
    ax6c.set_xlim(-0.55, len(col_hdrs) - 0.45)
    ax6c.set_ylim(-0.60, n_par - 0.40)
    ax6c.set_title("ANO1\u2013ANO10 pocket alignment", loc="left", pad=6.0)
    ax6c.set_xlabel("Acidic D/E conserved at 5 sites (D497: 8E/2D)", fontsize=7.8, labelpad=3.5)
    ax6c.text(-0.18, 1.09, "c", transform=ax6c.transAxes, fontsize=10.5, fontweight="bold", va="top", ha="left")

    # 6d: Domain map + discontinuous 5OC9 coverage + AlphaFold pLDDT median/IQR + 4 ClinVar germline VUS
    ax_x = np.array([int(r["res_num"]) for r in prof_rows], dtype=float)
    ax_y = np.array([float(r["alphafold_q9nw15_plddt"]) for r in prof_rows], dtype=float)
    res5_idx = [int(r["res_num"]) for r in prof_rows if int(r["resolved_5oc9"]) == 1]

    ax6d.axhline(70.0, linestyle=":", color="#9AA5B1", linewidth=0.50, zorder=1)
    ax6d.plot(ax_x, ax_y, color="#4C6C9A", linewidth=0.85, zorder=2)

    # Discontinuous 5OC9 resolved crystal bar at y = 31 (breaks cleanly across missing loops!)
    for s0, s1 in contiguous_segments(res5_idx):
        ax6d.plot([s0, s1], [31.5, 31.5], color="#3D6B6F", linewidth=2.0, solid_capstyle="butt", zorder=3)
    ax6d.text(642, 31.5, "5OC9", fontsize=7.3, color="#3D6B6F", va="center", ha="left", fontweight="bold")

    for g0, g1 in [(1, 14), (204, 210), (353, 354), (468, 486), (546, 550), (626, 660)]:
        ax6d.plot([g0, g1], [17.0, 17.0], color="#2B2D30", linewidth=1.0, zorder=2)
    for d0, d1, col_d, lbl_d, inside in [
        (14, 204, "#B9A7D6", "N-term", True),
        (210, 353, "#CBD7E3", "TM1\u20132", True),
        (354, 468, "#D88C9A", "3\u20136", True),
        (486, 546, "#6BA7B7", "7\u20138", True),
        (550, 626, "#CBD7E3", "9\u201310", True),
    ]:
        ax6d.barh(y=17.0, width=d1 - d0, left=d0, height=13.0, color=col_d, edgecolor="#2B2D30", linewidth=0.45, zorder=3)
        if inside:
            ax6d.text(0.5 * (d0 + d1), 17.0, lbl_d, ha="center", va="center", fontsize=7.2, fontweight="bold", color="#2B2D30", zorder=4)

    lbl_offsets = {17: (6, 111, "left"), 113: (42, 127, "left"), 165: (146, 116, "left"), 186: (218, 103, "left")}
    for sr in scar_rows:
        pos_r = float(sr["res_num"])
        pld_r = float(sr["alphafold_plddt"])
        hgvs = str(sr["hgvs_p"]).replace("p.", "")
        ax6d.plot([pos_r, pos_r], [23.5, pld_r], color="#C45B72", linewidth=0.72, zorder=4)
        ax6d.scatter([pos_r], [pld_r], color="#C45B72", s=20, edgecolors="#2B2D30", linewidths=0.40, zorder=5)
        tx, ty, ha_t = lbl_offsets.get(int(pos_r), (pos_r, pld_r + 8, "center"))
        ax6d.annotate(hgvs, xy=(pos_r, pld_r), xytext=(tx, ty),
                      fontsize=7.4, fontweight="bold", color="#C45B72", ha=ha_t, va="center",
                      arrowprops=dict(arrowstyle="-", color="#C45B72", lw=0.45), zorder=6)

    atlas_txt = "Median pLDDT 90.6 (IQR 85.1\u201393.7)\nClinVar: 152 \u2192 50 \u2192 4 germline VUS\ngnomAD LOEUF = 1.25"
    ax6d.text(0.99, 0.99, atlas_txt, transform=ax6d.transAxes, ha="right", va="top", fontsize=7.1, color="#2B2D30")
    ax6d.set_xlim(0, 695)
    ax6d.set_ylim(2, 168)
    ax6d.set_yticks([40, 60, 80, 100])
    ax6d.set_xticks([0, 200, 400, 600])
    ax6d.set_title("Domains, pLDDT & germline VUS", loc="left", pad=6.0)
    ax6d.set_xlabel("TMEM16K residue (1\u2013660 aa)", fontsize=8.0, labelpad=3.5)
    ax6d.set_ylabel("AlphaFold pLDDT", fontsize=8.0)
    ax6d.text(-0.18, 1.09, "d", transform=ax6d.transAxes, fontsize=10.5, fontweight="bold", va="top", ha="left")

    save_4fmt(fig6, FIG_OUT / "Fig6_TMEM16K_Homodimer_Ca2_Pocket_and_Variants", dpi=600)
    plt.close(fig6)

    # =========================================================================
    # FIG S2 (160 mm x 78 mm native 1:1 Word width — 1200 DPI pure vector/line art!)
    # =========================================================================
    ws2_mm, hs2_mm = 160.0, 78.0
    figs2 = plt.figure(figsize=(ws2_mm / 25.4, hs2_mm / 25.4))
    figs2.patch.set_facecolor("white")
    gss2 = figs2.add_gridspec(1, 3, left=0.088, right=0.985, bottom=0.20, top=0.83, wspace=0.46)
    axs2a, axs2b, axs2c = [figs2.add_subplot(gss2[0, i]) for i in range(3)]

    # S2a: 600 shared Chain A C-alpha displacements, broken cleanly across unresolved crystal gaps!
    rx_full = np.arange(1, 661, dtype=float)
    ry_full = np.full(660, np.nan, dtype=float)
    for r in prof_rows:
        if r["ca_displacement_5oc9_vs_6r65_A"] != "NA":
            ry_full[int(r["res_num"]) - 1] = float(r["ca_displacement_5oc9_vs_6r65_A"])
    axs2a.plot(rx_full, ry_full, color="#4C6C9A", linewidth=0.70)
    grv_y = np.where((rx_full >= 354) & (rx_full <= 468), ry_full, np.nan)
    axs2a.plot(rx_full, grv_y, color="#C45B72", linewidth=0.95, label="TM3\u20136 (0.76 \u00c5)")
    axs2a.axhline(0.5462, linestyle="--", color="#5E646C", linewidth=0.58, label="600 C\u03b1 (0.55 \u00c5)")
    axs2a.set_ylim(0.0, float(np.nanmax(ry_full)) * 1.90)
    axs2a.set_xlim(0, 660)
    axs2a.set_xticks([0, 200, 400, 600])
    axs2a.set_title("5OC9 vs 6R65 C\u03b1 shift", loc="left", pad=5.0)
    axs2a.set_xlabel("Residue (600 shared C\u03b1)", labelpad=4.0)
    axs2a.set_ylabel("C\u03b1 shift (\u00c5)", labelpad=3.5)
    axs2a.legend(frameon=False, loc="upper left", fontsize=7.5, handlelength=0.9, borderpad=0.1, labelspacing=0.2)
    axs2a.text(-0.26, 1.15, "a", transform=axs2a.transAxes, fontsize=10.5, fontweight="bold", va="top", ha="left")

    # S2b: All 14 oxygen-to-Ca2+ pairs distinguishing 10 direct contacts (<=3.2 A, filled) vs 4 distant pairs (hollow)
    res_order = [444, 445, 448, 497, 500, 529, 533]
    res_lbls = ["N444", "Q445", "E448", "D497", "E500", "E529", "D533"]
    yi = np.arange(len(res_order), dtype=float)
    axs2b.axvspan(2.0, 3.2, color="#E9F2EE", alpha=0.85, zorder=0)
    axs2b.axvline(3.2, linestyle="--", color="#6BA7B7", linewidth=0.65, zorder=1)
    for idx_r, rnum in enumerate(res_order):
        p701 = next(r for r in pair14_rows if int(r["res_num"]) == rnum and r["ca_ion_5oc9"] == "CA701")
        p702 = next(r for r in pair14_rows if int(r["res_num"]) == rnum and r["ca_ion_5oc9"] == "CA702")
        d1, d2 = float(p701["oxygen_to_ca_dist_5oc9_A"]), float(p702["oxygen_to_ca_dist_5oc9_A"])
        c1 = int(p701["is_direct_coordination_contact_le_3p2A"]) == 1
        c2 = int(p702["is_direct_coordination_contact_le_3p2A"]) == 1
        axs2b.plot([min(d1, d2), max(d1, d2)], [yi[idx_r], yi[idx_r]], color="#CFD5DC", linewidth=0.75, zorder=1)
        axs2b.scatter([d1], [yi[idx_r]], s=24, marker="o",
                      facecolors="#4C6C9A" if c1 else "white", edgecolors="#4C6C9A", linewidths=0.9, zorder=3)
        axs2b.scatter([d2], [yi[idx_r]], s=26, marker="^",
                      facecolors="#C45B72" if c2 else "white", edgecolors="#C45B72", linewidths=0.9, zorder=3)

    h1 = axs2b.scatter([], [], s=22, marker="o", facecolors="#4C6C9A", edgecolors="#4C6C9A", label="Ca701 (\u22643.2 \u00c5)")
    h2 = axs2b.scatter([], [], s=24, marker="^", facecolors="#C45B72", edgecolors="#C45B72", label="Ca702 (\u22643.2 \u00c5)")
    h3 = axs2b.scatter([], [], s=22, marker="o", facecolors="white", edgecolors="#5E646C", label="Distant (>5 \u00c5)")
    axs2b.set_yticks(yi)
    axs2b.set_yticklabels(res_lbls, fontsize=7.8)
    axs2b.set_xlim(1.9, 7.8)
    axs2b.set_xticks([2, 4, 6, 8])
    axs2b.set_ylim(-0.6, len(res_order) + 2.3)
    axs2b.set_title("14 O\u2013Ca$^{2+}$ pairs (5OC9)", loc="left", pad=5.0)
    axs2b.set_xlabel("Nearest O\u2013Ca distance (\u00c5)", labelpad=4.0)
    axs2b.legend(handles=[h1, h2, h3], frameon=False, loc="upper right", fontsize=7.2, handletextpad=0.25, borderpad=0.1, labelspacing=0.18)
    axs2b.text(-0.26, 1.15, "b", transform=axs2b.transAxes, fontsize=10.5, fontweight="bold", va="top", ha="left")

    # S2c: Full-length AlphaFold pLDDT + discontinuous 5OC9 (607) & 6R65 (611) bars + C-term 625-660 bar!
    res6_idx = [int(r["res_num"]) for r in prof_rows if int(r["resolved_6r65"]) == 1]
    axs2c.plot(ax_x, ax_y, color="#4C6C9A", linewidth=0.78, label="AF pLDDT")
    axs2c.axhline(70.0, linestyle=":", color="#8C949E", linewidth=0.55)
    for idx_s, (s0, s1) in enumerate(contiguous_segments(res5_idx)):
        axs2c.plot([s0, s1], [17.0, 17.0], color="#3D6B6F", linewidth=2.4, solid_capstyle="butt",
                   label="5OC9 (607)" if idx_s == 0 else None)
    for idx_s, (s0, s1) in enumerate(contiguous_segments(res6_idx)):
        axs2c.plot([s0, s1], [10.0, 10.0], color="#A7C4A3", linewidth=2.4, solid_capstyle="butt",
                   label="6R65 (611)" if idx_s == 0 else None)
    axs2c.plot([625, 660], [3.5, 3.5], color="#C45B72", linewidth=2.4, solid_capstyle="butt", label="C-term 625\u2013660")
    axs2c.set_xlim(0, 668)
    axs2c.set_xticks([0, 200, 400, 600])
    axs2c.set_ylim(0, 142)
    axs2c.set_yticks([20, 40, 60, 80, 100])
    axs2c.set_title("pLDDT & resolved spans", loc="left", pad=5.0)
    axs2c.set_xlabel("Residue (1\u2013660 aa)", labelpad=4.0)
    axs2c.set_ylabel("pLDDT", labelpad=3.5)
    axs2c.legend(frameon=False, loc="upper left", bbox_to_anchor=(-0.03, 1.01), ncol=2, fontsize=6.7,
                 handlelength=0.75, columnspacing=0.35, borderpad=0.05, labelspacing=0.15)
    axs2c.text(-0.26, 1.15, "c", transform=axs2c.transAxes, fontsize=10.5, fontweight="bold", va="top", ha="left")

    save_4fmt(figs2, FIG_OUT / "FigS2_TMEM16K_Crystal_Superposition_and_Pocket_Diagnostics", dpi=1200)
    plt.close(figs2)


def render_figs3() -> None:
    mpl.rcParams.update({
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "svg.fonttype": "none",
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "DejaVu Sans"],
        "font.size": 7.6,
        "axes.titlesize": 8.8,
        "axes.titleweight": "bold",
        "axes.labelsize": 8.0,
        "xtick.labelsize": 7.4,
        "ytick.labelsize": 7.5,
        "legend.fontsize": 7.4,
        "axes.linewidth": 0.55,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.edgecolor": "#2B2D30",
        "text.color": "#2B2D30",
        "axes.labelcolor": "#2B2D30",
    })

    with (SRC_TBL / "scrna_10subcluster_30marker_dotplot_300rows.tsv").open("r", encoding="utf-8") as f:
        dp_rows = list(csv.DictReader(f, delimiter="\t"))
    with (SRC_TBL / "gse279998_12donor_barcode_flow_strict_gate_and_qc.tsv").open("r", encoding="utf-8") as f:
        don_rows = list(csv.DictReader(f, delimiter="\t"))

    sub_order = []
    sub_disp = {}
    sub_n = {}
    panel_genes = []
    for r in dp_rows:
        s = r["subcluster"]
        if s not in sub_order:
            sub_order.append(s)
            sub_disp[s] = r["display_label"]
            sub_n[s] = int(r["n_cells"])
        if r["gene"] not in panel_genes:
            panel_genes.append(r["gene"])

    w_mm, h_mm = 160.0, 172.0
    fig = plt.figure(figsize=(w_mm / 25.4, h_mm / 25.4))
    fig.patch.set_facecolor("white")
    gs = fig.add_gridspec(2, 2, height_ratios=[1.22, 1.0], left=0.255, right=0.895, bottom=0.075, top=0.905, wspace=0.36, hspace=0.58)
    ax_a = fig.add_subplot(gs[0, :])
    ax_b = fig.add_subplot(gs[1, 0])
    ax_c = fig.add_subplot(gs[1, 1])

    n_rows = len(sub_order)
    xs, ys, ss, cs = [], [], [], []
    for r in dp_rows:
        i = sub_order.index(r["subcluster"])
        j = panel_genes.index(r["gene"])
        y_p = n_rows - 1 - i
        pct = float(r["pct_expressed"])
        z_cl = float(r["col_zscore_clipped_neg1p2_to_2p4"])
        xs.append(j); ys.append(y_p)
        ss.append(5.0 + 72.0 * min(pct, 1.0))
        cs.append(z_cl)

    morandi_cmap = LinearSegmentedColormap.from_list("morandi_seq", ["#F4F6F8", "#B9D4DF", "#6BA7B7", "#4C6C9A", "#C45B72"])
    sc = ax_a.scatter(xs, ys, s=ss, c=cs, cmap=morandi_cmap, vmin=-1.2, vmax=2.4, edgecolors="#2B2D30", linewidths=0.28, zorder=3)
    ax_a.set_xticks(range(len(panel_genes)))
    ax_a.set_xticklabels(panel_genes, rotation=90, rotation_mode="anchor", ha="right", va="center", fontsize=7.2, style="italic")
    ax_a.set_yticks(range(n_rows))
    ax_a.set_yticklabels([f"{sub_disp[sub_order[n_rows - 1 - i]]} ({sub_n[sub_order[n_rows - 1 - i]]:,})" for i in range(n_rows)], fontsize=7.5)
    ax_a.set_xlim(-0.7, len(panel_genes) - 0.3)
    ax_a.set_ylim(-0.7, n_rows - 0.3)
    ax_a.grid(axis="both", linestyle=":", alpha=0.28, color="#9AA5B1", zorder=1)
    ax_a.axhline(2.5, color="#B0B7C0", linestyle="--", linewidth=0.55)
    ax_a.axhline(5.5, color="#B0B7C0", linestyle="--", linewidth=0.55)
    ax_a.set_title("Subcluster marker expression across 104,819 assigned cells", loc="left", pad=22.0)

    sz_handles = [
        ax_a.scatter([], [], s=5.0 + 72.0 * pf, facecolor="#B9D4DF", edgecolor="#2B2D30", linewidth=0.35,
                     label=f"{int(pf * 100)}% UMI>0" if ip == 0 else f"{int(pf * 100)}%")
        for ip, pf in enumerate((0.0, 0.25, 0.50, 0.75, 1.00))
    ]
    ax_a.legend(handles=sz_handles, frameon=False, loc="lower left", bbox_to_anchor=(-0.01, 1.005), ncol=5,
                fontsize=7.2, columnspacing=0.65, handletextpad=0.25, borderpad=0.1)

    pos_a_box = ax_a.get_position()
    cax = fig.add_axes((0.912, pos_a_box.y0 + 0.04, 0.015, pos_a_box.height - 0.08))
    cb = fig.colorbar(sc, cax=cax)
    cb.set_label("Column z-score", fontsize=7.4)
    cb.ax.tick_params(labelsize=7.2)
    ax_a.set_xlabel("Lineage & subcluster marker genes (30 genes)", fontsize=7.8, labelpad=4.0)
    lbl_left_x = 0.025
    ax_a.text((lbl_left_x - pos_a_box.x0) / pos_a_box.width, 1.18, "a", transform=ax_a.transAxes, fontsize=10.5, fontweight="bold", va="top", ha="left")

    # Panel b: Per-donor raw barcode accounting with explicit "QC-passed" right-hand header!
    d_ids = [r["donor_id"] for r in don_rows]
    y_d = np.arange(len(d_ids))[::-1]
    kept_k = np.array([int(r["n_assigned_lineage"]) / 1000.0 for r in don_rows])
    amb_k = np.array([(int(r["n_exact_ties_excluded"]) + int(r["n_low_marker_le1_excluded"])) / 1000.0 for r in don_rows])
    qcd_k = np.array([int(r["n_qc_dropped"]) / 1000.0 for r in don_rows])

    ax_b.barh(y_d, kept_k, height=0.62, color="#4C6C9A", label="Assigned")
    ax_b.barh(y_d, amb_k, left=kept_k, height=0.62, color="#E6C78B", label="Tie/low")
    ax_b.barh(y_d, qcd_k, left=kept_k + amb_k, height=0.62, color="#C8CCD0", label="QC-drop")
    max_raw_k = float((kept_k + amb_k + qcd_k).max())
    for i, r in enumerate(don_rows):
        tot_i = kept_k[i] + amb_k[i] + qcd_k[i]
        ax_b.text(tot_i + max_raw_k * 0.02, y_d[i], f"{int(r['n_qc_passed']):,}", va="center", ha="left", fontsize=7.2, color="#2B2D30")
    ax_b.text(max_raw_k * 1.02, y_d[0] + 0.88, "QC-passed", fontsize=6.9, fontweight="bold", color="#4C6C9A", ha="left", va="bottom")
    ax_b.set_yticks(y_d)
    ax_b.set_yticklabels(d_ids, fontsize=7.4)
    ax_b.set_xlim(0, max_raw_k * 1.40)
    ax_b.set_ylim(-0.7, 12.4)
    ax_b.set_xlabel("Raw barcodes (\u00d71,000)", fontsize=7.8)
    ax_b.set_title("Per-donor barcode flow", loc="left", pad=22.0)
    ax_b.legend(frameon=False, loc="lower left", bbox_to_anchor=(-0.02, 1.02), ncol=3, fontsize=7.1, handlelength=0.8, columnspacing=0.50, handletextpad=0.25)
    pos_b_box = ax_b.get_position()
    ax_b.text((lbl_left_x - pos_b_box.x0) / pos_b_box.width, 1.22, "b", transform=ax_b.transAxes, fontsize=10.5, fontweight="bold", va="top", ha="left")

    # Panel c: Per-donor post-QC MT% showing BOTH P05-P95 thin whiskers AND P25-P75 (IQR) thick bars + P50 dots + Med. genes header!
    mt05 = np.array([float(r["mt_pct_p05"]) for r in don_rows])
    mt25 = np.array([float(r["mt_pct_p25"]) for r in don_rows])
    mt50 = np.array([float(r["mt_pct_p50"]) for r in don_rows])
    mt75 = np.array([float(r["mt_pct_p75"]) for r in don_rows])
    mt95 = np.array([float(r["mt_pct_p95"]) for r in don_rows])

    ax_c.axvline(20.0, linestyle="--", color="#C45B72", linewidth=0.65, label="20% cap")
    for i, r in enumerate(don_rows):
        ax_c.plot([mt05[i], mt95[i]], [y_d[i], y_d[i]], color="#93C2CD", linewidth=0.95, zorder=2, label="P05\u2013P95" if i == 0 else None)
        ax_c.plot([mt25[i], mt75[i]], [y_d[i], y_d[i]], color="#3D6B6F", linewidth=2.40, zorder=3, label="IQR" if i == 0 else None)
        ax_c.scatter([mt50[i]], [y_d[i]], color="#C45B72", s=16, zorder=4)
        nf50 = int(round(float(r["detected_genes_p50"])))
        ax_c.text(21.0, y_d[i], f"{nf50:,}", va="center", ha="left", fontsize=7.2, color="#5E646C")
    ax_c.text(21.0, y_d[0] + 0.88, "Med. genes", fontsize=6.9, fontweight="bold", color="#5E646C", ha="left", va="bottom")
    ax_c.set_yticks(y_d)
    ax_c.set_yticklabels(d_ids, fontsize=7.4)
    ax_c.set_xlim(0, 31.5)
    ax_c.set_ylim(-0.7, 12.4)
    ax_c.set_xlabel("Post-QC mitochondrial RNA (%)", fontsize=7.8, labelpad=4.0)
    ax_c.set_title("Post-QC MT% & median genes", loc="left", pad=22.0)
    ax_c.legend(frameon=False, loc="lower left", bbox_to_anchor=(-0.02, 1.02), ncol=3, fontsize=7.0, handlelength=0.8, columnspacing=0.45, handletextpad=0.25)
    ax_c.text(-0.24, 1.22, "c", transform=ax_c.transAxes, fontsize=10.5, fontweight="bold", va="top", ha="left")

    save_4fmt(fig, FIG_OUT / "FigS3_scRNA_Marker_Validation_and_Donor_QC", dpi=1200)
    plt.close(fig)


def main() -> None:
    render_fig6_and_figs2()
    render_figs3()
    print("STRUCTURE_AND_QC_FIGURES_COMPLETE")


if __name__ == "__main__":
    main()
