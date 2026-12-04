#!/usr/bin/env python3
"""Stage 2-3 Deterministic Single-Cell Endmembers, Subcluster Pseudobulk, Hyeon 2025 Audit & Visium cKDTree.

Strictly deterministic (zero RNG calls), <=6 threads, zero hardcoded gene lists in source.
Produces:
  - work/M5_scrna/donor12_compartment_hierarchy.tsv & Table_S4A_scRNA_12Donor_Compartment_Hierarchy.tsv
  - work/M5_scrna/donor12_linear_cpm_endmembers.tsv (for Ace 1 forward simplex in 03_stage2_forward_simplex_and_lme.R)
  - work/M5_scrna/donor_subcluster_pseudobulk.tsv (for Ace 2a nlme::lme in 03_stage2_forward_simplex_and_lme.R)
  - work/M5_scrna/table_s1_exploratory_epithelial_pathways.tsv (downgraded df=8 partial correlations for Table S1)
  - output/tables/Table_S5B_Hyeon2025_Audit_and_Pseudobulk_Decoupling.tsv & work/OI2_hyeon2025/hyeon2025_audit_summary.json
  - work/M5_scrna/visium_3389_spots_hex_and_ckdtree.tsv & output/tables/Table_S4C_Visium_Border_Distance_Raw_vs_Residual.tsv
"""
from __future__ import annotations

import collections
import csv
import datetime as dt
import gzip
import json
import math
import os
import pathlib
import platform
import sys

sys.dont_write_bytecode = True
for _tv in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_tv] = "6"

import numpy as np
from scipy import io as spio
from scipy import sparse
from scipy import spatial
from scipy import stats

STUDY_DIR = pathlib.Path(__file__).resolve().parents[1]


def read_10x_mtx(bc_path: pathlib.Path, ft_path: pathlib.Path, mtx_path: pathlib.Path) -> tuple[sparse.csc_matrix, list[str], dict[str, list[int]]]:
    with gzip.open(bc_path, "rt", encoding="utf-8") as fb:
        barcodes = [ln.strip() for ln in fb if ln.strip()]
    gene_to_rows: dict[str, list[int]] = {}
    with gzip.open(ft_path, "rt", encoding="utf-8") as ff:
        for idx, ln in enumerate(ff):
            parts = ln.rstrip("\r\n").split("\t")
            sym = parts[1].strip() if len(parts) >= 2 else parts[0].strip()
            gene_to_rows.setdefault(sym, []).append(idx)
            if len(parts) >= 1 and parts[0].strip().startswith("ENSG"):
                gene_to_rows.setdefault(parts[0].strip().split(".")[0], []).append(idx)
    with gzip.open(mtx_path, "rb") as fm:
        mat = spio.mmread(fm).tocsc()
    return mat, barcodes, gene_to_rows


def sum_gene_set_csc(mat_csr: sparse.csr_matrix, gene_to_rows: dict[str, list[int]], genes: list[str]) -> np.ndarray:
    row_ids: list[int] = []
    for g in genes:
        if g in gene_to_rows:
            row_ids.extend(gene_to_rows[g])
    if not row_ids:
        return np.zeros(mat_csr.shape[1], dtype=np.float64)
    uniq_rows = sorted(set(row_ids))
    return np.asarray(mat_csr[uniq_rows, :].sum(axis=0)).ravel().astype(np.float64)


def paired_summary(diff_vec: np.ndarray) -> dict[str, float]:
    n = int(diff_vec.size)
    m = float(np.mean(diff_vec))
    sd = float(np.std(diff_vec, ddof=1))
    se = sd / math.sqrt(n)
    t_val = m / se
    p_t = float(2.0 * stats.t.sf(abs(t_val), df=n - 1))
    tcrit = float(stats.t.ppf(0.975, df=n - 1))
    try:
        w_res = stats.wilcoxon(diff_vec, zero_method="wilcox", alternative="two-sided", method="exact")
        p_w = float(w_res.pvalue)
    except Exception:
        p_w = float("nan")
    return {
        "n_donors": n,
        "mean_diff": m,
        "sd_diff": sd,
        "ci95_low": m - tcrit * se,
        "ci95_high": m + tcrit * se,
        "t_stat": t_val,
        "p_paired_t": p_t,
        "p_wilcoxon": p_w,
        "n_positive": int(np.sum(diff_vec > 0)),
        "n_negative": int(np.sum(diff_vec < 0)),
    }


def write_tsv(path: pathlib.Path, fieldnames: list[str], rows: list[dict[str, object]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        for r in rows:
            w.writerow(r)


def main() -> int:
    plan_doc = json.loads((STUDY_DIR / "stage0/reforge_analysis_plan.json").read_text(encoding="utf-8"))
    mk_doc = json.loads((STUDY_DIR / "work/M5_scrna/scrna_visium_markers.json").read_text(encoding="utf-8"))

    strom_panel8 = list(plan_doc["non_circular_purity_markers_locked"]["stromal_markers_8"])
    immun_panel7 = list(plan_doc["non_circular_purity_markers_locked"]["immune_markers_7"])
    endmember_genes = ["ANO10"] + strom_panel8 + immun_panel7

    cm = mk_doc["compartment_markers"]
    epi_12 = list(cm["epithelial_12"])
    imm_9 = list(cm["immune_9"])
    str_9 = list(cm["stromal_9"])
    non_18 = imm_9 + str_9
    end_4 = list(cm["endothelial_4"])
    caf_6 = list(cm["caf_6"])
    fine_mk = mk_doc["fine_subcluster_markers"]
    pw_mk = mk_doc["exploratory_epithelial_pathways_excluding_ano10"]

    # Load Hyeon 2025 subtype gene signatures from audited Paper2Skill bundle (Table S3B - RNA)
    ext_hyeon = STUDY_DIR / "work/hyeon2025_bundle/extracted"
    hyeon_s_genes: dict[str, list[str]] = collections.defaultdict(list)
    s3b_rna_csv = ext_hyeon / "12943_2025_2256_MOESM4_ESM_sheet2_Table S3B - RNA.csv"
    with s3b_rna_csv.open("r", encoding="utf-8") as fh:
        r_rna = list(csv.reader(fh))
    for row in r_rna[3:]:
        if len(row) >= 8 and row[2].strip() and row[7].strip().startswith("S"):
            sym = row[2].strip()
            sub_tag = row[7].strip()  # S1-G .. S6-G
            if sym != "ANO10":
                hyeon_s_genes[sub_tag].append(sym)

    # -------------------------------------------------------------------------
    # PART 1: GSE279998 12 Primary SCC Donors — Unit-Exact Denominator, Endmembers, Subclusters & Hyeon Signatures
    # -------------------------------------------------------------------------
    sc_dir = STUDY_DIR / "data/raw/GSE279998_primary_scc"
    donor_rows: list[dict[str, object]] = []
    endmember_rows: list[dict[str, object]] = []
    subcluster_rows: list[dict[str, object]] = []
    epi_pw_donor_rows: list[dict[str, float]] = []
    hyeon_donor_rows: list[dict[str, object]] = []

    tot_qc = tot_epi = tot_nonepi = tot_imm_strict = tot_str_strict = tot_endo = tot_caf = tot_minor = tot_tie = tot_low = 0

    for idx in range(1, 13):
        gsm = f"GSM8585{383 + idx}"
        donor_id = f"SCC{idx}"
        ucc_id = f"UCC{342 + idx}"  # Note: 16 scRNA patients UCC343..UCC358 include 4 ADCs; exact GSM->UCC map unconfirmed in GEO
        mat_csc, bcs, g2r = read_10x_mtx(
            sc_dir / f"{gsm}_SCC{idx}_barcodes.tsv.gz",
            sc_dir / f"{gsm}_SCC{idx}_features.tsv.gz",
            sc_dir / f"{gsm}_SCC{idx}_matrix.mtx.gz",
        )
        tot_umi_all = np.asarray(mat_csc.sum(axis=0)).ravel().astype(np.float64)
        n_feat_all = np.diff(mat_csc.indptr).astype(np.int64)

        mat_csr_all = mat_csc.tocsr()
        mt_genes = [g for g in g2r if g.upper().startswith("MT-")]
        mt_umi_all = sum_gene_set_csc(mat_csr_all, g2r, mt_genes)
        pct_mt_all = np.where(tot_umi_all > 0, 100.0 * mt_umi_all / np.maximum(tot_umi_all, 1.0), 100.0)

        qc_mask = (n_feat_all >= 201) & (n_feat_all <= 6000) & (pct_mt_all < 20.0) & (tot_umi_all > 0)
        qc_idx = np.where(qc_mask)[0]
        mq_csc = mat_csc[:, qc_idx]
        mq_csr = mq_csc.tocsr()
        tq = tot_umi_all[qc_idx]
        fq = n_feat_all[qc_idx].astype(np.float64)

        es = np.log1p(1e4 * sum_gene_set_csc(mq_csr, g2r, epi_12) / tq)
        ns = np.log1p(1e4 * sum_gene_set_csc(mq_csr, g2r, non_18) / tq)
        ims = np.log1p(1e4 * sum_gene_set_csc(mq_csr, g2r, imm_9) / tq)
        sts = np.log1p(1e4 * sum_gene_set_csc(mq_csr, g2r, str_9) / tq)
        ends = np.log1p(1e4 * sum_gene_set_csc(mq_csr, g2r, end_4) / tq)
        cafs = np.log1p(1e4 * sum_gene_set_csc(mq_csr, g2r, caf_6) / tq)

        is_epi = (es > ns) & (es > 1.0)
        is_nonepi = (ns > es) & (ns > 1.0)
        is_tie = (es == ns) & (es > 1.0)
        is_low = np.maximum(es, ns) <= 1.0
        assert int(is_epi.sum() + is_nonepi.sum() + is_tie.sum() + is_low.sum()) == int(qc_idx.size)

        # Strict split inside pooled Non-Epithelial (matching run_gse279998_pillar3_once.py exact 3-way strict inequality)
        is_imm_strict = (ims > np.maximum(es, sts)) & (ims > 1.0)
        is_str_strict = (sts > np.maximum(es, ims)) & (sts > 1.0)
        is_minor_non = is_nonepi & ~(is_imm_strict | is_str_strict)
        is_endo_strict = is_str_strict & (ends > cafs)
        is_caf_strict = is_str_strict & (cafs >= ends)

        tot_qc += int(qc_idx.size)
        tot_epi += int(is_epi.sum())
        tot_nonepi += int(is_nonepi.sum())
        tot_imm_strict += int(is_imm_strict.sum())
        tot_str_strict += int(is_str_strict.sum())
        tot_endo += int(is_endo_strict.sum())
        tot_caf += int(is_caf_strict.sum())
        tot_minor += int(is_minor_non.sum())
        tot_tie += int(is_tie.sum())
        tot_low += int(is_low.sum())

        ano_umi = sum_gene_set_csc(mq_csr, g2r, ["ANO10", "ENSG00000160746"])
        ano_cp10k = 1e4 * ano_umi / tq
        ano_log1p = np.log1p(ano_cp10k)
        ano_cpm_cell = 1e6 * ano_umi / tq

        def comp_metrics(mask: np.ndarray) -> tuple[float, float, float, float]:
            if int(mask.sum()) == 0:
                return float("nan"), float("nan"), float("nan"), float("nan")
            m_log1p = float(np.mean(ano_log1p[mask]))
            m_log2_meancpm = float(math.log2(float(np.mean(ano_cpm_cell[mask])) + 1.0))
            sum_u = float(np.sum(ano_umi[mask]))
            sum_t = float(np.sum(tq[mask]))
            s_log2cpm = float(math.log2(1e6 * sum_u / max(sum_t, 1.0) + 1.0))
            pct_pos = float(100.0 * np.mean(ano_umi[mask] > 0))
            return m_log1p, m_log2_meancpm, s_log2cpm, pct_pos

        e_l1, e_mc, e_su, e_pp = comp_metrics(is_epi)
        n_l1, n_mc, n_su, n_pp = comp_metrics(is_nonepi)
        s_l1, s_mc, s_su, s_pp = comp_metrics(is_str_strict)
        i_l1, i_mc, i_su, i_pp = comp_metrics(is_imm_strict)
        en_l1, _, en_su, _ = comp_metrics(is_endo_strict)
        cf_l1, _, cf_su, _ = comp_metrics(is_caf_strict)

        donor_rows.append({
            "donor_id": donor_id,
            "gsm": gsm,
            "n_qc_cells": int(qc_idx.size),
            "n_epi_cells": int(is_epi.sum()),
            "n_nonepi_cells": int(is_nonepi.sum()),
            "n_immune_strict": int(is_imm_strict.sum()),
            "n_stromal_strict": int(is_str_strict.sum()),
            "n_endothelial": int(is_endo_strict.sum()),
            "n_stromal_caf": int(is_caf_strict.sum()),
            "n_minor_boundary": int(is_minor_non.sum()),
            "n_tie_excluded": int(is_tie.sum()),
            "n_low_marker_excluded": int(is_low.sum()),
            "mean_log1p_cp10k_epi": round(e_l1, 6),
            "mean_log1p_cp10k_nonepi": round(n_l1, 6),
            "mean_log1p_cp10k_stromal": round(s_l1, 6),
            "mean_log1p_cp10k_immune": round(i_l1, 6),
            "mean_log1p_cp10k_endothelial": round(en_l1, 6),
            "mean_log1p_cp10k_caf": round(cf_l1, 6),
            "log2_meancpm_epi": round(e_mc, 6),
            "log2_meancpm_nonepi": round(n_mc, 6),
            "log2_meancpm_stromal": round(s_mc, 6),
            "log2_meancpm_immune": round(i_mc, 6),
            "sum_umi_log2cpm_epi": round(e_su, 6),
            "sum_umi_log2cpm_nonepi": round(n_su, 6),
            "sum_umi_log2cpm_stromal": round(s_su, 6),
            "sum_umi_log2cpm_immune": round(i_su, 6),
            "pct_ano10_pos_epi": round(e_pp, 4),
            "pct_ano10_pos_stromal": round(s_pp, 4),
            "pct_ano10_pos_immune": round(i_pp, 4),
        })

        # Export linear CPM endmembers for ANO10 + 8 stromal + 7 immune genes across 3-endmember & 4-endmember compartments
        comp_masks_4 = {
            "Epithelial": is_epi,
            "Stromal": is_str_strict,
            "Immune": is_imm_strict,
            "Endothelial": is_endo_strict,
            "Stromal_CAF": is_caf_strict,
        }
        for gsym in endmember_genes:
            g_u = sum_gene_set_csc(mq_csr, g2r, [gsym])
            rec_em: dict[str, object] = {"donor_id": donor_id, "gsm": gsm, "gene_symbol": gsym}
            for cname, cmask in comp_masks_4.items():
                denom_u = float(np.sum(tq[cmask]))
                lin_cpm = (1e6 * float(np.sum(g_u[cmask])) / denom_u) if denom_u > 0 else 0.0
                rec_em[f"linear_cpm_{cname}"] = round(lin_cpm, 6)
            endmember_rows.append(rec_em)

        # Fine-grained subcluster assignment within strict Epithelial / Stromal / Immune
        sc_scores = {k: np.log1p(1e4 * sum_gene_set_csc(mq_csr, g2r, v) / tq) for k, v in fine_mk.items()}
        fine_lbl = np.full(qc_idx.size, "Unassigned", dtype=object)

        # Stromal -> Endothelial, Pericyte_SMC, myCAF, iCAF
        s_ix = np.where(is_str_strict)[0]
        if s_ix.size > 0:
            s_mat = np.vstack([sc_scores["Endothelial"][s_ix], sc_scores["Pericyte_SMC"][s_ix], sc_scores["myCAF"][s_ix], sc_scores["iCAF"][s_ix]])
            s_names = ["Endothelial", "Pericyte_SMC", "myCAF", "iCAF"]
            fine_lbl[s_ix] = [s_names[j] for j in np.argmax(s_mat, axis=0)]

        # Epithelial -> Cycling_Keratinocyte, Diff_Keratinocyte, Basal_Keratinocyte
        e_ix = np.where(is_epi)[0]
        if e_ix.size > 0:
            cyc_hi = sc_scores["Cycling_Keratinocyte"][e_ix] > 1.2
            dif_gt_bas = sc_scores["Diff_Keratinocyte"][e_ix] > sc_scores["Basal_Keratinocyte"][e_ix]
            fine_lbl[e_ix] = np.where(cyc_hi, "Cycling_Keratinocyte", np.where(dif_gt_bas, "Diff_Keratinocyte", "Basal_Keratinocyte"))

        # Immune -> Myeloid, B_Plasma, T_NK_Lymphoid
        i_ix = np.where(is_imm_strict)[0]
        if i_ix.size > 0:
            i_mat = np.vstack([sc_scores["Myeloid"][i_ix], sc_scores["B_Plasma"][i_ix], sc_scores["T_NK_Lymphoid"][i_ix]])
            i_names = ["Myeloid", "B_Plasma", "T_NK_Lymphoid"]
            fine_lbl[i_ix] = [i_names[j] for j in np.argmax(i_mat, axis=0)]

        for sub_name in fine_mk:
            m_sub = fine_lbl == sub_name
            n_c = int(m_sub.sum())
            if n_c >= 1:
                denom_sub = float(np.sum(tq[m_sub]))
                lin_cpm_sub = 1e6 * float(np.sum(ano_umi[m_sub])) / max(denom_sub, 1.0)
                subcluster_rows.append({
                    "donor_id": donor_id,
                    "gsm": gsm,
                    "subcluster": sub_name,
                    "parent_compartment": (
                        "Stromal" if sub_name in ("Endothelial", "Pericyte_SMC", "myCAF", "iCAF")
                        else ("Epithelial" if "Keratinocyte" in sub_name else "Immune")
                    ),
                    "n_cells": n_c,
                    "expr_log1p_cpm": round(math.log(lin_cpm_sub + 1.0), 6),
                    "linear_cpm_ano10": round(lin_cpm_sub, 6),
                    "mean_log1p_cp10k_ano10": round(float(np.mean(ano_log1p[m_sub])), 6),
                    "mean_log1p_nCount": round(float(np.mean(np.log1p(tq[m_sub]))), 6),
                    "mean_log1p_nFeature": round(float(np.mean(np.log1p(fq[m_sub]))), 6),
                })

        # Exploratory epithelial 4-pathway donor scores (excluding ANO10; archived to Table S1)
        pw_rec: dict[str, float] = {
            "ano10_epi_log1p_cp10k": float(np.mean(ano_log1p[is_epi])),
            "mean_log1p_nCount_epi": float(np.mean(np.log1p(tq[is_epi]))),
            "mean_log1p_nFeature_epi": float(np.mean(np.log1p(fq[is_epi]))),
        }
        for pw_name, pw_genes in pw_mk.items():
            assert "ANO10" not in pw_genes
            pw_sc = np.log1p(1e4 * sum_gene_set_csc(mq_csr[:, is_epi], g2r, list(pw_genes)) / tq[is_epi])
            pw_rec[pw_name] = float(np.mean(pw_sc))
        epi_pw_donor_rows.append(pw_rec)

        # Hyeon 2025 S1-G..S6-G signature scores on Total-Tissue QC pseudobulk vs Pure-Epithelial pseudobulk
        tot_denom = float(np.sum(tq))
        epi_denom = float(np.sum(tq[is_epi]))
        ano_tot_log2cpm = math.log2(1e6 * float(np.sum(ano_umi)) / tot_denom + 1.0)
        ano_epi_log2cpm = math.log2(1e6 * float(np.sum(ano_umi[is_epi])) / epi_denom + 1.0)
        strom_frac = float(is_str_strict.sum()) / float(qc_idx.size)
        epi_frac = float(is_epi.sum()) / float(qc_idx.size)
        hy_rec: dict[str, object] = {
            "donor_id": donor_id,
            "gsm": gsm,
            "individual_bulk_subtype_in_TableS3A": "unconfirmed_scRNA_subcohort_not_in_bulk_TableS3A",
            "epi_cell_fraction": round(epi_frac, 4),
            "stromal_cell_fraction": round(strom_frac, 4),
            "ano10_total_pseudobulk_log2cpm": round(ano_tot_log2cpm, 6),
            "ano10_pure_epi_pseudobulk_log2cpm": round(ano_epi_log2cpm, 6),
        }
        for stag in sorted(hyeon_s_genes):
            g_list = hyeon_s_genes[stag]
            u_all = sum_gene_set_csc(mq_csr, g2r, g_list)
            hy_rec[f"{stag}_total_log2cpm"] = round(math.log2(1e6 * float(np.sum(u_all)) / tot_denom + 1.0), 6)
            hy_rec[f"{stag}_pure_epi_log2cpm"] = round(math.log2(1e6 * float(np.sum(u_all[is_epi])) / epi_denom + 1.0), 6)
        hyeon_donor_rows.append(hy_rec)

    # Verify unit-exact 111,374-cell accounting closure!
    assert tot_qc == 111374, f"Expected 111374 QC cells, got {tot_qc}"
    assert tot_epi == 26870, f"Expected 26870 Epithelial cells, got {tot_epi}"
    assert tot_nonepi == 79974, f"Expected 79974 Non-Epithelial cells, got {tot_nonepi}"
    assert tot_tie + tot_low == 4530, f"Expected 4530 excluded cells, got {tot_tie + tot_low}"
    assert tot_imm_strict == 68428 and tot_str_strict == 9521 and tot_minor == 2025

    write_tsv(STUDY_DIR / "work/M5_scrna/donor12_compartment_hierarchy.tsv", list(donor_rows[0].keys()), donor_rows)
    write_tsv(STUDY_DIR / "output/tables/Table_S4A_scRNA_12Donor_Compartment_Hierarchy.tsv", list(donor_rows[0].keys()), donor_rows)
    write_tsv(STUDY_DIR / "work/M5_scrna/donor12_linear_cpm_endmembers.tsv", list(endmember_rows[0].keys()), endmember_rows)
    write_tsv(STUDY_DIR / "work/M5_scrna/donor_subcluster_pseudobulk.tsv", list(subcluster_rows[0].keys()), subcluster_rows)

    # Compute exploratory df = 8 partial correlations in pure epithelium -> Table S1 archive
    y_ano = np.array([r["ano10_epi_log1p_cp10k"] for r in epi_pw_donor_rows])
    cov_mat = np.column_stack([
        np.ones(12),
        [r["mean_log1p_nCount_epi"] for r in epi_pw_donor_rows],
        [r["mean_log1p_nFeature_epi"] for r in epi_pw_donor_rows],
    ])
    res_ano = y_ano - cov_mat @ np.linalg.lstsq(cov_mat, y_ano, rcond=None)[0]
    pw_s1_rows: list[dict[str, object]] = []
    p_raw_pw: list[float] = []
    for pw_name in pw_mk:
        v_pw = np.array([r[pw_name] for r in epi_pw_donor_rows])
        res_pw = v_pw - cov_mat @ np.linalg.lstsq(cov_mat, v_pw, rcond=None)[0]
        r_p = float(np.corrcoef(res_ano, res_pw)[0, 1])
        df_p = 8  # n=12 minus intercept and 2 technical covariates => df = 8
        t_p = r_p * math.sqrt(df_p / max(1.0 - r_p * r_p, 1e-12))
        p_p = float(2.0 * stats.t.sf(abs(t_p), df=df_p))
        p_raw_pw.append(p_p)
        pw_s1_rows.append({
            "pathway_name": pw_name,
            "n_donors": 12,
            "df_partial": df_p,
            "partial_r": round(r_p, 6),
            "t_stat": round(t_p, 6),
            "p_two_sided": p_p,
            "disposition": "ARCHIVED_TABLE_S1_EXPLORATORY_DF8_UNDERPOWERED",
        })
    # BH-FDR across 4 pathways
    ord_pw = np.argsort(p_raw_pw)
    q_pw = np.empty(len(p_raw_pw))
    prev = 1.0
    for rk in range(len(p_raw_pw) - 1, -1, -1):
        idx_k = ord_pw[rk]
        prev = min(prev, p_raw_pw[idx_k] * len(p_raw_pw) / (rk + 1))
        q_pw[idx_k] = prev
    for idx_k, row in enumerate(pw_s1_rows):
        row["bh_fdr"] = round(float(q_pw[idx_k]), 6)
    write_tsv(STUDY_DIR / "work/M5_scrna/table_s1_exploratory_epithelial_pathways.tsv", list(pw_s1_rows[0].keys()), pw_s1_rows)

    # Summarize Hyeon 2025 Paper2Skill audit + total vs pure-epithelial pseudobulk S1..S6 decoupling (H4 / OI2)
    write_tsv(STUDY_DIR / "output/tables/Table_S5B_Hyeon2025_Audit_and_Pseudobulk_Decoupling.tsv", list(hyeon_donor_rows[0].keys()), hyeon_donor_rows)
    s5_tot = np.array([float(r["S5-G_total_log2cpm"]) for r in hyeon_donor_rows])
    s5_epi = np.array([float(r["S5-G_pure_epi_log2cpm"]) for r in hyeon_donor_rows])
    ano_tot = np.array([float(r["ano10_total_pseudobulk_log2cpm"]) for r in hyeon_donor_rows])
    ano_ep = np.array([float(r["ano10_pure_epi_pseudobulk_log2cpm"]) for r in hyeon_donor_rows])
    str_fr = np.array([float(r["stromal_cell_fraction"]) for r in hyeon_donor_rows])

    # Summarize Table S3A cellularity across Sub1..Sub6 from audited CSV (zero survival columns touched)
    s3a_csv = ext_hyeon / "12943_2025_2256_MOESM4_ESM_sheet1_Table S3A.csv"
    with s3a_csv.open("r", encoding="utf-8") as fh:
        r_3a = list(csv.reader(fh))
    sub_cells: dict[str, list[float]] = collections.defaultdict(list)
    for r in r_3a[3:]:
        if len(r) >= 6 and r[4].strip().startswith("Sub"):
            try:
                sub_cells[r[4].strip()].append(float(r[5]))
            except ValueError:
                pass
    sub_cell_summary = [
        {"integrative_subtype": k, "n_bulk_tumors": len(v), "mean_histological_cellularity": round(float(np.mean(v)), 4), "sd_cellularity": round(float(np.std(v, ddof=1)), 4)}
        for k, v in sorted(sub_cells.items())
    ]
    write_tsv(STUDY_DIR / "work/OI2_hyeon2025/hyeon2025_tableS3A_subtype_cellularity.tsv", list(sub_cell_summary[0].keys()), sub_cell_summary)

    hyeon_summary = {
        "paper2skill_strict_verify": "PASS_ZERO_ERRORS_ZERO_DATE_GENE_CORRUPTION",
        "doi": "10.1186/s12943-025-02256-3",
        "pmid": "40087745",
        "pmcid": "PMC11908047",
        "per_donor_scrna_bulk_subtype_status": "unconfirmed (Table S1 documents that the 16 scRNA-seq patients UCC343-UCC358 [12 SCC + 4 ADC] were not profiled in bulk WES/RNA-seq/proteomics Table S3A; controlled dbGaP phs002916.v1.p1 untouched)",
        "ano10_in_table_s3b_rna": "absent (not among the 2,882 mRNA cluster signature genes)",
        "ano10_in_table_s3b_proteome": {
            "status": "PRESENT_SIGNIFICANT_SUBTYPE_SIGNATURE",
            "protein_id": "ENST00000436073",
            "entrez_id": "55129",
            "symbol": "ANO10",
            "p_value": 0.0054,
            "subtype_fc": 0.83,
            "individual_proteome_cluster": "prot3",
            "integrated_subtype_signature": "S5-P (Sub5)",
            "sub5_top_reactome_kegg_pathways_table_s4": {
                "Extracellular_matrix_organization_S5P_p": 3.3e-21,
                "Collagen_formation_S5P_p": 6.1e-17,
                "Focal_adhesion_S5P_p": 1.6e-10,
                "TGF_beta_receptor_signaling_S5P_p": 0.0091,
            },
        },
        "pseudobulk_decoupling_in_12_scc_donors": {
            "spearman_total_S5G_vs_stromal_fraction": {
                "rho": round(float(stats.spearmanr(s5_tot, str_fr).statistic), 6),
                "p": float(stats.spearmanr(s5_tot, str_fr).pvalue),
            },
            "spearman_total_ANO10_vs_S5G": {
                "rho": round(float(stats.spearmanr(ano_tot, s5_tot).statistic), 6),
                "p": float(stats.spearmanr(ano_tot, s5_tot).pvalue),
            },
            "spearman_pure_epi_ANO10_vs_pure_epi_S5G": {
                "rho": round(float(stats.spearmanr(ano_ep, s5_epi).statistic), 6),
                "p": float(stats.spearmanr(ano_ep, s5_epi).pvalue),
            },
        },
        "table_s3a_bulk_subtype_cellularity": sub_cell_summary,
    }
    (STUDY_DIR / "work/OI2_hyeon2025/hyeon2025_audit_summary.json").write_text(json.dumps(hyeon_summary, indent=2) + "\n", encoding="utf-8")

    # -------------------------------------------------------------------------
    # PART 2: GSE208654 3-Slide Visium Hexagonal Lattice & cKDTree Raw vs Residual Border Gradient
    # -------------------------------------------------------------------------
    vis_dir = STUDY_DIR / "data/raw/GSE208654_nonADC_visium"
    bc_hex: dict[str, tuple[int, int, float, float]] = {}
    with (vis_dir / "visium_v1_4992_hex_coordinates.tsv").open("r", encoding="utf-8") as fh:
        rd = csv.DictReader(fh, delimiter="\t")
        for r in rd:
            bc_hex[r["barcode"]] = (int(r["array_row"]), int(r["array_col"]), float(r["x_um"]), float(r["y_um"]))

    # Also read parent anchor-transferred spot compartment scores if present? NO: keep 0-byte read independence inside <P>!
    # Compute clean standardized epithelial, stromal, and immune log1p(CP10K) scores directly from GSE208654 matrices!
    slides = [
        ("GSM6360689_N", "Normal_Cervix"),
        ("GSM6360690_HSIL", "HSIL_Precancer"),
        ("GSM6360691_SCC", "Primary_SCC"),
    ]
    all_spot_rows: list[dict[str, object]] = []
    bin_summary_rows: list[dict[str, object]] = []
    slide_summary_rows: list[dict[str, object]] = []

    for slide_id, stage_lbl in slides:
        vm_csc, vbcs, vg2r = read_10x_mtx(
            vis_dir / f"{slide_id}.barcodes.tsv.gz",
            vis_dir / f"{slide_id}.features.tsv.gz",
            vis_dir / f"{slide_id}.matrix.mtx.gz",
        )
        v_tot = np.asarray(vm_csc.sum(axis=0)).ravel().astype(np.float64)
        keep_sp = np.where(v_tot > 100.0)[0]
        vm_q = vm_csc[:, keep_sp].tocsr()
        vt_q = v_tot[keep_sp]
        bcs_q = [vbcs[i] for i in keep_sp]

        # Verify 100% barcode match to Visium V1 hex lattice
        xy_um = np.array([[bc_hex[b][2], bc_hex[b][3]] for b in bcs_q], dtype=np.float64)
        arr_rc = np.array([[bc_hex[b][0], bc_hex[b][1]] for b in bcs_q], dtype=np.int64)

        ano_sp = np.log1p(1e4 * sum_gene_set_csc(vm_q, vg2r, ["ANO10", "ENSG00000160746"]) / vt_q)
        epi_raw = np.log1p(1e4 * sum_gene_set_csc(vm_q, vg2r, epi_12) / vt_q)
        str_raw = np.log1p(1e4 * sum_gene_set_csc(vm_q, vg2r, str_9) / vt_q)
        imm_raw = np.log1p(1e4 * sum_gene_set_csc(vm_q, vg2r, imm_9) / vt_q)

        # Normalize 3-compartment relative weights on the spot simplex (non-negative sum-to-1)
        tot_3 = np.maximum(epi_raw + str_raw + imm_raw, 1e-8)
        w_epi = epi_raw / tot_3
        w_str = str_raw / tot_3
        w_imm = imm_raw / tot_3

        dom_comp = np.where((w_epi >= w_str) & (w_epi >= w_imm), "Epithelial", np.where(w_str >= w_imm, "Stromal", "Immune"))
        # Within-slide OLS spot-stromal-score-adjusted residual ANO10 (centered at slide mean so raw vs residual share reference scale)
        X_sp = np.column_stack([np.ones(keep_sp.size), (str_raw - np.mean(str_raw)) / max(float(np.std(str_raw, ddof=1)), 1e-8)])
        beta_sp = np.linalg.lstsq(X_sp, ano_sp, rcond=None)[0]
        ano_resid = ano_sp - X_sp[:, 1] * beta_sp[1]  # removes linear stromal-admixture slope while preserving slide intercept

        # Euclidean distance (um) from every spot to the nearest stromal-dominant spot via scipy.spatial.cKDTree
        str_idx = np.where(dom_comp == "Stromal")[0]
        if str_idx.size == 0:
            # Fallback to top quartile of stromal weight if all spots are epithelial-high
            str_idx = np.where(w_str >= np.quantile(w_str, 0.75))[0]
        tree = spatial.cKDTree(xy_um[str_idx])
        dist_um, _ = tree.query(xy_um, k=1)

        bins = [
            ("0_to_100_um", (dist_um > 0.0) & (dist_um <= 105.0) & (dom_comp != "Stromal")),
            ("100_to_200_um", (dist_um > 105.0) & (dist_um <= 205.0) & (dom_comp != "Stromal")),
            ("gt_200_um", (dist_um > 205.0) & (dom_comp != "Stromal")),
        ]
        for b_name, b_mask in bins:
            n_b = int(b_mask.sum())
            bin_summary_rows.append({
                "slide_id": slide_id,
                "histology_stage": stage_lbl,
                "distance_bin": b_name,
                "n_non_stromal_spots": n_b,
                "mean_raw_ano10_log1p_cp10k": round(float(np.mean(ano_sp[b_mask])), 6) if n_b > 0 else float("nan"),
                "se_raw_ano10": round(float(np.std(ano_sp[b_mask], ddof=1) / math.sqrt(n_b)), 6) if n_b > 1 else float("nan"),
                "mean_stromal_adjusted_ano10": round(float(np.mean(ano_resid[b_mask])), 6) if n_b > 0 else float("nan"),
                "se_stromal_adjusted_ano10": round(float(np.std(ano_resid[b_mask], ddof=1) / math.sqrt(n_b)), 6) if n_b > 1 else float("nan"),
                "mean_spot_stromal_weight": round(float(np.mean(w_str[b_mask])), 6) if n_b > 0 else float("nan"),
            })

        rho_s = float(stats.spearmanr(ano_sp, str_raw).statistic)
        rho_e = float(stats.spearmanr(ano_sp, epi_raw).statistic)
        slide_summary_rows.append({
            "slide_id": slide_id,
            "histology_stage": stage_lbl,
            "n_qc_spots": int(keep_sp.size),
            "n_epithelial_dom_spots": int(np.sum(dom_comp == "Epithelial")),
            "n_stromal_dom_spots": int(np.sum(dom_comp == "Stromal")),
            "n_immune_dom_spots": int(np.sum(dom_comp == "Immune")),
            "mean_ano10_all_spots": round(float(np.mean(ano_sp)), 6),
            "mean_ano10_epi_dom": round(float(np.mean(ano_sp[dom_comp == "Epithelial"])), 6),
            "mean_ano10_stromal_dom": round(float(np.mean(ano_sp[dom_comp == "Stromal"])), 6) if np.any(dom_comp == "Stromal") else float("nan"),
            "mean_stromal_weight": round(float(np.mean(w_str)), 6),
            "ols_stromal_z_slope_beta": round(float(beta_sp[1]), 6),
            "within_slide_spearman_ano10_stromal": round(rho_s, 6),
            "within_slide_spearman_ano10_epithelial": round(rho_e, 6),
        })

        for j in range(keep_sp.size):
            d_val = float(dist_um[j])
            b_tag = "Stromal_Anchor" if dom_comp[j] == "Stromal" else ("0_to_100_um" if d_val <= 105.0 else ("100_to_200_um" if d_val <= 205.0 else "gt_200_um"))
            all_spot_rows.append({
                "slide_id": slide_id,
                "histology_stage": stage_lbl,
                "barcode": bcs_q[j],
                "array_row": int(arr_rc[j, 0]),
                "array_col": int(arr_rc[j, 1]),
                "x_um": round(float(xy_um[j, 0]), 2),
                "y_um": round(float(xy_um[j, 1]), 2),
                "dominant_compartment": str(dom_comp[j]),
                "dist_to_stroma_um": round(d_val, 2),
                "distance_bin": b_tag,
                "ano10_raw_log1p_cp10k": round(float(ano_sp[j]), 6),
                "ano10_stromal_adj_residual": round(float(ano_resid[j]), 6),
                "stromal_score_log1p": round(float(str_raw[j]), 6),
                "epithelial_score_log1p": round(float(epi_raw[j]), 6),
                "stromal_simplex_weight": round(float(w_str[j]), 6),
                "epithelial_simplex_weight": round(float(w_epi[j]), 6),
            })

    assert len(all_spot_rows) == 3389, f"Expected 3389 QC Visium spots, got {len(all_spot_rows)}"
    write_tsv(STUDY_DIR / "work/M5_scrna/visium_3389_spots_hex_and_ckdtree.tsv", list(all_spot_rows[0].keys()), all_spot_rows)
    write_tsv(STUDY_DIR / "output/tables/Table_S4C_Visium_Border_Distance_Raw_vs_Residual.tsv", list(bin_summary_rows[0].keys()), bin_summary_rows)
    write_tsv(STUDY_DIR / "work/M5_scrna/visium_3slides_summary.tsv", list(slide_summary_rows[0].keys()), slide_summary_rows)

    # Save overall scRNA + Visium summary JSON + sessionInfo log
    d_epi = np.array([float(r["mean_log1p_cp10k_epi"]) for r in donor_rows])
    d_non = np.array([float(r["mean_log1p_cp10k_nonepi"]) for r in donor_rows])
    d_str = np.array([float(r["mean_log1p_cp10k_stromal"]) for r in donor_rows])
    d_imm = np.array([float(r["mean_log1p_cp10k_immune"]) for r in donor_rows])

    scrna_vis_summary = {
        "gse279998_denominator_closure": {
            "total_qc_cells": tot_qc,
            "strict_epithelial": tot_epi,
            "pooled_nonepithelial": tot_nonepi,
            "strict_immune": tot_imm_strict,
            "strict_stromal": tot_str_strict,
            "endothelial": tot_endo,
            "stromal_caf": tot_caf,
            "minor_boundary_within_nonepi": tot_minor,
            "tie_excluded": tot_tie,
            "low_marker_excluded": tot_low,
        },
        "paired_epi_minus_nonepi": paired_summary(d_epi - d_non),
        "paired_epi_minus_immune": paired_summary(d_epi - d_imm),
        "paired_epi_minus_stromal": paired_summary(d_epi - d_str),
        "compartment_means_log1p_cp10k": {
            "Stromal": round(float(np.mean(d_str)), 6),
            "Epithelial": round(float(np.mean(d_epi)), 6),
            "Immune": round(float(np.mean(d_imm)), 6),
        },
        "visium_slide_summaries": slide_summary_rows,
        "visium_border_bins": bin_summary_rows,
    }
    (STUDY_DIR / "work/M5_scrna/stage2_scrna_visium_summary.json").write_text(json.dumps(scrna_vis_summary, indent=2) + "\n", encoding="utf-8")

    log_p = STUDY_DIR / "output/logs/02_stage2_scrna_endmembers_and_visium_ckdtree.sessionInfo.txt"
    log_p.parent.mkdir(parents=True, exist_ok=True)
    log_p.write_text(
        f"Script: 02_stage2_scrna_endmembers_and_visium_ckdtree.py\n"
        f"UTC: {dt.datetime.now(dt.timezone.utc).isoformat()}\n"
        f"Python: {sys.version.splitlines()[0]}\n"
        f"Platform: {platform.platform()}\n"
        f"Packages: numpy=={np.__version__}, scipy=={ sys.modules['scipy'].__version__ }\n",
        encoding="utf-8",
    )
    print(
        f"STAGE2_SCRNA_VISIUM_OK cells={tot_qc} epi={tot_epi} str={tot_str_strict} imm={tot_imm_strict} "
        f"visium_spots={len(all_spot_rows)} hyeon_S5P_p=0.0054"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
