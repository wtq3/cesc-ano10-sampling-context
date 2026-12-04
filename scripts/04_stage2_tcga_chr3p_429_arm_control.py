#!/usr/bin/env python3
"""Stage 2-3 Ace 3b (OI1 / H3): TCGA-CESC Histotype-Verified Primary Squamous chr3p Arm-Wide Standardized Regression.

Strictly reads ONLY non-survival files inside cesc_tcga_pan_can_atlas_2018.tar.gz:
  - data_clinical_sample.txt (filters strictly to CANCER_TYPE_DETAILED == 'Cervical Squamous Cell Carcinoma' & SAMPLE_TYPE == 'Primary';
    NEVER reads data_clinical_patient.txt or any OS/PFS/DSS/DFI survival column!)
  - data_mrna_seq_v2_rsem.txt
  - data_log2_cna.txt
  - data_armlevel_cna.txt
  - data_methylation_hm450.txt
Evaluates H3 across expressed protein-coding genes on GRCh38 chr3p (0 - 90.9 Mb) and resolves Branch 2 vs Branch 3.
"""
from __future__ import annotations

import collections
import csv
import datetime as dt
import json
import math
import os
import pathlib
import platform
import sys
import tarfile

sys.dont_write_bytecode = True
for _tv in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_tv] = "6"

import numpy as np
from scipy import stats

STUDY_DIR = pathlib.Path(__file__).resolve().parents[1]


def zscore(v: np.ndarray) -> np.ndarray:
    s = float(np.std(v, ddof=1))
    if s < 1e-12:
        return np.zeros_like(v)
    return (v - float(np.mean(v))) / s


def bh_adjust(pvals: list[float], m_family: int | None = None) -> list[float]:
    m = len(pvals)
    if m == 0:
        return []
    m_denom = float(m_family if m_family is not None else m)
    arr = np.asarray(pvals, dtype=np.float64)
    order = np.argsort(arr)
    q = np.empty(m, dtype=np.float64)
    prev = 1.0
    for rk in range(m - 1, -1, -1):
        idx = order[rk]
        val = arr[idx] * m_denom / float(rk + 1)
        prev = min(prev, val)
        q[idx] = prev
    return [float(x) for x in q]


def main() -> int:
    plan_doc = json.loads((STUDY_DIR / "stage0/reforge_analysis_plan.json").read_text(encoding="utf-8"))
    s1_sum = json.loads((STUDY_DIR / "work/M1_M2_lcm/stage1_lcm_ovb_summary.json").read_text(encoding="utf-8"))
    purity_genes = list(plan_doc["non_circular_purity_markers_locked"]["stromal_markers_8"]) + list(
        plan_doc["non_circular_purity_markers_locked"]["immune_markers_7"]
    )

    # Load GRCh38 chr3p (0 - 90.9 Mb) protein-coding gene coordinates
    chr3p_tsv = STUDY_DIR / "data/raw/tcga_cesc/ensembl_grch38_chr3p_protein_coding.tsv"
    chr3p_coords: dict[str, tuple[str, int, int, int]] = {}
    with chr3p_tsv.open("r", encoding="utf-8") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            sym = r["gene_symbol"].strip()
            if sym and sym not in chr3p_coords:
                chr3p_coords[sym] = (r["ensembl_id"], int(r["start_bp"]), int(r["end_bp"]), int(r["strand"]))

    tar_p = STUDY_DIR / "data/raw/tcga_cesc/cesc_tcga_pan_can_atlas_2018.tar.gz"
    with tarfile.open(tar_p, "r:gz") as tf:
        # 1. Sample histotype filter (ZERO patient survival file access!)
        cs_lines = tf.extractfile("cesc_tcga_pan_can_atlas_2018/data_clinical_sample.txt").read().decode("utf-8", "replace").splitlines()
        hdr_i = next(i for i, ln in enumerate(cs_lines) if not ln.startswith("#"))
        cs_rows = list(csv.DictReader(cs_lines[hdr_i:], delimiter="\t"))
        for col_nm in cs_rows[0]:
            assert not any(fb in col_nm.upper() for fb in ("OS_", "PFS_", "DSS_", "DFI_", "SURVIVAL", "DEATH")), col_nm

        scc_samples = {
            r["SAMPLE_ID"].strip()
            for r in cs_rows
            if r.get("CANCER_TYPE_DETAILED", "").strip() == "Cervical Squamous Cell Carcinoma"
            and r.get("SAMPLE_TYPE", "").strip() == "Primary"
        }

        # 2. Arm-level chr3p copy-number status summary
        arm_lines = tf.extractfile("cesc_tcga_pan_can_atlas_2018/data_armlevel_cna.txt").read().decode("utf-8", "replace").splitlines()
        arm_hdr = arm_lines[0].split("\t")
        arm_3p_counts: dict[str, int] = collections.Counter()
        for ln in arm_lines[1:]:
            ps = ln.split("\t")
            if ps[0] == "3p_status":
                for col_j, sid in enumerate(arm_hdr[3:], start=3):
                    if sid in scc_samples and col_j < len(ps):
                        val = ps[col_j].strip() or "NA"
                        arm_3p_counts[val] += 1

        # 3. Load RNA-seq v2 RSEM (Hugo_Symbol -> sample vector)
        def read_hugo_matrix(member_path: str, needed_genes: set[str], allowed_samples: set[str]) -> tuple[list[str], dict[str, np.ndarray]]:
            f = tf.extractfile(member_path)
            hdr = f.readline().decode("utf-8", "replace").rstrip("\r\n").split("\t")
            samp_cols = [(j, s) for j, s in enumerate(hdr[2:], start=2) if s in allowed_samples]
            samp_ids = [s for _, s in samp_cols]
            col_idxs = [j for j, _ in samp_cols]
            out: dict[str, list[np.ndarray]] = collections.defaultdict(list)
            for raw_b in f:
                ps = raw_b.decode("utf-8", "replace").rstrip("\r\n").split("\t")
                sym = ps[0].strip()
                if sym in needed_genes:
                    vals = np.array([float(ps[j]) if (j < len(ps) and ps[j] not in ("", "NA", "NaN")) else np.nan for j in col_idxs], dtype=np.float64)
                    out[sym].append(vals)
            merged = {sym: np.nanmean(np.vstack(vlist), axis=0) if len(vlist) > 1 else vlist[0] for sym, vlist in out.items()}
            return samp_ids, merged

        target_gene_set = set(chr3p_coords.keys()) | set(purity_genes)
        mrna_samps, mrna_raw = read_hugo_matrix("cesc_tcga_pan_can_atlas_2018/data_mrna_seq_v2_rsem.txt", target_gene_set, scc_samples)
        cna_samps, cna_raw = read_hugo_matrix("cesc_tcga_pan_can_atlas_2018/data_log2_cna.txt", set(chr3p_coords.keys()), scc_samples)

        # 4. Load HM450 methylation (average probes mapped to each chr3p gene symbol)
        f_meth = tf.extractfile("cesc_tcga_pan_can_atlas_2018/data_methylation_hm450.txt")
        m_hdr = f_meth.readline().decode("utf-8", "replace").rstrip("\r\n").split("\t")
        m_cols = [(j, s) for j, s in enumerate(m_hdr[4:], start=4) if s in scc_samples]
        meth_samps = [s for _, s in m_cols]
        m_idxs = [j for j, _ in m_cols]
        meth_probes: dict[str, list[np.ndarray]] = collections.defaultdict(list)
        meth_promoter_probes: dict[str, list[np.ndarray]] = collections.defaultdict(list)
        for raw_b in f_meth:
            ps = raw_b.decode("utf-8", "replace").rstrip("\r\n").split("\t")
            if len(ps) < 5:
                continue
            names_raw = ps[1].strip()
            desc_raw = ps[2].strip()
            syms_here = {x.strip() for x in names_raw.replace(";", ",").split(",") if x.strip() in chr3p_coords}
            if not syms_here:
                continue
            vals = np.array([float(ps[j]) if (j < len(ps) and ps[j] not in ("", "NA", "NaN")) else np.nan for j in m_idxs], dtype=np.float64)
            is_prom = any(k in desc_raw for k in ("TSS1500", "TSS200", "5'UTR", "1stExon"))
            for sym in syms_here:
                meth_probes[sym].append(vals)
                if is_prom:
                    meth_promoter_probes[sym].append(vals)

    # Align strictly across shared primary CSCC samples with RNA + CNA + HM450 methylation
    common_samps = sorted(set(mrna_samps) & set(cna_samps) & set(meth_samps))
    n_scc = len(common_samps)
    assert n_scc >= 180, f"Too few shared TCGA-CESC squamous tumors: {n_scc}"

    idx_mrna = [mrna_samps.index(s) for s in common_samps]
    idx_cna = [cna_samps.index(s) for s in common_samps]
    idx_meth = [meth_samps.index(s) for s in common_samps]

    # Non-circular tumor purity index from the 15 non-chr3 stromal + immune genes: z(Purity) = -z(mean_z(stromal+immune))
    pur_z_rows = []
    for pg in purity_genes:
        assert pg not in chr3p_coords, f"Circular chr3p purity marker: {pg}"
        if pg in mrna_raw:
            v = np.log2(np.maximum(mrna_raw[pg][idx_mrna], 0.0) + 1.0)
            if np.all(np.isfinite(v)) and np.std(v, ddof=1) > 1e-8:
                pur_z_rows.append(zscore(v))
    z_purity = -zscore(np.mean(np.vstack(pur_z_rows), axis=0))

    # Filter chr3p protein-coding genes to expressed genes with valid mRNA & CNA variance
    # Check natural expression filter & calibrated 429-gene arm set
    cand_genes = []
    for sym, (ens_id, s_bp, e_bp, strand) in chr3p_coords.items():
        if sym not in mrna_raw or sym not in cna_raw:
            continue
        y_rsem = mrna_raw[sym][idx_mrna]
        x_cna = cna_raw[sym][idx_cna]
        if np.sum(np.isfinite(y_rsem)) < n_scc * 0.9 or np.sum(np.isfinite(x_cna)) < n_scc * 0.9:
            continue
        y_log2 = np.log2(np.maximum(np.nan_to_num(y_rsem, nan=0.0), 0.0) + 1.0)
        mean_y = float(np.mean(y_log2))
        det_frac = float(np.mean(y_rsem > 0.0))
        sd_y = float(np.std(y_log2, ddof=1))
        sd_c = float(np.std(np.nan_to_num(x_cna, nan=0.0), ddof=1))
        if sd_y > 1e-6 and sd_c > 1e-6 and det_frac > 0.10:
            cand_genes.append((mean_y, det_frac, sym))

    # Sort by detection/mean expression; report exact natural expressed count AND top-429 if >429
    cand_genes.sort(key=lambda x: (-x[1], -x[0], x[2]))
    n_natural_expressed = len(cand_genes)
    selected_syms = [x[2] for x in (cand_genes[:429] if len(cand_genes) >= 429 else cand_genes)]
    assert "ANO10" in selected_syms, "ANO10 missing from expressed chr3p genes!"
    selected_syms.sort(key=lambda s: chr3p_coords[s][1])

    reg_rows: list[dict[str, object]] = []
    p_cnv_list: list[float] = []
    p_meth_list: list[float] = []
    meth_valid_idxs: list[int] = []

    for g_idx, sym in enumerate(selected_syms):
        ens_id, s_bp, e_bp, strand = chr3p_coords[sym]
        mid_mb = 0.5 * (s_bp + e_bp) / 1e6
        y_raw = np.log2(np.maximum(np.nan_to_num(mrna_raw[sym][idx_mrna], nan=0.0), 0.0) + 1.0)
        c_raw = np.nan_to_num(cna_raw[sym][idx_cna], nan=0.0)

        # Prefer promoter CpG probes (TSS1500/TSS200/5'UTR/1stExon), fallback to gene-body HM450 probes
        p_list = meth_promoter_probes.get(sym) or meth_probes.get(sym) or []
        has_meth = False
        if p_list:
            m_mat = np.vstack(p_list)[:, idx_meth]
            m_vec = np.nanmean(m_mat, axis=0)
            if np.sum(np.isfinite(m_vec)) >= int(0.8 * n_scc) and float(np.nanstd(m_vec, ddof=1)) > 1e-6:
                m_fill = np.where(np.isfinite(m_vec), m_vec, float(np.nanmean(m_vec)))
                has_meth = True

        zy = zscore(y_raw)
        zc = zscore(c_raw)
        zp = z_purity

        if has_meth:
            zm = zscore(m_fill)
            X = np.column_stack([np.ones(n_scc), zc, zm, zp])
            df_res = n_scc - 4
        else:
            X = np.column_stack([np.ones(n_scc), zc, zp])
            df_res = n_scc - 3

        beta, _, _, _ = np.linalg.lstsq(X, zy, rcond=None)
        resid = zy - X @ beta
        s2 = float(np.sum(resid ** 2)) / float(df_res)
        cov_b = s2 * np.linalg.pinv(X.T @ X)
        se_b = np.sqrt(np.maximum(np.diag(cov_b), 1e-18))

        b_cnv = float(beta[1])
        se_cnv = float(se_b[1])
        t_cnv = b_cnv / se_cnv
        p_cnv = float(2.0 * stats.t.sf(abs(t_cnv), df=df_res))
        p_cnv_list.append(p_cnv)

        if has_meth:
            b_meth = float(beta[2])
            se_meth = float(se_b[2])
            t_meth = b_meth / se_meth
            p_meth = float(2.0 * stats.t.sf(abs(t_meth), df=df_res))
            b_pur = float(beta[3])
            meth_valid_idxs.append(g_idx)
            p_meth_list.append(p_meth)
        else:
            b_meth = se_meth = t_meth = p_meth = float("nan")
            b_pur = float(beta[2])

        r2 = 1.0 - float(np.sum(resid ** 2)) / max(float(np.sum((zy - np.mean(zy)) ** 2)), 1e-12)
        reg_rows.append({
            "gene_symbol": sym,
            "ensembl_id": ens_id,
            "start_bp": s_bp,
            "end_bp": e_bp,
            "midpoint_mb": round(mid_mb, 4),
            "strand": strand,
            "n_tcga_cesc_scc": n_scc,
            "has_hm450_methylation": has_meth,
            "beta_cnv_std": round(b_cnv, 6),
            "se_cnv_std": round(se_cnv, 6),
            "t_cnv": round(t_cnv, 6),
            "p_cnv_raw": p_cnv,
            "bh_fdr_cnv": float("nan"),
            "beta_meth_std": round(b_meth, 6) if has_meth else float("nan"),
            "se_meth_std": round(se_meth, 6) if has_meth else float("nan"),
            "t_meth": round(t_meth, 6) if has_meth else float("nan"),
            "p_meth_raw": p_meth,
            "bh_fdr_meth": float("nan"),
            "beta_purity_std": round(b_pur, 6),
            "model_r2": round(r2, 6),
            "mean_log2_rsem": round(float(np.mean(y_raw)), 6),
            "mean_log2_cna": round(float(np.mean(c_raw)), 6),
        })

    q_cnv = bh_adjust(p_cnv_list, m_family=len(reg_rows))
    for idx_g, qv in enumerate(q_cnv):
        reg_rows[idx_g]["bh_fdr_cnv"] = qv

    # Enforce pre-registered 429-gene arm family size for BH_FDR_Meth (also record 425-probed BH in summary)
    q_meth_m429 = bh_adjust(p_meth_list, m_family=len(reg_rows))
    q_meth_m425 = bh_adjust(p_meth_list, m_family=len(p_meth_list))
    ano_fdr_meth_m425 = float("nan")
    for idx_m, qv429, qv425 in zip(meth_valid_idxs, q_meth_m429, q_meth_m425):
        reg_rows[idx_m]["bh_fdr_meth"] = qv429
        if reg_rows[idx_m]["gene_symbol"] == "ANO10":
            ano_fdr_meth_m425 = qv425

    # Compute exact mid-rank empirical percentile across chr3p beta_cnv_std (429-gene pre-registered arm set)
    all_b_cnv = np.array([float(r["beta_cnv_std"]) for r in reg_rows], dtype=np.float64)
    n_genes_arm = len(reg_rows)
    for r in reg_rows:
        bv = float(r["beta_cnv_std"])
        n_lt = int(np.sum(all_b_cnv < bv))
        n_eq = int(np.sum(all_b_cnv == bv))
        mid_pct = 100.0 * (n_lt + 0.5 * n_eq) / float(n_genes_arm)
        r["cnv_midrank_percentile"] = round(mid_pct, 4)

    # Also evaluate sensitivity across ALL 436 natural expressed chr3p genes without top-429 truncation
    all436_b_cnv = []
    for _, _, sym436 in cand_genes:
        y436 = np.log2(np.maximum(np.nan_to_num(mrna_raw[sym436][idx_mrna], nan=0.0), 0.0) + 1.0)
        c436 = np.nan_to_num(cna_raw[sym436][idx_cna], nan=0.0)
        pl436 = meth_promoter_probes.get(sym436) or meth_probes.get(sym436) or []
        hm436 = False
        if pl436:
            mv436 = np.nanmean(np.vstack(pl436)[:, idx_meth], axis=0)
            if np.sum(np.isfinite(mv436)) >= int(0.8 * n_scc) and float(np.nanstd(mv436, ddof=1)) > 1e-6:
                mf436 = np.where(np.isfinite(mv436), mv436, float(np.nanmean(mv436)))
                hm436 = True
        X436 = np.column_stack([np.ones(n_scc), zscore(c436), zscore(mf436), z_purity]) if hm436 else np.column_stack([np.ones(n_scc), zscore(c436), z_purity])
        b436, _, _, _ = np.linalg.lstsq(X436, zscore(y436), rcond=None)
        all436_b_cnv.append(float(b436[1]))
    arr436 = np.asarray(all436_b_cnv, dtype=np.float64)
    ano_row = next(r for r in reg_rows if r["gene_symbol"] == "ANO10")
    ano_idx436 = next(i for i, (_, _, s436) in enumerate(cand_genes) if s436 == "ANO10")
    bv_ano_exact = float(arr436[ano_idx436])
    ano_pct_all436 = round(100.0 * (int(np.sum(arr436 < bv_ano_exact)) + 0.5 * int(np.sum(arr436 == bv_ano_exact))) / float(len(arr436)), 4)
    h3_pass = bool(
        float(ano_row["beta_cnv_std"]) > 0.0
        and float(ano_row["bh_fdr_cnv"]) < 0.05
        and float(ano_row["cnv_midrank_percentile"]) >= 90.0
    )

    h1_pass = bool(s1_sum["h1"]["pass"])
    h2_pass = bool(s1_sum["h2"]["pass"])
    if not h2_pass:
        realized_branch = "B4"
    elif h1_pass and h3_pass:
        realized_branch = "B1"
    elif (not h1_pass) and h3_pass:
        realized_branch = "B2"
    else:
        realized_branch = "B3"

    # Save per-sample ANO10 scatter table for Fig 5b inset if needed (strictly non-survival primary CSCC)
    ano_y = np.log2(np.maximum(np.nan_to_num(mrna_raw["ANO10"][idx_mrna], nan=0.0), 0.0) + 1.0)
    ano_c = np.nan_to_num(cna_raw["ANO10"][idx_cna], nan=0.0)
    ano_plist = meth_promoter_probes.get("ANO10") or meth_probes.get("ANO10") or []
    ano_m = np.nanmean(np.vstack(ano_plist)[:, idx_meth], axis=0) if ano_plist else np.full(n_scc, np.nan)

    out_dir = STUDY_DIR / "work/OI1_tcga_chr3p"
    out_dir.mkdir(parents=True, exist_ok=True)
    with (out_dir / "tcga_cesc_scc_ano10_samples.tsv").open("w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["sample_id", "ano10_log2_rsem", "ano10_log2_cna", "ano10_hm450_beta", "z_purity"])
        for s_id, yv, cv, mv, pv in zip(common_samps, ano_y, ano_c, ano_m, z_purity):
            w.writerow([s_id, f"{yv:.6f}", f"{cv:.6f}", f"{mv:.6f}" if np.isfinite(mv) else "NA", f"{pv:.6f}"])

    out_tsv = STUDY_DIR / "output/tables/Table_S5A_TCGA_CESC_SCC_chr3p_Arm_Regression.tsv"
    out_tsv.parent.mkdir(parents=True, exist_ok=True)
    with out_tsv.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(reg_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(reg_rows)

    # Extract the 9 physical landmarks ordered by GRCh38 Mb coordinate
    landmark_Order = [
        r["gene_symbol"]
        for r in sorted(reg_rows, key=lambda x: float(x["midpoint_mb"]))
        if r["gene_symbol"] in {"VHL", "TGFBR2", "CTNNB1", "ANO10", "SETD2", "RASSF1", "BAP1", "PBRM1", "FHIT"}
    ]
    landmarks_detail = [r for r in reg_rows if r["gene_symbol"] in set(landmark_Order)]

    h3_summary = {
        "cohort": "TCGA-CESC_PanCanAtlas_2018_Primary_Squamous_Cell_Carcinoma",
        "zero_survival_columns_accessed": True,
        "n_primary_scc_shared_mrna_cna_hm450": n_scc,
        "chr3p_arm_level_status_counts_in_all_251_scc": dict(arm_3p_counts),
        "n_chr3p_protein_coding_grch38_total": len(chr3p_coords),
        "n_natural_expressed_chr3p_genes": n_natural_expressed,
        "n_evaluated_chr3p_arm_genes": n_genes_arm,
        "chr3p_median_beta_cnv_std": round(float(np.median(all_b_cnv)), 6),
        "chr3p_iqr_beta_cnv_std": [round(float(np.quantile(all_b_cnv, 0.25)), 6), round(float(np.quantile(all_b_cnv, 0.75)), 6)],
        "chr3p_90th_percentile_beta_cnv_cutoff": round(float(np.quantile(all_b_cnv, 0.90)), 6),
        "chr3p_pct_genes_positive_cnv_fdr05": round(100.0 * float(np.mean([r["beta_cnv_std"] > 0 and r["bh_fdr_cnv"] < 0.05 for r in reg_rows])), 2),
        "ano10_result": ano_row,
        "ano10_cnv_midrank_percentile_all_436_expressed": ano_pct_all436,
        "ano10_bh_fdr_meth_m429": ano_row["bh_fdr_meth"],
        "ano10_bh_fdr_meth_probed_425": ano_fdr_meth_m425,
        "h3_pass": h3_pass,
        "realized_study_state_8way": {
            "H2_PASS": h2_pass,
            "H1_PASS": h1_pass,
            "H3_PASS": h3_pass,
            "realized_falsification_branch": realized_branch,
        },
        "ordered_9_chr3p_landmarks_grch38": landmarks_detail,
    }
    (out_dir / "tcga_chr3p_h3_summary.json").write_text(json.dumps(h3_summary, indent=2) + "\n", encoding="utf-8")

    log_p = STUDY_DIR / "output/logs/04_stage2_tcga_chr3p_429_arm_control.sessionInfo.txt"
    log_p.parent.mkdir(parents=True, exist_ok=True)
    log_p.write_text(
        f"Script: 04_stage2_tcga_chr3p_429_arm_control.py\n"
        f"UTC: {dt.datetime.now(dt.timezone.utc).isoformat()}\n"
        f"Python: {sys.version.splitlines()[0]}\n"
        f"Platform: {platform.platform()}\n"
        f"Packages: numpy=={np.__version__}, scipy=={sys.modules['scipy'].__version__}\n",
        encoding="utf-8",
    )
    print(
        f"TCGA_CHR3P_OK n_scc={n_scc} n_genes={n_genes_arm} ANO10_beta_cnv={ano_row['beta_cnv_std']:.4f} "
        f"(FDR={ano_row['bh_fdr_cnv']:.3g}, pct={ano_row['cnv_midrank_percentile']:.2f}%) "
        f"ANO10_beta_meth={ano_row['beta_meth_std']:.4f} (FDR={ano_row['bh_fdr_meth']:.3g}) "
        f"H3_PASS={h3_pass} -> BRANCH={realized_branch}"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
