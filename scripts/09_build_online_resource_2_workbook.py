#!/usr/bin/env python3
"""
Compile Online Resource 2 (10142_ESM2.xlsx) directly from the 24 bundled TSV tables in ./output/tables/,
preserving the full 36-row Online_Resource_2_Index cover sheet and native numeric/boolean Excel cell types.
"""
from __future__ import annotations

import argparse
import csv
import re
import subprocess
from pathlib import Path
import openpyxl
from openpyxl.styles import Alignment, Border, Font, PatternFill, Side
from openpyxl.utils import get_column_letter

REPO_ROOT = Path(__file__).resolve().parent.parent
TBL_DIR = REPO_ROOT / "output" / "tables"
DEFAULT_OUT_XLSX = REPO_ROOT / "output" / "Online_Resource_2_10142_ESM2.xlsx"

FONT_HDR = Font(name="Arial", size=10, bold=True, color="FFFFFF")
FONT_TTL = Font(name="Arial", size=12, bold=True, color="1F2D3D")
FONT_SUB = Font(name="Arial", size=10, bold=True, color="1F2D3D")
FONT_REG = Font(name="Arial", size=9.5, bold=False, color="1F2328")
FILL_HDR = PatternFill("solid", fgColor="2F4858")
FILL_META = PatternFill("solid", fgColor="F2F5F8")
FILL_ZEB = PatternFill("solid", fgColor="F9FAFB")
THIN_SIDE = Side(border_style="thin", color="D0D7DE")
BORDER_DATA = Border(left=THIN_SIDE, right=THIN_SIDE, top=THIN_SIDE, bottom=THIN_SIDE)

CANONICAL_SHEETS = [
    ('Table_S1', 'Fig. 1, Methods, Note S1', 'AUROC, Z, partial r, P, sample counts', 'Selection/retention specimen accounting, 83-row classifier archive summary, 250-gene scTenifoldKnk summary, GSE208653 8-of-9 donor histology breakdown (1 adenocarcinoma GSM6360688 excluded), 4 pathway partial correlations, and TCGA-CESC 251->212 / 244->211 sample accounting'),
    ('Table_S2A_PureLCM_H1_H2', 'Table 1, Fig. 2b–d', "log2 intensity, log2/grade, Cohen's d", 'GSE63514 n=120 five-group pure-LCM contrasts (residual df=115; limma moderated df=115.98), post-hoc difference-in-differences, 8-array (>80% tumour) whole-section comparison, and GSE9750 n=53 contrast (residual df=51; limma moderated df=57.91)'),
    ('Table_S2B_ANO_Family_LCM', 'Fig. 2e', 'log2/grade, log2FC, BH q', 'ANO1–ANO10 slopes and contrasts on GPL570 (10/10 measured) and GPL96 (4/10 measured: ANO1, ANO2, ANO3, ANO10; 6 Not measured: ANO4–ANO9) with nominal P and numeric 10-gene / 4-gene BH q-values'),
    ('Table_S2C_Probe_Mapping', 'Methods, Note S2', 'Interquartile range (log2)', 'Official NCBI GPL570 and GPL96 probe-to-HGNC mapping across analytical subsets, documenting probe 203507_at (CD68)'),
    ('Table_S2D_PerSpecimen_Bulk', 'Fig. 2a,b,d', 'log2 intensity', 'All 128 GSE63514 specimens and 53 GSE9750 specimens with GSM accession, histological group, dissection/subset note, and ANO10 (218910_at) expression'),
    ('Table_S3A_MultiCohort_OVB', 'Table 1, Fig. 3a,b, Fig. 7a', "Cohen's d, signed Retention (%), AUROC, Q, I², Z", 'Multi-cohort marker-adjusted contrasts under unified 8+6 and 8+7 (CD68-recovered) panels (signed retention = [adjusted d / unadjusted d] x 100%) with conditional fixed-SD and B = 6,000 bootstrap 95% CIs, pre-computed GSE52903 discovery-stage summary row (adjusted-d SE = 0.3003 at df = 64; 43.4% ratio has no CI), and numeric cross-cohort heterogeneity/Wald columns AL:AP (Q = 55.02, df = 2, I² = 96.4%, Wald Z = −2.574, P = 0.0100)'),
    ('Table_S3B_Forward_Simplex', 'Results, Fig. 3d, Fig. S1c', 'Signed Retention (%)', 'Order-invariant 5-point marginal quadrature 15-point mixture slice (signed retention = [adjusted d / unadjusted d] x 100%; analytical 100% symmetric baseline, B=5,000 donor-bootstrap 95% CI, 12-donor LOO, 4-endmember endothelial-split slice [col J, 112.0%–179.5%], 8+7 check [col K], and 4-parameter asymmetric envelope bounds [cells O2:P2, 105.1%–181.5%])'),
    ('Table_S3C_Simplex_209Grid', 'Fig. 3c', 'Simplex weights, Retention (%)', 'Complete 209-point 2D barycentric simplex grids for stroma-rich normal mucosa and post-hoc stroma-trimmed ectocervix controls'),
    ('Table_S3D_c0_Background_Scan', 'Fig. S1d', 'CPM, Retention (%)', '6-point additive microarray background pseudocount scan (c0 = 1, 2, 5, 10, 20, 40 CPM)'),
    ('Table_S3E_12Donor_Endmembers', 'Fig. 3c,d, Fig. S1c,d', 'Linear CPM', '12-donor linear CPM compartment endmembers across ANO10 and the unified 8+6 marker panel in GSE279998'),
    ('Table_S4A_scRNA_12Donors', 'Table 1, Fig. 4a, Fig. 7a, Fig. S1a,b, Fig. S3b,c', 'Cell counts, ln(CP10K+1), log2(CPM+1), %', '12-donor GSE279998 raw->QC->assigned barcode accounting, mito/nGene quantiles, 3 normalization/pooling orders, and strict single-positive gate sensitivity'),
    ('Table_S4B_Subcluster_LME', 'Fig. 4b', 'ln(CPM+1), linear CPM, BH FDR', '10-subcluster donor random-intercept nlme::lme marginal means (104,780 cells across 117 strata >=20 cells) and 4-model collinear-covariate sensitivity'),
    ('Table_S4C_120Strata_LME_Input', 'Fig. 4b', 'Cell counts, ln(CPM+1), ln(UMI+1)', 'All 120 donor x subcluster pseudobulk strata with >=20-cell eligibility flag (117 fitted strata) entering nlme::lme'),
    ('Table_S4D_Visium_Border_9Bins', 'Fig. 4d', 'Spot counts, ln(CP10K+1)', 'GSE208654 9 distance bins (2,940 non-stromal spots + 2,900 epithelial-only sensitivity) with mean-preserving stromal-adjusted means and 1,000-shuffle 95% intervals'),
    ('Table_S4E_Visium_3389_Spots', 'Fig. 4c', 'Pixels, µm, ln(CP10K+1), tier', 'All 3,389 QC-passed 10x Visium spots across Normal (HPV+), HSIL, and Primary SCC sections with exact coordinates, distances, raw expression, and display tiers'),
    ('Table_S4F_Marker300_Dotplot', 'Fig. S3a', '% expressing, mean ln(CP10K+1), z-score, boolean flags', 'Complete 300-row (10 subclusters x 30 canonical markers) dot-plot matrix in GSE279998 with Stage-1 primary lineage-gate (13/30 genes TRUE) and Stage-2 target subcluster-gate (3/30 per subcluster TRUE) boolean flags'),
    ('Table_S5A_TCGA_chr3p_429_436', 'Table 1, Fig. 5a,b, Fig. 7b', 'Standardized slope beta, BH FDR, percentile', 'All 436 expressed chr3p loci (429 primary + 7 excluded flagged) in 244 TCGA-CESC SCCs with exact HM450 cg* probe IDs, promoter/fallback/unprobed tiers, and imputation counts'),
    ('Table_S5B_Hyeon2025_Subtypes', 'Table 1, Fig. 5c', 'Pseudobulk expression, z-score', '12-donor GSE279998 epithelial vs total-cell pseudobulk ANO10 and Hyeon transcriptional subtype signature scores'),
    ('Table_S5C_Hyeon_BH_and_LOO', 'Results, Fig. 5c', 'log2FC, Spearman rho, Pearson r, 8-test BH q', 'Hyeon et al. 2025 Table S3B-Prot row 1683 citation, 8-test signature x compartment Spearman/Pearson & BH q-value family (total-tissue S1/2-G q = 0.003345; epithelial S5-G q = 0.1044), and 12-donor S5-G leave-one-out sensitivity'),
    ('Table_S6_Public_Annotations', 'Results, Fig. 6d', 'TPM, LOEUF, IHC categories', 'Ensembl GRCh38.p14, GTEx v10, HPA v24.0 normal cervix and 11-patient cervical cancer IHC breakdown (antibody HPA051569), gnomAD v4.1, and ClinVar query scope'),
    ('Table_S7A_TMEM16K_Pocket', 'Fig. 6b, Fig. 7b, Fig. S2b', 'Angstrom (Å)', 'All 14 residue-calcium oxygen distances (7 pocket residues x 2 Ca2+ ions; 10 direct contacts 2.21–3.03 Å [≤3.2 Å threshold] and 4 non-coordinating pairs 5.08–7.10 Å) in PDB 5OC9 Chain A (shared 5OC9 vs 6R65 Chain A Cα displacements are in Table_S7D_660Res_5OC9_6R65_AF)'),
    ('Table_S7B_ClinVar_Variants', 'Fig. 6d', 'Angstrom (Å), pLDDT', 'Four inspected ClinVar germline ANO10 missense variants of uncertain significance (Variation IDs 5003983, 3369622, 4795533, 3369621) in the N-terminal ferredoxin-like cytosolic domain'),
    ('Table_S7C_ANO_Pocket_MSA', 'Fig. 6c', 'Aligned amino acids, D/E count', 'Local TM6–TM8 columns across human ANO1–ANO10 from Clustal Omega 1.2.4 full-length MSA showing 10/10 acidic character (Asp/Glu) conservation at all 5 sites'),
    ('Table_S7D_660Res_5OC9_6R65_AF', 'Table 1, Fig. 6a,d, Fig. S2a,c', 'pLDDT (0–100), Angstrom (Å)', 'Full 660-residue AlphaFold AF-Q9NW15-F1-v6 pLDDT profile, discontinuous 5OC9 (607 aa) and 6R65 (611 aa) crystal coverage flags, and 600-residue Kabsch Cα displacements'),
]


def coerce_val(v):
    if v is None:
        return "NA"
    if isinstance(v, bool):
        return v
    if isinstance(v, (int, float)):
        return v
    s = str(v).strip()
    if s in ("", "NA", "NaN", "nan", "None", "null", "—", "--"):
        return "NA"
    if s in ("TRUE", "True"):
        return True
    if s in ("FALSE", "False"):
        return False
    if re.fullmatch(r"[+-]?\d+", s):
        try:
            return int(s)
        except ValueError:
            return s
    if re.fullmatch(r"[+-]?(?:\d+\.\d*|\.\d+|\d+)(?:[eE][+-]?\d+)?", s):
        try:
            return float(s)
        except ValueError:
            return s
    return s


def detect_git_head() -> str:
    try:
        pr = subprocess.run(["git", "-C", str(REPO_ROOT), "rev-parse", "HEAD"], capture_output=True, text=True, check=False)
        if pr.returncode == 0 and len(pr.stdout.strip()) == 40:
            return pr.stdout.strip()
    except Exception:
        pass
    return "HEAD"


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", type=str, default=str(DEFAULT_OUT_XLSX))
    ap.add_argument("--commit-sha", type=str, default="")
    args = ap.parse_args()
    out_xlsx = Path(args.out)

    wb = openpyxl.Workbook()
    ws0 = wb.active
    ws0.title = "Online_Resource_2_Index"
    commit_tag = args.commit_sha.strip() if args.commit_sha.strip() else detect_git_head()
    meta_rows = [
        ("Electronic Supplementary Material", "Online Resource 2 (10142_ESM2.xlsx — Supplementary Tables S1–S7)"),
        ("Target Journal", "Functional & Integrative Genomics"),
        ("Thematic Collection", "Integrative Multi-omics and Spatial Genomics for Human Disease (https://link.springer.com/collections/aiigghjegh)"),
        ("Article Title", "Cross-cohort microdissected, single-cell, and spatial analyses of ANO10 expression and comparator sensitivity in cervical squamous cell carcinoma"),
        ("Authors", "Tianqiang Wu, Xinyu Han, Xinxin Hu, and Yun Sun"),
        ("Affiliation", "Department of Gynecology, Wenzhou TCM Hospital of Zhejiang Chinese Medical University, Wenzhou, Zhejiang, China"),
        ("Corresponding Authors", "Xinxin Hu (sunny-hxx@163.com); Yun Sun (sunyun7304@outlook.com)"),
        ("Public Code & Source Repository", f"https://github.com/wtq3/cesc-ano10-sampling-context (commit {commit_tag}; complete row-level source tables also included directly in this workbook)"),
        ("Missing-Value Convention", "NA denotes not applicable, not measured on array platform, or unavailable in pre-computed discovery-stage summary statistics."),
    ]
    ws0.cell(row=1, column=1, value="Functional & Integrative Genomics — Online Resource 2 (Supplementary Tables S1–S7)").font = FONT_TTL
    ws0.row_dimensions[1].height = 24
    for idx, (k, v) in enumerate(meta_rows, start=2):
        c1 = ws0.cell(row=idx, column=1, value=k)
        c2 = ws0.cell(row=idx, column=2, value=v)
        c1.font = FONT_SUB
        c2.font = FONT_REG
        c1.fill = FILL_META
        c2.fill = FILL_META
        c1.border = BORDER_DATA
        c2.border = BORDER_DATA
        c2.alignment = Alignment(wrap_text=True, vertical="center")
        ws0.merge_cells(start_row=idx, start_column=2, end_row=idx, end_column=5)
        ws0.row_dimensions[idx].height = 20

    for sname, _, _, _ in CANONICAL_SHEETS:
        tsv_p = TBL_DIR / f"{sname}.tsv"
        with tsv_p.open("r", encoding="utf-8", newline="") as f:
            rows = list(csv.reader(f, delimiter="\t"))
        headers, data_rows = rows[0], rows[1:]
        ws = wb.create_sheet(sname[:31])
        ws.append(headers)
        for col_idx in range(1, len(headers) + 1):
            c = ws.cell(row=1, column=col_idx)
            c.font = FONT_HDR
            c.fill = FILL_HDR
            c.alignment = Alignment(horizontal="center", vertical="center", wrap_text=True)
            c.border = BORDER_DATA
        ws.row_dimensions[1].height = 26
        for r_i, row in enumerate(data_rows, start=2):
            coerced = [coerce_val(x) for x in row]
            ws.append(coerced)
            for c_i in range(1, len(headers) + 1):
                cell = ws.cell(row=r_i, column=c_i)
                cell.font = FONT_REG
                if r_i % 2 == 1:
                    cell.fill = FILL_ZEB
                cell.border = BORDER_DATA
                val = cell.value
                if isinstance(val, float):
                    av = abs(val)
                    cell.number_format = "0.00E+00" if (av != 0 and (av < 1e-3 or av >= 1e5)) else "0.0000"
                    cell.alignment = Alignment(horizontal="right", vertical="top")
                elif isinstance(val, int) and not isinstance(val, bool):
                    cell.alignment = Alignment(horizontal="right", vertical="top")
                else:
                    cell.alignment = Alignment(horizontal="left", vertical="top", wrap_text=(len(str(val)) > 48))
        ws.freeze_panes = "A2"
        sample_limit = min(len(data_rows) + 1, 120)
        for col_idx in range(1, len(headers) + 1):
            col_let = get_column_letter(col_idx)
            max_len = len(str(headers[col_idx - 1]))
            for r_i in range(2, sample_limit + 1):
                v = ws.cell(row=r_i, column=col_idx).value
                if v is not None:
                    max_len = max(max_len, min(len(str(v)), 58))
            ws.column_dimensions[col_let].width = max(11, min(max_len + 3, 56))

    start_dir = len(meta_rows) + 3
    ws0.cell(row=start_dir - 1, column=1, value="Worksheet Directory and Direct Figure/Table Source-Data Locator").font = FONT_SUB
    dir_headers = ["Worksheet_Name", "Dimensions", "Corresponding_Figures_or_Tables", "Primary_Units", "Description_and_Interpretive_Scope"]
    for col_i, h in enumerate(dir_headers, start=1):
        c = ws0.cell(row=start_dir, column=col_i, value=h)
        c.font = FONT_HDR
        c.fill = FILL_HDR
        c.border = BORDER_DATA
        c.alignment = Alignment(horizontal="center", vertical="center")
    ws0.row_dimensions[start_dir].height = 24

    for idx, (sname, figs, units, desc) in enumerate(CANONICAL_SHEETS, start=start_dir + 1):
        ws_cur = wb[sname]
        entry = (sname, f"{ws_cur.max_row} rows x {ws_cur.max_column} cols", figs, units, desc)
        for col_i, val in enumerate(entry, start=1):
            c = ws0.cell(row=idx, column=col_i, value=val)
            c.font = FONT_REG
            if idx % 2 == 1:
                c.fill = FILL_ZEB
            c.border = BORDER_DATA
            c.alignment = Alignment(horizontal="left", vertical="top", wrap_text=(col_i in (3, 5)))
        ws0.row_dimensions[idx].height = 28

    for col_i, w in enumerate([30, 20, 28, 26, 70], start=1):
        ws0.column_dimensions[get_column_letter(col_i)].width = w

    assert ws0.max_row == 36, f"Expected 36 rows on Online_Resource_2_Index, got {ws0.max_row}"
    out_xlsx.parent.mkdir(parents=True, exist_ok=True)
    wb.save(out_xlsx)
    print(f"Built {out_xlsx} ({len(wb.sheetnames)} worksheets; cover index = {ws0.max_row} rows)")


if __name__ == "__main__":
    main()
