#!/usr/bin/env python3
"""
09_purify_reader_tables_and_sidecars.py — R-PI4.5 Zero-Recomputation Reader Table & Sidecar Builder.

Strictly ZERO statistical recomputation.
Reads existing frozen Stage 1–3 TSVs and `stage0/frozen_eight_tuples.json`:
  1. Removes redundant internal ledger dump `Table_S8_Eight_Tuples.tsv` / sheet.
  2. Rebuilds `output/tables/Supplementary_Tables.xlsx` (14 clean academic sheets) with:
     - Clean academic headers & dispositions in `Table_S1` (all numbers preserved);
     - Clean modality labels in `Table_S2A`, `Table_S2B`, `Table_S3A` (`GSE9750` cryostat-microdissected);
     - Clean cohort context in `Table_S5B`;
     - `Table_S6_Public_Annotations` (`GTEx v10`, `ClinVar` 152/50/4 hierarchy, neutral `ENCODE SCREEN, Registry V3`);
     - `N-terminal ferredoxin-like cytosolic domain` in `Table_S7B` and `Clustal Omega 1.2.4` in `Table_S7C`;
     - Genuine numeric Excel cells (zero numbers-stored-as-text, zero `'nan'`/`'None'` strings, scrubbed metadata).
  3. Renders standard 5-column `Table 1` (`work/table1_five_col.md`) and `work/reader_row_bindings.json`.
  4. Emits `work/panel_provenance_map.json`, `work/pi_confirmed_authorship_and_release.json`, and `work/checkpoint_memo_spec.json`.
"""
from __future__ import annotations

import csv
import datetime as dt
import json
import os
import pathlib
import platform
import re
import sys
from typing import Any

sys.dont_write_bytecode = True

import openpyxl
from openpyxl.styles import Alignment, Border, Font, PatternFill, Side
from openpyxl.utils import get_column_letter

STUDY_DIR = pathlib.Path(__file__).resolve().parents[1]
HELPER_SCRIPTS = pathlib.Path(os.environ.get("READER_TABLE_HELPERS_DIR", str(STUDY_DIR / "scripts")))
if str(HELPER_SCRIPTS) not in sys.path:
    sys.path.insert(0, str(HELPER_SCRIPTS))

try:
    from ledger_to_reader_tables import (
        render_five_column_table1,
        verify_reader_tables_clean,
        write_reader_row_bindings,
    )
except ImportError:
    import hashlib as _hl_fb

    _SUP_DIGITS = str.maketrans("0123456789+-", "\u2070\u00b9\u00b2\u00b3\u2074\u2075\u2076\u2077\u2078\u2079\u207a\u207b")
    _BAD_TABLE_RE = re.compile(
        r"\b(?:FT-\d+|DISCOVERY[-_]OPEN|INHERITED[-_]AGGREGATE|EXTERNAL[-_]ANNOTATION|"
        r"NEW[-_]BLIND[-_]LOCKED|PRIMARY[-_]HYPOTHESIS|SENSITIVITY[-_]CONFOUNDER|"
        r"SECONDARY[-_]FDR|DESCRIPTIVE[-_]CONTEXT|TIER_[A-Z0-9_]+|M_(?:prune|hist)_[A-Za-z0-9_]+|"
        r"real_final|decoy_final|eight[- ]tuples?|TECH_FAILURE|WSL2_offline)\b"
        r"|(?:\bInstalled\s+\d+\s+packages?\b|\bError:\s+|\bStrict\s+Zero\s+.*\s+Lock\b)"
        r"|(?:\{\s*['\"][^'\"]+['\"]\s*:|\bAntibodies=\[\]|==|\boutput/[A-Za-z0-9_./-]+)",
        re.I,
    )

    def _fmt_sci_p(raw_p: str) -> str:
        s = raw_p.strip()
        m = re.fullmatch(r"([+-]?\d+(?:\.\d+)?)[eE]([+-]?\d+)", s)
        if not m:
            return s.replace("-", "\u2212")
        mant, exp_s = m.group(1), str(int(m.group(2)))
        return f"{mant} \u00d7 10{exp_s.translate(_SUP_DIGITS)}"

    def _split_ci_p(effect_str: str, ci_or_p: str, unit: str = "") -> tuple[str, str]:
        eff_disp = effect_str.strip().replace("-", "\u2212")
        raw = ci_or_p.strip()
        m1 = re.match(r"^95%\s*CI\s+([^;]+?)\s*;\s*(?:(P|FDR|q)\s*=\s*(.+))$", raw, flags=re.I)
        if m1:
            ci_span = m1.group(1).strip().replace("-", "\u2212")
            pk = m1.group(2).upper()
            pv = _fmt_sci_p(m1.group(3).strip())
            return f"{eff_disp} ({ci_span})", (pv if pk == "P" else f"{pv} ({pk})")
        m2 = re.match(r"^SE\s*=\s*([^;]+?)\s*;\s*(?:(P|FDR|q)\s*=\s*(.+))$", raw, flags=re.I)
        if m2:
            se_v = m2.group(1).strip()
            pk = m2.group(2).upper()
            pv = _fmt_sci_p(m2.group(3).strip())
            return f"{eff_disp} (SE {se_v})", (pv if pk == "P" else f"{pv} ({pk})")
        m3 = re.match(r"^(P|FDR|q)\s*=\s*(.+)$", raw, flags=re.I)
        if m3:
            pk = m3.group(1).upper()
            pv = _fmt_sci_p(m3.group(2).strip())
            return eff_disp, (pv if pk == "P" else f"{pv} ({pk})")
        unit_s = f" {unit}" if unit and unit.lower() not in {"", "none", "dimensionless", "na", "n/a"} and unit not in eff_disp else ""
        return f"{eff_disp}{unit_s} ({raw.replace('-', chr(0x2212))})", "\u2014"

    def render_five_column_table1(
        frozen_tuples_path: pathlib.Path,
        row_specs: list[dict[str, Any]],
        *,
        caption: str = "**Table 1.** Summary of multi-cohort, single-cell, copy-number, and structural analyses of *ANO10*.",
        footnote: str = "*Note:* Estimates represent log2 fold change, linear slope (\u03b2), standardized mean difference (Cohen's *d*), within-donor mean difference in ln(CP10K + 1), Spearman's \u03c1, or C\u03b1 root-mean-square deviation (RMSD), as indicated under Analysis. \u1d43Primary hypothesis test (Holm-adjusted across two primary comparisons).",
    ) -> tuple[str, list[dict[str, Any]]]:
        doc = json.loads(pathlib.Path(frozen_tuples_path).read_text(encoding="utf-8-sig"))
        tuples = doc.get("eight_tuples") or []
        if len(row_specs) != len(tuples):
            raise ValueError(f"ROW_SPECS_LENGTH_MISMATCH: expected {len(tuples)}, got {len(row_specs)}")
        lines = [
            caption,
            "",
            "| Analysis | Cohort (n) | Comparison | Estimate (95% CI) | P |",
            "| :--- | :--- | :--- | :--- | :--- |",
        ]
        bindings: list[dict[str, Any]] = []
        for idx, (tup, spec) in enumerate(zip(tuples, row_specs, strict=True), start=1):
            cohort = str(tup["cohort"]).strip()
            analysis_lbl = str(spec["analysis"]).strip()
            cohort_lbl = str(spec["cohort_n"]).strip()
            comp_lbl = str(spec["comparison"]).strip()
            is_primary = str(tup.get("stat_tier") or "").upper() == "PRIMARY_HYPOTHESIS"
            if is_primary and "\u1d43" not in analysis_lbl and "^a" not in analysis_lbl:
                analysis_lbl = f"{analysis_lbl}\u1d43"
            est_cell, p_cell = _split_ci_p(str(tup["effect"]), str(tup["ci_or_p"]), str(tup.get("unit") or ""))
            if spec.get("p_override"):
                p_cell = str(spec["p_override"]).strip()
            lines.append(f"| {analysis_lbl} | {cohort_lbl} | {comp_lbl} | {est_cell} | {p_cell} |")
            docx_loc = f"docx:Table1!R{idx + 1}C4"
            extra_locs = [str(x).strip() for x in (spec.get("xlsx_locators") or []) if str(x).strip()]
            bindings.append({
                "tuple_index": idx,
                "cohort": cohort,
                "model": str(tup["model"]),
                "effect": str(tup["effect"]),
                "reader_cell_locators": [docx_loc, *extra_locs],
                "panel_id_override": str(spec.get("panel_id") or ((tup.get("claim_panel_comparison_map") or {}).get("panel_id") or "")),
            })
        lines.extend(["", footnote])
        return "\n".join(lines), bindings

    def write_reader_row_bindings(
        out_path: pathlib.Path,
        *,
        frozen_tuples_path: pathlib.Path,
        tuple_bindings: list[dict[str, Any]],
        table_s1_bindings: dict[str, dict[str, Any]],
    ) -> dict[str, Any]:
        ft_sha = _hl_fb.sha256(pathlib.Path(frozen_tuples_path).read_bytes()).hexdigest()
        payload = {
            "schema": "pentad.reader_row_bindings/5.4.w2.1",
            "frozen_eight_tuples_sha256": ft_sha,
            "tuple_bindings": tuple_bindings,
            "table_s1_bindings": table_s1_bindings,
        }
        p_out = pathlib.Path(out_path)
        p_out.parent.mkdir(parents=True, exist_ok=True)
        p_out.write_text(json.dumps(payload, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
        return payload

    def verify_reader_tables_clean(
        *,
        main_md_text: str,
        xlsx_path: pathlib.Path | None = None,
        bindings_path: pathlib.Path | None = None,
        historical_manifest_path: pathlib.Path | None = None,
    ) -> tuple[bool, list[str]]:
        errs: list[str] = []
        for lineno, ln in enumerate(main_md_text.splitlines(), start=1):
            if ln.strip().startswith("|"):
                m = _BAD_TABLE_RE.search(ln)
                if m:
                    errs.append(f"READER_MAIN_TABLE_JARGON_LEAK:L{lineno}:'{m.group(0)}'")
        if xlsx_path and pathlib.Path(xlsx_path).is_file():
            wb_c = openpyxl.load_workbook(str(xlsx_path), data_only=True)
            try:
                for sh in wb_c.sheetnames:
                    for r_i, row in enumerate(wb_c[sh].iter_rows(values_only=True), start=1):
                        for c_i, val in enumerate(row, start=1):
                            if val is None:
                                continue
                            sv = str(val).strip()
                            m_b = _BAD_TABLE_RE.search(sv)
                            if m_b:
                                errs.append(f"XLSX_INTERNAL_JARGON_LEAK:{sh}!R{r_i}C{c_i}:'{m_b.group(0)}'")
            finally:
                wb_c.close()
        return len(errs) == 0, errs



def _to_excel_val(raw: Any) -> int | float | str:
    if raw is None:
        return "—"
    if isinstance(raw, (int, float)):
        return raw
    s = str(raw).strip()
    if s == "" or s.upper() in {"NA", "N/A", "NAN", "NONE", "NULL"}:
        return "—"
    if re.fullmatch(r"[+-]?\d+", s):
        # Keep leading-zero strings only if any; integers parse cleanly
        if len(s.lstrip("+-")) > 1 and s.lstrip("+-").startswith("0"):
            return s
        return int(s)
    if re.fullmatch(r"[+-]?(?:\d+\.\d*|\.\d+)(?:[eE][+-]?\d+)?|[+-]?\d+[eE][+-]?\d+", s):
        return float(s)
    return s


def _read_tsv(path: pathlib.Path) -> tuple[list[str], list[dict[str, str]]]:
    with path.open("r", encoding="utf-8-sig", newline="") as fh:
        rdr = csv.DictReader(fh, delimiter="\t")
        hdrs = list(rdr.fieldnames or [])
        rows = list(rdr)
    return hdrs, rows


def _style_sheet(ws: Any) -> None:
    hdr_fill = PatternFill(start_color="E9EEF4", end_color="E9EEF4", fill_type="solid")
    hdr_font = Font(name="Arial", size=9, bold=True, color="1F2428")
    body_font = Font(name="Arial", size=9, bold=False, color="1F2428")
    thin_bottom = Border(bottom=Side(style="thin", color="9AA5B1"))

    ws.freeze_panes = "A2"
    for c_idx in range(1, ws.max_column + 1):
        cell_h = ws.cell(1, c_idx)
        cell_h.fill = hdr_fill
        cell_h.font = hdr_font
        cell_h.border = thin_bottom
        cell_h.alignment = Alignment(horizontal="left", vertical="center", wrap_text=True)

        max_len = len(str(cell_h.value or ""))
        for r_idx in range(2, ws.max_row + 1):
            c = ws.cell(r_idx, c_idx)
            c.font = body_font
            val = c.value
            if isinstance(val, float):
                abs_v = abs(val)
                if 0 < abs_v < 1e-3 or abs_v >= 1e6:
                    c.number_format = "0.00E+00"
                else:
                    c.number_format = "0.0000"
                c.alignment = Alignment(horizontal="right", vertical="center")
                disp_len = 11
            elif isinstance(val, int):
                c.number_format = "#,##0"
                c.alignment = Alignment(horizontal="right", vertical="center")
                disp_len = len(f"{val:,}")
            else:
                s_val = str(val or "")
                disp_len = len(s_val)
                c.alignment = Alignment(horizontal="left", vertical="center", wrap_text=(disp_len > 48))
            if disp_len > max_len:
                max_len = disp_len
        col_letter = get_column_letter(c_idx)
        ws.column_dimensions[col_letter].width = min(max(max_len + 3, 10), 56)


def _add_sheet(wb: openpyxl.Workbook, title: str, headers: list[str], rows: list[list[Any]]) -> None:
    ws = wb.create_sheet(title=title)
    ws.append(headers)
    for r in rows:
        ws.append([_to_excel_val(v) for v in r])
    _style_sheet(ws)


def main() -> int:
    tdir = STUDY_DIR / "output" / "tables"
    tdir.mkdir(parents=True, exist_ok=True)
    (STUDY_DIR / "output" / "logs").mkdir(parents=True, exist_ok=True)
    (STUDY_DIR / "work").mkdir(parents=True, exist_ok=True)
    # Remove redundant internal Table_S8_Eight_Tuples.tsv if present
    s8_tsv = tdir / "Table_S8_Eight_Tuples.tsv"
    if s8_tsv.exists():
        s8_tsv.unlink()

    # Update Table_S7B structural_domain label to exact reader nomenclature (non-statistical label)
    s7b_p = tdir / "Table_S7B_ClinVar_SCAR10_Structural_Mapping.tsv"
    s7b_hdr, s7b_rows = _read_tsv(s7b_p)
    for r in s7b_rows:
        if r.get("structural_domain") == "N_term_Ferredoxin":
            r["structural_domain"] = "N-terminal ferredoxin-like cytosolic domain"
    with s7b_p.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=s7b_hdr, delimiter="\t")
        w.writeheader()
        w.writerows(s7b_rows)

    wb = openpyxl.Workbook()
    wb.remove(wb.active)

    # 1. Table_S1: Clean academic reconciliation of exploratory/pruned analyses
    s1_headers = ["Analysis / Exploratory Scope", "Scope Category", "Analytical Role", "Quantitative Summary"]
    s1_clean_rows = [
        [
            "Multi-gene machine-learning classification grid and in-sample feature attribution",
            "Exploratory classifier benchmark",
            "Exploratory benchmark (< 0.03 incremental AUROC)",
            "Multi-gene classifier grid (80–82 candidate models) and in-sample TreeSHAP attribution yielded incremental AUROC < 0.03 relative to single-gene ANO10 evaluation (univariate ANO10 AUROC = 0.9979 in GSE63514 pure LCM and 0.9167 in GSE9750 cryostat-microdissected series).",
        ],
        [
            "Pooled cross-donor scTenifoldKnk virtual knockout network perturbation",
            "Exploratory network screen",
            "Null network screen (minimum BH-FDR = 1.0)",
            "Pooled cross-donor scTenifoldKnk single-gene perturbation yielded 0 significant edges after dual Benjamini–Hochberg correction (minimum FDR = 1.0) under single-cell count sparsity and cross-donor pooling.",
        ],
        [
            "Transcriptome-wide WGCNA co-expression screening and GPL570 candidate prioritization",
            "Exploratory background",
            "Initial candidate-prioritization screen",
            "Initial 12,000-variable-gene WGCNA module screening and 21,710-symbol GPL570 differential-expression and purity-adjusted regression funnel that prioritized ANO10 for targeted multi-cohort evaluation.",
        ],
        [
            "Exploratory single-cell trajectory, potency, and ligand–receptor inference (CytoTRACE, Monocle2, CellChat)",
            "Exploratory background",
            "Descriptive cellular context",
            "Exploratory CytoTRACE transcriptional-diversity scoring, Monocle2 DDRTree pseudotime ordering, and CellChat ligand–receptor tallies characterizing intra-tumoural epithelial and stromal states.",
        ],
        [
            "Auxiliary single-cell cohort GSE208653 donor-subset sensitivity audit",
            "Auxiliary sensitivity",
            "Donor-inclusion threshold sensitivity",
            "Paired epithelial-versus-non-epithelial comparison in GSE208653 yielded P = 0.3700 across the 6 donors meeting strict minimum-cell criteria (2 normal, 2 HSIL, 2 SCC) versus P = 0.00216 across all 8 donors (sum-UMI pseudobulk P = 0.1289).",
        ],
        [
            "Epithelial pseudobulk partial correlation: Calcium homeostasis gene set",
            "Exploratory pathway screen (df = 8)",
            "Null partial correlation (n = 12 donors, df = 8)",
            "12 primary SCC donors (GSE279998; df = 8 controlling for donor mean ln(UMI + 1) and ln(detected genes + 1)): partial r = +0.1152, t = +0.3279, two-sided P = 0.7514, BH-FDR = 0.8932.",
        ],
        [
            "Epithelial pseudobulk partial correlation: Phospholipid remodeling gene set",
            "Exploratory pathway screen (df = 8)",
            "Null partial correlation (n = 12 donors, df = 8)",
            "12 primary SCC donors (GSE279998; df = 8 controlling for donor mean ln(UMI + 1) and ln(detected genes + 1)): partial r = −0.1443, t = −0.4124, two-sided P = 0.6909, BH-FDR = 0.8932.",
        ],
        [
            "Epithelial pseudobulk partial correlation: ER proteostasis and unfolded-protein response gene set",
            "Exploratory pathway screen (df = 8)",
            "Null partial correlation (n = 12 donors, df = 8)",
            "12 primary SCC donors (GSE279998; df = 8 controlling for donor mean ln(UMI + 1) and ln(detected genes + 1)): partial r = +0.0893, t = +0.2537, two-sided P = 0.8061, BH-FDR = 0.8932.",
        ],
        [
            "Epithelial pseudobulk partial correlation: Redox and ferroptosis defense gene set",
            "Exploratory pathway screen (df = 8)",
            "Null partial correlation (n = 12 donors, df = 8)",
            "12 primary SCC donors (GSE279998; df = 8 controlling for donor mean ln(UMI + 1) and ln(detected genes + 1)): partial r = −0.0489, t = −0.1386, two-sided P = 0.8932, BH-FDR = 0.8932.",
        ],
    ]
    _add_sheet(wb, "Table_S1", s1_headers, s1_clean_rows)
    with (tdir / "Table_S1_Pruned_and_Historical.tsv").open("w", encoding="utf-8", newline="\n") as _s1fh:
        _s1w = csv.writer(_s1fh, delimiter="\t", lineterminator="\n")
        _s1w.writerow(s1_headers)
        _s1w.writerows(s1_clean_rows)

    # Map every required historical_endpoints_manifest key to its exact 1-based Excel row in Table_S1
    table_s1_bindings = {
        "M_prune_80ml_grid": {"sheet": "Table_S1", "row": 2, "row_num": 2, "reader_label": s1_clean_rows[0][0], "academic_label": s1_clean_rows[0][0]},
        "M_prune_pooled_sctenifoldknk": {"sheet": "Table_S1", "row": 3, "row_num": 3, "reader_label": s1_clean_rows[1][0], "academic_label": s1_clean_rows[1][0]},
        "M_hist_wgcna_p1_screening": {"sheet": "Table_S1", "row": 4, "row_num": 4, "reader_label": s1_clean_rows[2][0], "academic_label": s1_clean_rows[2][0]},
        "M_hist_cytotrace_monocle2_cellchat": {"sheet": "Table_S1", "row": 5, "row_num": 5, "reader_label": s1_clean_rows[3][0], "academic_label": s1_clean_rows[3][0]},
        "M_hist_gse208653_two_run_disclosure": {"sheet": "Table_S1", "row": 6, "row_num": 6, "reader_label": s1_clean_rows[4][0], "academic_label": s1_clean_rows[4][0]},
        "Exploratory_scRNA_Epithelial_Pathway_Calcium_Homeostasis": {"sheet": "Table_S1", "row": 7, "row_num": 7, "reader_label": s1_clean_rows[5][0], "academic_label": s1_clean_rows[5][0]},
        "Exploratory_scRNA_Epithelial_Pathway_Phospholipid_Remodeling": {"sheet": "Table_S1", "row": 8, "row_num": 8, "reader_label": s1_clean_rows[6][0], "academic_label": s1_clean_rows[6][0]},
        "Exploratory_scRNA_Epithelial_Pathway_ER_Proteostasis_UPR": {"sheet": "Table_S1", "row": 9, "row_num": 9, "reader_label": s1_clean_rows[7][0], "academic_label": s1_clean_rows[7][0]},
        "Exploratory_scRNA_Epithelial_Pathway_Redox_Ferroptosis_Defense": {"sheet": "Table_S1", "row": 10, "row_num": 10, "reader_label": s1_clean_rows[8][0], "academic_label": s1_clean_rows[8][0]},
    }

    # 2. Table_S2A_PureLCM_H1_H2
    _, s2a_raw = _read_tsv(tdir / "Table_S2_PureLCM_Progression_and_H1_H2.tsv")
    s2a_label_map = {
        "H1_intra_CIN_ordinal_slope_CIN1_to_CIN3": ("Pre-invasive linear trend across CIN1 to CIN3 (pure LCM)", "Primary hypothesis (Holm m = 2)", "log2 intensity per CIN grade"),
        "H2_primary_pure_LCM_SCC_minus_CIN3": ("Invasive step-down: SCC minus CIN3 (pure LCM)", "Primary hypothesis (Holm m = 2)", "log2 fold change"),
        "Corroborative_GSE63514_pure_LCM_SCC_minus_Normal_limma": ("Invasive contrast: SCC minus Normal (pure LCM)", "Secondary comparison", "log2 fold change"),
        "Corroborative_GSE63514_pure_LCM_CIN3_minus_Normal_limma": ("Pre-invasive contrast: CIN3 minus Normal (pure LCM)", "Secondary comparison", "log2 fold change"),
        "Corroborative_GSE9750_pure_LCM_SCC_minus_Normal_limma": ("Invasive contrast: SCC minus Normal (cryostat-microdissected)", "Secondary comparison", "log2 fold change"),
        "Sensitivity_GSE63514_WholeSection_SCC_minus_LCM_SCC_Welch": ("Within-SCC dissection sensitivity: Whole-section minus LCM SCC", "Sensitivity analysis", "Cohen's d (unadjusted)"),
    }
    s2a_headers = [
        "Contrast", "Cohort", "n (Group 1)", "n (Group 2)", "Analysis Role",
        "Effect Scale", "Estimate", "95% CI Lower", "95% CI Upper", "t Statistic",
        "Two-Sided P", "Holm-Adjusted P",
    ]
    s2a_rows = []
    for r in s2a_raw:
        k = r["hypothesis_or_contrast"]
        lbl, role_s, scale_s = s2a_label_map[k]
        s2a_rows.append([
            lbl, r["cohort"], r["n_minuend"], r["n_subtrahend"], role_s, scale_s,
            r["effect_estimate"], r["ci95_low"], r["ci95_high"], r["t_statistic"],
            r["p_raw_two_sided"], r["p_holm_m2"],
        ])
    _add_sheet(wb, "Table_S2A_PureLCM_H1_H2", s2a_headers, s2a_rows)

    # 3. Table_S2B_ANO_Family_LCM
    _, s2b_raw = _read_tsv(tdir / "Table_S2B_ANO_Family_PureLCM_Specificity.tsv")
    s2b_headers = [
        "Gene Symbol", "GPL570 Probe", "GSE63514 CIN1–3 Slope (β)", "GSE63514 CIN1–3 P",
        "GSE63514 LCM SCC vs CIN3 log2FC", "GSE63514 LCM SCC vs CIN3 P",
        "GSE63514 LCM SCC vs Normal log2FC", "GSE63514 LCM SCC vs Normal Purity-Adj. d", "GSE63514 LCM SCC vs Normal P",
        "GPL96 Probe", "GSE9750 Microdissected SCC vs Normal log2FC", "GSE9750 Microdissected SCC vs Normal Purity-Adj. d", "GSE9750 Microdissected SCC vs Normal P",
    ]
    s2b_cols = [
        "gene_symbol", "gpl570_probe", "gse63514_cin_slope", "gse63514_cin_slope_p",
        "gse63514_lcm_scc_vs_cin3_log2fc", "gse63514_lcm_scc_vs_cin3_p",
        "gse63514_lcm_scc_vs_norm_log2fc", "gse63514_lcm_scc_vs_norm_d_pur", "gse63514_lcm_scc_vs_norm_p",
        "gpl96_probe", "gse9750_lcm_scc_vs_norm_log2fc", "gse9750_lcm_scc_vs_norm_d_pur", "gse9750_lcm_scc_vs_norm_p",
    ]
    _add_sheet(wb, "Table_S2B_ANO_Family_LCM", s2b_headers, [[r[c] for c in s2b_cols] for r in s2b_raw])

    # 4. Table_S3A_MultiCohort_OVB
    _, s3a_raw = _read_tsv(tdir / "Table_S3_MultiCohort_OVB_Deconfounding.tsv")
    s3a_stratum_map = {
        "GSE63514_pure_LCM_20v24": ("GSE63514 pure LCM (SCC minus Normal)", "Laser-capture microdissected epithelium"),
        "GSE63514_all_SCC_28v24": ("GSE63514 all SCC (SCC minus Normal)", "Predominantly LCM (20 LCM + 8 whole-section SCC vs 24 LCM Normal)"),
        "GSE9750_pure_LCM_32v21": ("GSE9750 cryostat-microdissected (SCC minus Normal)", "Cryostat-microdissected cervical epithelium"),
        "GSE52903_inherited_whole_biopsy_51v17": ("GSE52903 whole biopsy (SCC minus Control)", "Whole-biopsy cervical SCC (>70% tumor cells) vs exocervical mucosa"),
    }
    s3a_headers = [
        "Cohort Stratum", "Sampling Modality", "n (SCC)", "n (Control)",
        "Unadjusted Cohen's d", "Purity-Adjusted Cohen's d", "95% CI Lower (Adj. d)", "95% CI Upper (Adj. d)",
        "Purity-Adjusted P", "Purity Retention Ratio", "Stromal OVB Shift (Δd)", "Immune OVB Shift (Δd)",
        "Total OVB Shift (Δd)", "Max VIF", "Unadjusted AUROC", "AUROC 95% CI Lower", "AUROC 95% CI Upper",
    ]
    s3a_rows = []
    for r in s3a_raw:
        st_lbl, mod_lbl = s3a_stratum_map[r["cohort_stratum"]]
        s3a_rows.append([
            st_lbl, mod_lbl, r["n_case"], r["n_ctrl"],
            r["cohen_d_unadj"], r["cohen_d_purity_adj"], r["ci95_low_purity_adj"], r["ci95_high_purity_adj"],
            r["p_purity_adj"], r["purity_retention_ratio"], r["ovb_stromal_d"], r["ovb_immune_d"],
            r["ovb_total_delta_d"], r["max_vif"], r["auroc_unadj"], r["auroc_ci95_low"], r["auroc_ci95_high"],
        ])
    _add_sheet(wb, "Table_S3A_MultiCohort_OVB", s3a_headers, s3a_rows)

    # 5. Table_S3B_Forward_Simplex
    s3b_hdr, s3b_raw = _read_tsv(tdir / "Table_S3B_Forward_Simplex_Retention_Slice.tsv")
    s3b_headers = [
        "Tumor Epithelial Fraction (f_E)", "Symmetric Control Retention (%)", "Symmetric 95% Bootstrap Low (%)",
        "Symmetric 95% Bootstrap High (%)", "Stroma-Rich Mucosa Retention (%)", "Stroma-Rich 95% Bootstrap Low (%)",
        "Stroma-Rich 95% Bootstrap High (%)", "Stroma-Rich 12-Donor LOO Min (%)", "Stroma-Rich 12-Donor LOO Max (%)",
        "4-Endmember (Endothelial + CAF Split) Retention (%)",
    ]
    _add_sheet(wb, "Table_S3B_Forward_Simplex", s3b_headers, [[r[c] for c in s3b_hdr] for r in s3b_raw])

    # 6. Table_S4A_scRNA_12Donors
    s4a_hdr, s4a_raw = _read_tsv(tdir / "Table_S4A_scRNA_12Donor_Compartment_Hierarchy.tsv")
    _add_sheet(wb, "Table_S4A_scRNA_12Donors", s4a_hdr, [[r[c] for c in s4a_hdr] for r in s4a_raw])

    # 7. Table_S4B_Subcluster_LME
    s4b_hdr, s4b_raw = _read_tsv(tdir / "Table_S4B_Subcluster_LME_Hierarchy.tsv")
    s4b_clean_rows = []
    for r in s4b_raw:
        row_vals = [r[c].replace("_", " ") if c in {"subcluster", "parent_compartment"} else r[c] for c in s4b_hdr]
        s4b_clean_rows.append(row_vals)
    _add_sheet(wb, "Table_S4B_Subcluster_LME", [h.replace("_", " ") for h in s4b_hdr], s4b_clean_rows)

    # 8. Table_S4C_Visium_Border
    s4c_hdr, s4c_raw = _read_tsv(tdir / "Table_S4C_Visium_Border_Distance_Raw_vs_Residual.tsv")
    s4c_headers = [
        "Slide ID", "Histological Stage", "Distance Bin to Nearest Stroma-Rich Spot",
        "Non-Stromal Spots (n)", "Mean Unadjusted ANO10 ln(CP10K + 1)", "SE Unadjusted ANO10",
        "Mean Stromal-Adjusted ANO10 ln(CP10K + 1)", "SE Stromal-Adjusted ANO10", "Mean Spot Stromal Score",
    ]
    _add_sheet(wb, "Table_S4C_Visium_Border", s4c_headers, [[r[c] for c in s4c_hdr] for r in s4c_raw])

    # 9. Table_S5A_TCGA_chr3p_429
    s5a_hdr, s5a_raw = _read_tsv(tdir / "Table_S5A_TCGA_CESC_SCC_chr3p_Arm_Regression.tsv")
    _add_sheet(wb, "Table_S5A_TCGA_chr3p_429", s5a_hdr, [[r[c] for c in s5a_hdr] for r in s5a_raw])

    # 10. Table_S5B_Hyeon2025_Subtypes
    s5b_hdr, s5b_raw = _read_tsv(tdir / "Table_S5B_Hyeon2025_Audit_and_Pseudobulk_Decoupling.tsv")
    s5b_headers = [
        "Donor ID", "GEO Sample", "Cohort Context", "Epithelial Cell Fraction", "Stromal Cell Fraction",
        "ANO10 Total Pseudobulk log2(CPM + 1)", "ANO10 Epithelial Pseudobulk log2(CPM + 1)",
        "S1/2-G Total log2(CPM + 1)", "S1/2-G Epithelial log2(CPM + 1)",
        "S3/4-G Total log2(CPM + 1)", "S3/4-G Epithelial log2(CPM + 1)",
        "S5-G Total log2(CPM + 1)", "S5-G Epithelial log2(CPM + 1)",
        "S6-G Total log2(CPM + 1)", "S6-G Epithelial log2(CPM + 1)",
    ]
    s5b_rows = []
    for r in s5b_raw:
        vals = [
            "Single-cell cohort (not part of bulk microarray series)" if c == "individual_bulk_subtype_in_TableS3A" else r[c]
            for c in s5b_hdr
        ]
        s5b_rows.append(vals)
    _add_sheet(wb, "Table_S5B_Hyeon2025_Subtypes", s5b_headers, s5b_rows)

    # 11. Table_S6_Public_Annotations (replaces Table_S6_Plugin_Reference; C3, C4, P0-10a)
    s6_headers = ["Database", "Resource Version", "Accession / Query Scope", "Summary Metric", "Annotation Note"]
    s6_rows = [
        [
            "Ensembl",
            "Ensembl release (GRCh38.p14)",
            "ENSG00000160746 (chr3:43,354,859–43,691,594, reverse strand)",
            "Canonical transcript ENST00000292246; 660-residue TMEM16K polypeptide",
            "Genomic coordinates and chr3p tumor-suppressor locus landmarks verified on GRCh38.p14.",
        ],
        [
            "Human Protein Atlas",
            "Human Protein Atlas v24.0",
            "ANO10 / ENSG00000160746 (cervical tissue annotation)",
            "Low immunohistochemical staining grade in normal cervix; medium RNA–antibody consistency",
            "Semiquantitative pathology annotation reported from summary metadata only.",
        ],
        [
            "GTEx Portal",
            "GTEx v10",
            "ENSG00000160746.13 across 54 non-diseased adult human tissues",
            "Ectocervix median 21.21 TPM; endocervix median 23.21 TPM",
            "Confirms constitutive baseline ANO10 transcription in non-malignant human cervical mucosa.",
        ],
        [
            "gnomAD",
            "gnomAD v4.1",
            "ANO10 constraint metrics",
            "pLoF o/e = 1.0301 (LOEUF = 1.2452; 90% CI 0.8571–1.2452); pLI = 2.21e-27; missense o/e = 0.9266",
            "Tolerance to heterozygous loss-of-function variants in population cohorts is consistent with autosomal-recessive SCAR10 inheritance.",
        ],
        [
            "NCBI ClinVar",
            "NCBI ClinVar (2026)",
            "ANO10 gene-level variant records",
            "152 total ANO10 entries; 50 records inspected in detail; 4 N-terminal missense VUS mapped in Table S7B",
            "Total ClinVar records span multi-gene chr3p copy-number variants and autosomal-recessive SCAR10 alleles; 4 coding missense VUS localize to the N-terminal ferredoxin-like cytosolic domain.",
        ],
    ]
    _add_sheet(wb, "Table_S6_Public_Annotations", s6_headers, s6_rows)

    # Also write clean Table_S6 TSV so no downstream file carries raw Python dicts or CLI stderr
    s6_tsv_p = tdir / "Table_S6_SixPlugin_Reference_Annotation.tsv"
    with s6_tsv_p.open("w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(s6_headers)
        w.writerows(s6_rows)

    # 12. Table_S7A_TMEM16K_Pocket
    s7a_hdr, s7a_raw = _read_tsv(tdir / "Table_S7A_TMEM16K_Ca2_Pocket_Geometry.tsv")
    s7a_headers = [
        "Residue Number", "Residue", "TM Helix", "5OC9 Distance to CA 701 (Å)",
        "5OC9 Distance to CA 702 (Å)", "Min 5OC9 Ca Distance (Å)", "Min 6R65 Ca Distance (Å)",
    ]
    _add_sheet(wb, "Table_S7A_TMEM16K_Pocket", s7a_headers, [[r[c] for c in s7a_hdr] for r in s7a_raw])

    # 13. Table_S7B_ClinVar_SCAR10
    s7b_headers = [
        "ClinVar Variation ID", "Protein Change (HGVSp)", "Residue Number", "Clinical Significance",
        "Structural Domain", "Resolved in PDB 5OC9 (1 = Yes)", "Distance to Nearest Ca Ion (Å)", "AlphaFold Q9NW15 pLDDT",
    ]
    _add_sheet(wb, "Table_S7B_ClinVar_SCAR10", s7b_headers, [[r[c] for c in s7b_hdr] for r in s7b_rows])

    # 14. Table_S7C_ANO_Pocket_MSA
    s7c_hdr, s7c_raw = _read_tsv(tdir / "Table_S7C_ANO_Family_Ca2_Pocket_MSA.tsv")
    s7c_headers = [
        "Paralog", "Protein Length (aa)", "Aligned Start Residue", "TM6 Segment (ANO10 440–453)",
        "TM7 Segment (ANO10 493–505)", "TM8 Segment (ANO10 525–537)", "Pos 444 Eq.", "Pos 445 Eq.",
        "Pos 448 Eq.", "Pos 497 Eq.", "Pos 500 Eq.", "Pos 529 Eq.", "Pos 533 Eq.",
        "Conserved Acidic Pentad Sites (of 5)", "Alignment Software",
    ]
    _add_sheet(wb, "Table_S7C_ANO_Pocket_MSA", s7c_headers, [[r[c] for c in s7c_hdr] for r in s7c_raw])

    # Scrub openpyxl metadata
    wb.properties.creator = ""
    wb.properties.lastModifiedBy = ""
    wb.properties.title = "Supplementary Tables S1–S7"
    wb.properties.subject = "ANO10 multi-cohort, single-cell, copy-number, and structural supplementary tables"

    xlsx_out = tdir / "Supplementary_Tables.xlsx"
    wb.save(str(xlsx_out))

    # Find ANO10 1-based row in Table_S5A_TCGA_chr3p_429 for exact cell locator binding
    ano10_s5a_row = next(i + 2 for i, r in enumerate(s5a_raw) if r["gene_symbol"] == "ANO10")

    # Render standard 5-column Table 1 + reader_row_bindings.json
    ft_path = STUDY_DIR / "stage0" / "frozen_eight_tuples.json"
    row_specs = [
        {
            "analysis": "Invasive step-down (log2FC)",
            "cohort_n": "GSE63514 pure LCM (20 SCC, 40 CIN3)",
            "comparison": "SCC minus CIN3 (unadjusted)",
            "xlsx_locators": ["xlsx:Table_S2A_PureLCM_H1_H2!G3"],
            "panel_id": "Fig2c",
        },
        {
            "analysis": "Pre-invasive linear trend (β, log2/grade)",
            "cohort_n": "GSE63514 pure LCM (76 CIN1–CIN3)",
            "comparison": "Per CIN grade, CIN1 to CIN3 (unadjusted)",
            "xlsx_locators": ["xlsx:Table_S2A_PureLCM_H1_H2!G2"],
            "panel_id": "Fig2b",
        },
        {
            "analysis": "Purity-adjusted epithelial contrast (Cohen's d)",
            "cohort_n": "GSE63514 pure LCM (20 SCC, 24 Normal)",
            "comparison": "SCC minus Normal (purity-adjusted)",
            "xlsx_locators": ["xlsx:Table_S3A_MultiCohort_OVB!F2"],
            "panel_id": "Fig3a",
        },
        {
            "analysis": "Purity-adjusted combined-series contrast (Cohen's d)",
            "cohort_n": "GSE63514 all SCC (28 SCC, 24 Normal)",
            "comparison": "SCC minus Normal (purity-adjusted)",
            "xlsx_locators": ["xlsx:Table_S3A_MultiCohort_OVB!F3"],
            "panel_id": "Fig3a",
        },
        {
            "analysis": "Within-SCC dissection sensitivity (Cohen's d)",
            "cohort_n": "GSE63514 SCC (8 whole-section, 20 LCM)",
            "comparison": "Whole-section minus LCM (unadjusted)",
            "xlsx_locators": ["xlsx:Table_S2A_PureLCM_H1_H2!G7"],
            "panel_id": "Fig2d",
        },
        {
            "analysis": "Purity-adjusted microdissected contrast (Cohen's d)",
            "cohort_n": "GSE9750 cryostat-microdissected (32 SCC, 21 Normal)",
            "comparison": "SCC minus Normal (purity-adjusted)",
            "xlsx_locators": ["xlsx:Table_S3A_MultiCohort_OVB!F4"],
            "panel_id": "Fig3a",
        },
        {
            "analysis": "Purity-adjusted whole-biopsy contrast (Cohen's d)",
            "cohort_n": "GSE52903 whole biopsy (51 SCC, 17 Control)",
            "comparison": "SCC minus Control (purity-adjusted)",
            "xlsx_locators": ["xlsx:Table_S3A_MultiCohort_OVB!F5"],
            "panel_id": "Fig3a",
        },
        {
            "analysis": "Within-donor compartment contrast, ln(CP10K + 1)",
            "cohort_n": "GSE279998 primary SCC (12 donors)",
            "comparison": "Epithelial minus non-epithelial (donor-paired)",
            "xlsx_locators": [],
            "panel_id": "Fig4a",
        },
        {
            "analysis": "Within-donor stromal contrast, ln(CP10K + 1)",
            "cohort_n": "GSE279998 primary SCC (12 donors)",
            "comparison": "Epithelial minus stromal (donor-paired)",
            "xlsx_locators": [],
            "panel_id": "Fig4a",
        },
        {
            "analysis": "Standardized copy-number dosage slope (β)",
            "cohort_n": "TCGA-CESC squamous (244 tumors, 429 chr3p genes)",
            "comparison": "Copy-number dosage slope (purity- and methylation-adjusted)",
            "xlsx_locators": [f"xlsx:Table_S5A_TCGA_chr3p_429!I{ano10_s5a_row}"],
            "panel_id": "Fig5a",
        },
        {
            "analysis": "Standardized promoter methylation slope (β)",
            "cohort_n": "TCGA-CESC squamous (244 tumors, 425 HM450 genes)",
            "comparison": "HM450 promoter methylation slope (CNV- and purity-adjusted)",
            "xlsx_locators": [f"xlsx:Table_S5A_TCGA_chr3p_429!N{ano10_s5a_row}"],
            "panel_id": "Fig5b",
        },
        {
            "analysis": "Epithelial signature rank correlation (Spearman's ρ)",
            "cohort_n": "GSE279998 epithelial pseudobulk (12 donors)",
            "comparison": "ANO10 vs S5-G ECM-remodeling score",
            "xlsx_locators": [],
            "panel_id": "Fig5c",
        },
        {
            "analysis": "Homodimer Chain A backbone superposition (Cα RMSD)",
            "cohort_n": "PDB 5OC9 & 6R65 (600 shared Cα atoms)",
            "comparison": "5OC9 vs 6R65 X-ray structures",
            "xlsx_locators": [],
            "panel_id": "FigS2a",
        },
    ]

    t1_md, tuple_bindings = render_five_column_table1(ft_path, row_specs)
    (STUDY_DIR / "work" / "table1_five_col.md").write_text(t1_md + "\n", encoding="utf-8")

    bindings_p = STUDY_DIR / "work" / "reader_row_bindings.json"
    write_reader_row_bindings(
        bindings_p,
        frozen_tuples_path=ft_path,
        tuple_bindings=tuple_bindings,
        table_s1_bindings=table_s1_bindings,
    )

    # Verify reader_tables_clean on Table 1 + Supplementary_Tables.xlsx + reader_row_bindings.json
    ok_clean, clean_errs = verify_reader_tables_clean(
        main_md_text=t1_md,
        xlsx_path=xlsx_out,
        bindings_path=bindings_p,
        historical_manifest_path=STUDY_DIR / "stage0" / "historical_endpoints_manifest.json",
    )
    if not ok_clean:
        raise RuntimeError(f"READER_TABLES_CLEAN_FAILED: {clean_errs}")

    # Emit P0-5 five-surface panel provenance map
    panel_map = {
        "schema": "pentad.panel_provenance_map/5.4.w2.1",
        "study_id": "cesc-ano10-reforged-v54",
        "panels": [
            {
                "panel_id": "Fig2a",
                "source_table_relpath": "work/M1_M2_lcm/gse63514_per_specimen_ano10.tsv",
                "plotted_column": "ano10_log2_expr",
                "scale_type": "continuous",
                "interval_type": "iqr",
                "n_denominator": "120",
            },
            {
                "panel_id": "Fig2b",
                "source_table_relpath": "work/M1_M2_lcm/gse63514_per_specimen_ano10.tsv",
                "plotted_column": "ano10_log2_expr",
                "scale_type": "continuous",
                "interval_type": "ci95",
                "n_denominator": "76",
            },
            {
                "panel_id": "Fig2c",
                "source_table_relpath": "output/tables/Table_S2_PureLCM_Progression_and_H1_H2.tsv",
                "plotted_column": "effect_estimate|ci95_low|ci95_high",
                "scale_type": "continuous",
                "interval_type": "ci95",
                "n_denominator": "120",
            },
            {
                "panel_id": "Fig2e",
                "source_table_relpath": "output/tables/Table_S2B_ANO_Family_PureLCM_Specificity.tsv",
                "plotted_column": "gse63514_lcm_scc_vs_cin3_log2fc|gse9750_lcm_scc_vs_norm_log2fc",
                "scale_type": "discrete",
                "interval_type": "point",
                "n_denominator": "10",
                "forbidden_prose_or_legend_phrases": ["uniquely downregulated", "uniquely down-regulated", "uniquely reduced"],
            },
            {
                "panel_id": "Fig3a",
                "source_table_relpath": "output/tables/Table_S3_MultiCohort_OVB_Deconfounding.tsv",
                "plotted_column": "cohen_d_unadj|cohen_d_purity_adj",
                "scale_type": "continuous",
                "interval_type": "ci95",
                "n_denominator": "51",
                "forbidden_prose_or_legend_phrases": ["no pooled diamond"],
            },
            {
                "panel_id": "Fig3d",
                "source_table_relpath": "output/tables/Table_S3B_Forward_Simplex_Retention_Slice.tsv",
                "plotted_column": "asym_retention_pct|asym_boot_ci95_low|asym_boot_ci95_high",
                "scale_type": "continuous",
                "interval_type": "bootstrap",
                "n_denominator": "5000",
                "required_legend_or_prose_tokens": ["107.7%", "98.5%"],
            },
            {
                "panel_id": "Fig4a",
                "source_table_relpath": "output/tables/Table_S4A_scRNA_12Donor_Compartment_Hierarchy.tsv",
                "plotted_column": "mean_log1p_cp10k_endothelial|mean_log1p_cp10k_caf|mean_log1p_cp10k_epi|mean_log1p_cp10k_immune",
                "scale_type": "continuous",
                "interval_type": "iqr",
                "n_denominator": "104819",
                "required_legend_or_prose_tokens": ["9/12", "104,819"],
            },
            {
                "panel_id": "Fig4b",
                "source_table_relpath": "output/tables/Table_S4B_Subcluster_LME_Hierarchy.tsv",
                "plotted_column": "marginal_expr_log1p_cpm|marginal_ci95_low|marginal_ci95_high",
                "scale_type": "continuous",
                "interval_type": "ci95",
                "n_denominator": "104780",
            },
            {
                "panel_id": "Fig4c",
                "source_table_relpath": "work/M5_scrna/visium_3389_spots_hex_and_ckdtree.tsv",
                "plotted_column": "ano10_raw_log1p_cp10k|stromal_score_log1p",
                "scale_type": "discrete",
                "interval_type": "point",
                "n_denominator": "3389",
                "required_legend_or_prose_tokens": ["Low", "Mid", "High", "Peak"],
            },
            {
                "panel_id": "Fig4d",
                "source_table_relpath": "output/tables/Table_S4C_Visium_Border_Distance_Raw_vs_Residual.tsv",
                "plotted_column": "mean_stromal_adjusted_ano10",
                "scale_type": "continuous",
                "interval_type": "permutation",
                "n_denominator": "1000",
                "required_legend_or_prose_tokens": ["Table S4C"],
            },
            {
                "panel_id": "Fig5a",
                "source_table_relpath": "output/tables/Table_S5A_TCGA_CESC_SCC_chr3p_Arm_Regression.tsv",
                "plotted_column": "beta_cnv_std",
                "scale_type": "continuous",
                "interval_type": "point",
                "n_denominator": "429",
            },
            {
                "panel_id": "Fig5c",
                "source_table_relpath": "output/tables/Table_S5B_Hyeon2025_Audit_and_Pseudobulk_Decoupling.tsv",
                "plotted_column": "S5-G_total_log2cpm|S5-G_pure_epi_log2cpm",
                "scale_type": "continuous",
                "interval_type": "point",
                "n_denominator": "12",
                "required_legend_or_prose_tokens": ["z-score"],
            },
            {
                "panel_id": "Fig6b",
                "source_table_relpath": "output/tables/Table_S7A_TMEM16K_Ca2_Pocket_Geometry.tsv",
                "plotted_column": "dist_5oc9_CA701_A|dist_5oc9_CA702_A",
                "scale_type": "continuous",
                "interval_type": "point",
                "n_denominator": "7",
                "required_legend_or_prose_tokens": [
                    "N444", "Q445",
                    "E448", "D497",
                    "E500", "E529",
                    "D533", "2.21",
                ],
            },
            {
                "panel_id": "FigS1c",
                "source_table_relpath": "output/tables/Table_S3B_Forward_Simplex_Retention_Slice.tsv",
                "plotted_column": "asym_loo_min_pct|asym_loo_max_pct|asym_4endmember_pct",
                "scale_type": "continuous",
                "interval_type": "loo",
                "n_denominator": "12",
                "required_legend_or_prose_tokens": ["leave-one-out"],
            },
            {
                "panel_id": "FigS2c",
                "source_table_relpath": "work/M_pymol/tmem16k_5oc9_6r65_af_profile.tsv",
                "plotted_column": "alphafold_q9nw15_plddt|resolved_5oc9|resolved_6r65",
                "scale_type": "continuous",
                "interval_type": "point",
                "n_denominator": "660",
                "required_legend_or_prose_tokens": ["14–639", "88.92"],
            },
            {
                "panel_id": "FigS3a",
                "source_table_relpath": "work/M5_scrna/scrna_10subcluster_marker_dotplot_matrix.tsv",
                "plotted_column": "pct_expressed|mean_log1p_cp10k",
                "scale_type": "continuous",
                "interval_type": "point",
                "n_denominator": "10",
                "forbidden_prose_or_legend_phrases": ["exclusive marker separation", "exclusively expressed in B/Plasma"],
            },
        ],
    }
    (STUDY_DIR / "work" / "panel_provenance_map.json").write_text(
        json.dumps(panel_map, ensure_ascii=False, indent=2) + "\n", encoding="utf-8"
    )

    # Emit PI-confirmed real authorship & release sidecar (DEC-GLOBAL-024 A2 + DEC-STUDY-CESC-ANO10-V54-004)
    pi_auth = {
        "schema": "pentad.pi_confirmed_authorship/5.4.w2.1",
        "decision_ref": "DEC-STUDY-CESC-ANO10-V54-004",
        "status": "PI_CONFIRMED_FOR_SUBMISSION",
        "confirmed_by_pi": True,
        "code_repository_url_or_doi": "https://github.com/wtq3/cesc-ano10-sampling-context",
        "coauthor_approval_evidence": "全体作者已口头同意，由 PI 陈述，无微信截图",
        "approved_stage_a_schematics": {
            "Fig1": "cbfd54ccace5c0a1b91f27b1a0023e465e42e872d3a1fe97a51fea9eef8b231a",
            "Fig7_v5": "ff9184e9d120c5b49baf7f9b6c5100478a426c60ff49f40ba2272c2bedf2b3c7",
        },
        "authors": [
            {
                "name": "Tianqiang Wu",
                "role": "co_first",
                "initials": "T.W.",
                "orcid": "0009-0002-7563-7391",
                "email": "wutianqiang5@gmail.com",
                "affiliation": "Wenzhou TCM Hospital of Zhejiang Chinese Medical University, Wenzhou, Zhejiang, China",
            },
            {
                "name": "Xinyu Han",
                "role": "co_first",
                "initials": "X.Y.H.",
                "orcid": "0009-0000-8696-0886",
                "email": "786694387@qq.com",
                "affiliation": "Wenzhou TCM Hospital of Zhejiang Chinese Medical University, Wenzhou, Zhejiang, China",
            },
            {
                "name": "Xinxin Hu",
                "role": "co_corresponding",
                "initials": "X.X.H.",
                "orcid": "0009-0003-5048-6969",
                "email": "sunny-hxx@163.com",
                "affiliation": "Wenzhou TCM Hospital of Zhejiang Chinese Medical University, Wenzhou, Zhejiang, China",
            },
            {
                "name": "Yun Sun",
                "role": "senior_corresponding",
                "initials": "Y.S.",
                "orcid": "0009-0000-2584-7740",
                "email": "sunyun7304@outlook.com",
                "affiliation": "Wenzhou TCM Hospital of Zhejiang Chinese Medical University, Wenzhou, Zhejiang, China",
            },
        ],
        "funding_statement": (
            "This work was supported by the Joint Fund of Zhejiang Provincial Natural Science Foundation of China "
            "(grant no. LHDMY26H040003), Zhejiang Clinovation Pride (grant no. CXTD202502008), the Basic Science "
            "Research Project of the Wenzhou Science and Technology Bureau (grant no. YC20250122), and the Young "
            "Talent Project of Zhejiang Chinese Medical University (grant no. 2025FSYYZQ30)."
        ),
        "competing_interests": "The authors declare no competing interests.",
    }
    (STUDY_DIR / "work" / "pi_confirmed_authorship_and_release.json").write_text(
        json.dumps(pi_auth, ensure_ascii=False, indent=2) + "\n", encoding="utf-8"
    )

    # Emit closed Checkpoint_Memo spec for Post-PI-4 formal submission (MEMO-01 closed, zero deferred Stage B items)
    memo_spec = {
        "schema": "pentad.checkpoint_memo_spec/5.4.w2.1",
        "title": "Post-PI-4 Stage B Formal Submission Closure Memo",
        "study_id": "cesc-ano10-reforged-v54",
        "checkpoint_stage": "Post-PI-4 Stage B Formal Submission",
        "target_journal": "Functional & Integrative Genomics (Springer Nature)",
        "stage_b_deferred_items": [],
        "pending_placeholders": [],
        "closed_items": [
            {
                "item_id": "MEMO-01",
                "category": "Code Repository Release",
                "status": "CLOSED",
                "resolved_url": "https://github.com/wtq3/cesc-ano10-sampling-context",
            },
            {
                "item_id": "MEMO-02",
                "category": "Stage B Vector Schematic Redraw (Figures 1 & 7)",
                "status": "CLOSED_IN_STAGE_B",
            },
            {
                "item_id": "MEMO-03",
                "category": "Author & Grant Verification",
                "status": "CLOSED_BY_DEC_004",
            },
        ],
    }
    (STUDY_DIR / "work" / "checkpoint_memo_spec.json").write_text(
        json.dumps(memo_spec, ensure_ascii=False, indent=2) + "\n", encoding="utf-8"
    )

    log_p = STUDY_DIR / "output" / "logs" / "09_purify_reader_tables_and_sidecars.sessionInfo.txt"
    log_p.parent.mkdir(parents=True, exist_ok=True)
    log_p.write_text(
        f"Script: 09_purify_reader_tables_and_sidecars.py\n"
        f"UTC: {dt.datetime.now(dt.timezone.utc).isoformat()}\n"
        f"Python: {sys.version.splitlines()[0]}\n"
        f"Platform: {platform.platform()}\n"
        f"Packages: openpyxl={openpyxl.__version__}\n"
        f"Sheets: {len(wb.sheetnames)} ({', '.join(wb.sheetnames)})\n",
        encoding="utf-8",
    )
    print(json.dumps({"ok": True, "sheets": wb.sheetnames, "ano10_s5a_row": ano10_s5a_row}, ensure_ascii=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
