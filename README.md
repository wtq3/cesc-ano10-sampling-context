# Cross-Cohort Microdissected, Single-Cell, and Spatial Analyses of *ANO10* Expression and Comparator Sensitivity in Cervical Squamous Cell Carcinoma

Companion reproducible analysis scripts, row-level source data tables, frozen PyMOL 3D crystal renders, and minimal public verification example for:

> **Cross-cohort microdissected, single-cell, and spatial analyses of *ANO10* expression and comparator sensitivity in cervical squamous cell carcinoma**
>
> Tianqiang Wu† (`wutianqiang5@gmail.com`, ORCID `0009-0002-7563-7391`), Xinyu Han† (`0009-0000-8696-0886`), Xinxin Hu‡ (`0009-0003-5048-6969`), and Yun Sun‡ (`0009-0000-2584-7740`)
>
> Department of Gynecology, Wenzhou TCM Hospital of Zhejiang Chinese Medical University, Wenzhou, Zhejiang, China.

Target Journal: *Functional & Integrative Genomics* (Collection: *Integrative Multi-omics and Spatial Genomics for Human Disease*)  
Repository URL: <https://github.com/wtq3/cesc-ano10-sampling-context>

---

## 1. Quick Start: Minimal Reproducible Public Example (< 5 s, Standard Library Python 3.11+)

From the repository root, run:

```bash
python -B public_repro/run_minimal_public_example.py
```

This script reads the exported GSE63514 specimen-level *ANO10* (`218910_at`) GC-RMA table (`work/M1_M2_lcm/gse63514_per_specimen_ano10.tsv`) and reproduces from first principles:
- Pre-invasive linear slope across 76 laser-capture microdissected (LCM) cervical intraepithelial neoplasia specimens (`14 CIN1`, `22 CIN2`, `40 CIN3`): `beta = -0.17944926` (`t = -1.32177585`);
- Invasive vs pre-invasive LCM contrast (`20` pure-LCM SCC minus `40` pure-LCM CIN3): `log2FC = -1.44382468`;
- Pure-LCM SCC (`n = 20`) vs normal epithelium (`n = 24`) pooled-SD standardized difference: `Cohen's d = -3.49663054`;
- High-purity dissection comparison (`8` whole-section SCC [>80% tumour cellularity] minus `20` pure-LCM SCC): `Cohen's d = +0.04212345`.

---

## 2. Out-of-the-Box Figure & Workbook Reproduction from Bundled `source_data/` and `output/tables/`

All row-level source tables underlying Figures 2–6, Supplementary Figures S1–S3, Table 1, and Online Resource 2 (`10142_ESM2.xlsx`, 24 data worksheets) are bundled directly under `source_data/` and `output/tables/`:

```bash
# Render 160-mm quantitative panels Figs. 2-5 and Supplementary Fig. S1 (R 4.6.1: ggplot2, patchwork)
Rscript scripts/07_render_quantitative_figures_2_to_5_and_s1.R

# Render 160-mm structural and single-cell QC panels Fig. 6, Supplementary Figs. S2 and S3 (Python 3.11: matplotlib, Pillow, numpy)
python scripts/08_render_structure_and_scrna_qc_figures_6_s2_s3.py

# Compile the 25-worksheet Online Resource 2 spreadsheet from output/tables/*.tsv (Python 3.11: openpyxl)
python scripts/09_build_online_resource_2_workbook.py
```

---

## 3. Repository Layout

- `output/tables/`: Complete 1-to-1 TSV exports of `Table_1_Main_Summary.tsv` and all 24 data worksheets (`Table_S1.tsv` through `Table_S7D_660Res_5OC9_6R65_AF.tsv`) corresponding to `Online Resource 2` (`10142_ESM2.xlsx`).
- `source_data/`: Standalone row-level analysis outputs and coordinates backing every quantitative figure panel (181 per-specimen bulk array values, official GPL570/GPL96 probe mappings, unified `8+6` and `8+7` OVB decompositions with `B = 6,000` bootstrap intervals, order-invariant 5-point marginal quadrature 209-point 2D simplex grids and 15-point 1D slices, 12-donor single-cell barcode accounting and 10-subcluster `nlme::lme` summaries, 3,389 Visium spot coordinates and 9-bin 1,000-shuffle intervals, 436 chromosome 3p TCGA-CESC regression rows, Hyeon et al. 2025 `Table S3B-Prot` row 1683 and 12-donor pseudobulk correlations, 14-pair TMEM16K `O–Ca2+` distances, Clustal Omega alignment, and 660-residue `5OC9`/`6R65`/AlphaFold coordinates).
- `scripts/`:
  - `00_posctrl_gse51981.R`: Methodological probe-collapse and permutation calibration script.
  - `01_bulk_lcm_ovb_and_order_invariant_mixture.R`: Primary bulk `limma` contrasts, post hoc difference-in-differences, `ANO1`–`ANO10` BH FDR, unified `8+6`/`8+7` OVB + stratified bootstrap, 10-subcluster `nlme::lme`, and order-invariant 5-point marginal quadrature mixture model.
  - `07_render_quantitative_figures_2_to_5_and_s1.R`: Direct figure renderer for Figs. 2–5 and Supplementary Fig. S1.
  - `08_render_structure_and_scrna_qc_figures_6_s2_s3.py`: Direct figure renderer for Fig. 6 and Supplementary Figs. S2–S3.
  - `09_build_online_resource_2_workbook.py`: Direct `.xlsx` workbook compiler for Online Resource 2.
- `work/M_pymol/`: Frozen PyMOL 3.1.0 ray-traced open-groove human TMEM16K (`5OC9` / `6R65`) renders and camera projection metadata.
- `public_repro/run_minimal_public_example.py`: Zero-dependency standard-library verification script.

---

## 4. Public Data Accessions

- **NCBI GEO**: `GSE63514`, `GSE9750`, `GSE279998`, `GSE208654`, `GSE208653` (with `GSE52903` referenced via pre-computed discovery-stage summary estimates archived without sample-level refitting in `output/tables/Table_S3A_MultiCohort_OVB.tsv`; signed retention defined as `(adjusted d / unadjusted d) * 100%`, and `GSE52903` adjusted-`d` `SE = 0.3003` back-calculated from its rounded 95% CI `[-1.13, +0.07]` at `df = 64`).
- **NCI GDC / cBioPortal PanCancer Atlas**: `TCGA-CESC` (`n = 244` complete-case primary cervical squamous cell carcinomas).
- **Published Proteogenomic Supplement**: Hyeon et al. (2025) *Mol Cancer* 24:77 (`https://doi.org/10.1186/s12943-025-02256-3`, Supplementary Table S3B-Prot, row 1683).
- **Molecular & Structural Databases**: Ensembl `GRCh38.p14` (`ENSG00000160746`), GTEx `v10`, Human Protein Atlas `v24.0` (`HPA051569`), gnomAD `v4.1.0`, NCBI ClinVar, RCSB PDB `5OC9` and `6R65`, AlphaFold `AF-Q9NW15-F1-v6`.
