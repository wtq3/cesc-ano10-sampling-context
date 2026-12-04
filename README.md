# Sampling-Context Resolution of *ANO10* Downregulation in Cervical Squamous Cell Carcinoma

Companion analysis code, stage-0 pre-specified configuration manifests, derived summary tables, frozen PyMOL ray-traced structural panels, and minimal reproducible public example for:

> **Tissue sampling and the cellular context of *ANO10* expression in cervical squamous cell carcinoma**
>
> Tianqiang Wu† (`wutianqiang5@gmail.com`, ORCID `0009-0002-7563-7391`), Xinyu Han† (`0009-0000-8696-0886`), Xinxin Hu‡ (`0009-0003-5048-6969`), and Yun Sun‡ (`0009-0000-2584-7740`)
>
> Department of Gynecology, Wenzhou TCM Hospital of Zhejiang Chinese Medical University, Wenzhou, Zhejiang, China.

Repository URL: <https://github.com/wtq3/cesc-ano10-sampling-context>

---

## Quick Start: Minimal Reproducible Public Example (< 5 s, Standard Library Python 3.11+)

From the repository root, run:

```bash
python -B public_repro/run_minimal_public_example.py
```

This script reads the exported GSE63514 specimen-level *ANO10* (`218910_at`) table (`work/M1_M2_lcm/gse63514_per_specimen_ano10.tsv`) and reproduces from first principles:
- **H1** pre-invasive ordinal progression slope across 76 laser-capture microdissected (LCM) cervical intraepithelial neoplasia specimens (`14 CIN1`, `22 CIN2`, `40 CIN3`): `beta = -0.17944926` (`t = -1.32177585`);
- **H2** invasive transition contrast (`20` pure-LCM SCC minus `40` pure-LCM CIN3): `log2FC = -1.44382468`;
- Pure-LCM SCC (`n = 20`) vs normal epithelium (`n = 24`) pooled-SD standardized difference: `Cohen's d = -3.49663054`;
- Dissection-mode sensitivity (`8` whole-section SCC minus `20` pure-LCM SCC within GSE63514): `Cohen's d = +0.04212345`.

Output is written to `public_repro/minimal_example_output.json` (deterministic SHA-256 `8b42c6c42c2c0ab35b29a128de0013fad610c835d6ea43b826f81bddfd4fe04d`). All pre-specified analysis manifests (`stage0/*.json`), derived intermediate tables and frozen PyMOL renders (`work/**`), and reader summary tables (`output/tables/*.tsv`) are bundled directly in this repository so downstream figure and table builders (`07a`–`07d`, `08b`, `08c`, `09`) run out of the box without raw cohorts or external helper directories.

---

## Script Inventory (`scripts/00..09`)

| Script | Environment | Description |
|---|---|---|
| `scripts/00_posctrl_gse51981.R` | R 4.6.1 (`limma`) | Methodological pipeline benchmark on GSE51981 (`max_iqr` tie-break invariance & label-permutation calibration; requires raw GEO matrix under `data/raw/posctrl/`) |
| `scripts/01_stage1_pure_lcm_and_ovb.R` | R 4.6.1 (`limma`, `pROC`) | GSE63514 pure-LCM contrasts (H1, H2), dissection sensitivity, multi-cohort OVB decomposition (`GSE9750`, `GSE52903` summary receipt), and *ANO1*–*ANO10* family profile (`stage0/reforge_analysis_plan.json` & `stage0/inherited_validation_receipt.json` bundled) |
| `scripts/02_stage2_scrna_endmembers_and_visium_ckdtree.py` | Python 3.11 (`scipy`, `numpy`, `pandas`) | GSE279998 12-donor primary SCC scRNA-seq compartment endmembers (`nlme` inputs), GSE208653 sensitivity, and GSE208654 10x Visium `cKDTree` spatial border profiles |
| `scripts/02b_visium_border_permutation.py` | Python 3.11 (`numpy`, `scipy`) | Within-slide spatial permutation calibration (`B = 1,000`) for Visium border distance bins |
| `scripts/02c_scrna_qc_and_marker_audit.py` | Python 3.11 (`matplotlib`, `numpy`) | Canonical marker validation and per-donor mitochondrial/gene QC summary (Supplementary Fig. S3) |
| `scripts/03_stage2_forward_simplex_and_lme.R` | R 4.6.1 (`nlme` 3.1-169) | Donor-level linear mixed-effects (`nlme::lme`) 10-subcluster contrast and parameter-free three-compartment forward simplex mixing simulation |
| `scripts/04_stage2_tcga_chr3p_429_arm_control.py` | Python 3.11 (`scipy`, `statsmodels`) | TCGA-CESC primary squamous (`n = 244`) batch-normalized `log2(RSEM + 1)` chr3p arm-wide 429-gene *cis*-dosage benchmark (`H3`), HM450 CpG methylation, and Hyeon et al. proteogenomic comparison (`H4`) |
| `scripts/07a_fig2_lcm_progression_and_dissection.R` | R 4.6.1 (`ggplot2`, `patchwork`) | Figure 2 quantitative rendering from bundled `work/M1_M2_lcm/` and `output/tables/` |
| `scripts/07b_fig3_sampling_deconfounding_forest.R` | R 4.6.1 (`ggplot2`, `patchwork`) | Figure 3 quantitative rendering from bundled `stage0/inherited_validation_receipt.json` and `work/` |
| `scripts/07c_fig4_donor_scrna_and_visium_context.R` | R 4.6.1 (`ggplot2`, `patchwork`) | Figure 4 & Supplementary Fig. S1 quantitative rendering |
| `scripts/07d_fig5_tcga_chr3p_arm_and_hyeon_subtypes.R` | R 4.6.1 (`ggplot2`, `patchwork`) | Figure 5 quantitative rendering |
| `scripts/08a_compute_tmem16k_5oc9_6r65_metrics.py` | Python 3.11 (`numpy`) | Open-groove human TMEM16K X-ray homodimer crystal forms `5OC9` (3.20 Å, lipidic cubic phase) and `6R65` (3.50 Å, vapour diffusion; 611 resolved Chain A residues across positions 14–639) `Ca2+`-coordinating distances and Kabsch SVD Chain A `Calpha` RMSD (`0.546 Å` across `600` shared `Calpha` pairs) |
| `scripts/08b_compose_figs2_structure_5oc9_6r65.py` | Python 3.11 (`Pillow`, `matplotlib`) | Supplementary Figure S2 composite assembly (uses bundled `work/M_pymol/` PyMOL 3.1.0 ray-traced panels) |
| `scripts/08c_update_msa_and_render_fig6_figs2.py` | Python 3.11 (`matplotlib`, `Pillow`) | Clustal Omega 1.2.4 paralog alignment table (`Table_S7C`), Figure 6, and Supplementary Figure S2 rendering |
| `scripts/09_purify_reader_tables_and_sidecars.py` | Python 3.11 (`openpyxl`) | Supplementary Tables workbook (`Supplementary_Tables.xlsx`, 14 worksheets), five-column `Table 1`, and reader row bindings |

---

## Public Data Accessions

All cohorts and structural entries analyzed in this study are publicly available without restriction:
- **NCBI GEO**: `GSE63514`, `GSE9750`, `GSE52903`, `GSE51981` (methodological positive control), `GSE279998` (12-donor primary SCC scRNA-seq), `GSE208653` (companion scRNA-seq), `GSE208654` (10x Visium spatial transcriptomics).
- **NCI GDC / cBioPortal PanCancer Atlas**: `TCGA-CESC` (`n = 244` primary cervical squamous cell carcinomas).
- **RCSB PDB / AlphaFold / Public Annotations**: `5OC9` (open groove, 3.20 Å), `6R65` (open groove, 3.50 Å), `AF-Q9NW15-F1-v6` (`Q9NW15`), `GTEx v10`, `Human Protein Atlas v24.0`, `ClinVar`, `gnomAD v4.1`.
