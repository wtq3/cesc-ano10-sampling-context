#!/usr/bin/env python3
"""Stage 2-3 Ace 4 (M6): Pure-Python TMEM16K Crystal Metrics (5OC9 vs 6R65), ClinVar SCAR10 Mapping,
AlphaFold Q9NW15 pLDDT Profile, ANO1-ANO10 Ca2+-Pocket MSA, and PyMOL scene_spec.json Generator.

Strictly 0 subprocess calls (Step 1 of the Endogenous 3D PyMOL Split Seam).
"""
from __future__ import annotations

import csv
import datetime as dt
import gzip
import json
import math
import os
import pathlib
import platform
import re
import sys

sys.dont_write_bytecode = True
for _tv in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_tv] = "6"

import numpy as np

STUDY_DIR = pathlib.Path(__file__).resolve().parents[1]

AA3_TO_1 = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
    "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
    "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
    "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
}


def parse_mmcif_chain_a(cif_path: pathlib.Path, gzipped: bool = True) -> tuple[dict[int, tuple[str, np.ndarray]], dict[int, list[tuple[str, np.ndarray]]], dict[int, np.ndarray], dict[int, float]]:
    opener = (lambda p: gzip.open(p, "rt", encoding="utf-8")) if gzipped else (lambda p: p.open("r", encoding="utf-8"))
    ca_atoms: dict[int, tuple[str, np.ndarray]] = {}
    heavy_atoms: dict[int, list[tuple[str, np.ndarray]]] = {}
    ca_ions: dict[int, np.ndarray] = {}
    bfactors: dict[int, float] = {}

    with opener(cif_path) as fh:
        cols: list[str] = []
        in_atom = False
        for line in fh:
            if line.startswith("_atom_site."):
                cols.append(line.strip().split(".")[1])
                in_atom = True
            elif in_atom and (line.startswith("ATOM ") or line.startswith("HETATM ")):
                parts = line.split()
                if len(parts) < len(cols):
                    continue
                rec = dict(zip(cols, parts))
                if rec.get("pdbx_PDB_model_num", "1") != "1":
                    continue
                alt = rec.get("label_alt_id", ".")
                if alt not in (".", "?", "A"):
                    continue
                chain = rec.get("auth_asym_id") or rec.get("label_asym_id")
                if chain != "A":
                    continue
                comp = rec.get("auth_comp_id") or rec.get("label_comp_id")
                seq_s = rec.get("auth_seq_id") or rec.get("label_seq_id")
                try:
                    seq = int(seq_s)
                except ValueError:
                    continue
                xyz = np.array([float(rec["Cartn_x"]), float(rec["Cartn_y"]), float(rec["Cartn_z"])], dtype=np.float64)
                if comp == "CA" and rec.get("group_PDB") == "HETATM":
                    ca_ions[seq] = xyz
                elif rec.get("group_PDB") == "ATOM" and rec.get("type_symbol", "") != "H":
                    aname = rec.get("auth_atom_id") or rec.get("label_atom_id")
                    heavy_atoms.setdefault(seq, []).append((aname, xyz))
                    if aname == "CA":
                        ca_atoms[seq] = (comp, xyz)
                        try:
                            bfactors[seq] = float(rec.get("B_iso_or_equiv", "0"))
                        except ValueError:
                            pass
            elif in_atom and line.startswith("#"):
                if ca_atoms:
                    in_atom = False
    return ca_atoms, heavy_atoms, ca_ions, bfactors


def kabsch_rmsd(P: np.ndarray, Q: np.ndarray) -> tuple[float, np.ndarray]:
    """Superpose mobile P onto target Q via exact Kabsch SVD; returns (rmsd, aligned_P_per_residue_dist)."""
    pc = P - P.mean(axis=0)
    qc = Q - Q.mean(axis=0)
    H = pc.T @ qc
    U, _, Vt = np.linalg.svd(H)
    d = np.linalg.det(Vt.T @ U.T)
    S = np.diag([1.0, 1.0, 1.0 if d >= 0 else -1.0])
    R = U @ S @ Vt
    P_aln = pc @ R + Q.mean(axis=0)
    diffs = np.linalg.norm(P_aln - Q, axis=1)
    rmsd = float(np.sqrt(np.mean(diffs ** 2)))
    return rmsd, diffs


def nw_align_global(seq1: str, seq2: str, match: int = 3, mismatch: int = -1, gap: int = -4) -> tuple[str, str]:
    """Deterministic Needleman-Wunsch global pairwise aligner for homologous TMEM16 transmembrane segments."""
    n, m = len(seq1), len(seq2)
    dp = np.zeros((n + 1, m + 1), dtype=np.int32)
    ptr = np.zeros((n + 1, m + 1), dtype=np.int8)
    for i in range(1, n + 1):
        dp[i, 0] = i * gap
        ptr[i, 0] = 1
    for j in range(1, m + 1):
        dp[0, j] = j * gap
        ptr[0, j] = 2
    for i in range(1, n + 1):
        c1 = seq1[i - 1]
        for j in range(1, m + 1):
            c2 = seq2[j - 1]
            sc_d = dp[i - 1, j - 1] + (match if c1 == c2 else (1 if (c1 in "DE" and c2 in "DE") or (c1 in "NQ" and c2 in "NQ") or (c1 in "ILVM" and c2 in "ILVM") else mismatch))
            sc_u = dp[i - 1, j] + gap
            sc_l = dp[i, j - 1] + gap
            if sc_d >= sc_u and sc_d >= sc_l:
                dp[i, j] = sc_d; ptr[i, j] = 0
            elif sc_u >= sc_l:
                dp[i, j] = sc_u; ptr[i, j] = 1
            else:
                dp[i, j] = sc_l; ptr[i, j] = 2
    a1, a2 = [], []
    i, j = n, m
    while i > 0 or j > 0:
        p = ptr[i, j]
        if p == 0:
            a1.append(seq1[i - 1]); a2.append(seq2[j - 1]); i -= 1; j -= 1
        elif p == 1:
            a1.append(seq1[i - 1]); a2.append("-"); i -= 1
        else:
            a1.append("-"); a2.append(seq2[j - 1]); j -= 1
    return "".join(reversed(a1)), "".join(reversed(a2))


def main() -> int:
    pdb_dir = STUDY_DIR / "data/raw/pdb"
    ca5, hv5, ions5, _ = parse_mmcif_chain_a(pdb_dir / "5OC9.cif.gz", gzipped=True)
    ca6, hv6, ions6, _ = parse_mmcif_chain_a(pdb_dir / "6R65.cif.gz", gzipped=True)

    shared_res = sorted(set(ca5.keys()) & set(ca6.keys()))
    Q5 = np.vstack([ca5[r][1] for r in shared_res])
    P6 = np.vstack([ca6[r][1] for r in shared_res])
    full_rmsd, per_res_disp = kabsch_rmsd(P6, Q5)

    # Groove TM3-TM6 (354..468) vs Ca2+-sensing TM7-TM8 (494..540)
    grv_mask = np.array([(354 <= r <= 468) for r in shared_res])
    ca_hlx_mask = np.array([(494 <= r <= 540) for r in shared_res])
    groove_rmsd = float(np.sqrt(np.mean(per_res_disp[grv_mask] ** 2)))
    ca_hlx_rmsd = float(np.sqrt(np.mean(per_res_disp[ca_hlx_mask] ** 2)))

    out_m = STUDY_DIR / "work/M_pymol"
    out_m.mkdir(parents=True, exist_ok=True)

    # 1. Per-residue C-alpha displacement + AlphaFold Q9NW15 pLDDT profile
    af_cifs = sorted((STUDY_DIR / "work/plugin_sandbox/alphafold_q9nw15").glob("*.cif"))
    af_plddt: dict[int, float] = {}
    if af_cifs:
        _, _, _, af_plddt = parse_mmcif_chain_a(af_cifs[0], gzipped=False)

    disp_map = dict(zip(shared_res, per_res_disp))
    all_660 = range(1, 661)
    trace_rows = []
    for r in all_660:
        in_5oc9 = r in ca5
        in_6r65 = r in ca6
        trace_rows.append({
            "res_num": r,
            "aa_5oc9": AA3_TO_1.get(ca5[r][0], "X") if in_5oc9 else "NA",
            "resolved_5oc9": int(in_5oc9),
            "resolved_6r65": int(in_6r65),
            "ca_displacement_5oc9_vs_6r65_A": round(float(disp_map[r]), 4) if r in disp_map else "NA",
            "alphafold_q9nw15_plddt": round(float(af_plddt[r]), 2) if r in af_plddt else "NA",
        })
    with (out_m / "tmem16k_5oc9_6r65_af_profile.tsv").open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(trace_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(trace_rows)

    # 2. Dual Ca2+ binding pocket (CA701 & CA702) heavy-atom coordination distances in 5OC9 & 6R65
    pocket_res = [444, 445, 448, 497, 500, 529, 533]
    coord_rows = []
    for r in pocket_res:
        aa3 = ca5[r][0]
        d_701_5 = min(float(np.linalg.norm(xyz - ions5[701])) for _, xyz in hv5[r])
        d_702_5 = min(float(np.linalg.norm(xyz - ions5[702])) for _, xyz in hv5[r])
        d_min_6 = min(float(np.linalg.norm(xyz - iv)) for _, xyz in hv6.get(r, []) for iv in ions6.values()) if (r in hv6 and ions6) else float("nan")
        coord_rows.append({
            "res_num": r,
            "residue_label": f"{AA3_TO_1.get(aa3, 'X')}{r}",
            "tm_helix": "TM6" if r < 470 else ("TM7" if r < 515 else "TM8"),
            "dist_5oc9_CA701_A": round(d_701_5, 3),
            "dist_5oc9_CA702_A": round(d_702_5, 3),
            "min_dist_5oc9_Ca2_A": round(min(d_701_5, d_702_5), 3),
            "min_dist_6r65_Ca2_A": round(d_min_6, 3) if math.isfinite(d_min_6) else "NA",
        })
    with (STUDY_DIR / "output/tables/Table_S7A_TMEM16K_Ca2_Pocket_Geometry.tsv").open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(coord_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(coord_rows)

    # 3. Map ClinVar SCAR10 pathogenic/LP missense variants onto Q9NW15 / 5OC9 structure
    clin_p = STUDY_DIR / "work/plugin_sandbox/clinvar_ano10_summary.json"
    scar10_rows = []
    seen_pos: set[int] = set()
    if clin_p.is_file():
        c_arr = json.loads(clin_p.read_text(encoding="utf-8"))
        for item in c_arr:
            title_s = str(item.get("title") or "")
            m = re.search(r"\(p\.([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2})\)", title_s)
            if not m:
                continue
            ref3, pos_s, alt3 = m.group(1).upper(), int(m.group(2)), m.group(3).upper()
            if alt3 == "TER" or ref3 == alt3:
                continue
            domain = (
                "N_term_Ferredoxin" if pos_s <= 204
                else ("Scramblase_Groove_TM3_TM6" if 354 <= pos_s <= 468
                      else ("Ca2_Sensor_TM7_TM8" if 494 <= pos_s <= 540 else "TM_Scaffold_or_Loop"))
            )
            min_ca_dist = float("nan")
            if pos_s in ca5 and 701 in ions5 and 702 in ions5:
                min_ca_dist = min(float(np.linalg.norm(ca5[pos_s][1] - ions5[701])), float(np.linalg.norm(ca5[pos_s][1] - ions5[702])))
            seen_pos.add(pos_s)
            scar10_rows.append({
                "variant_id": item.get("variant_id"),
                "hgvs_p": f"p.{m.group(1)}{pos_s}{m.group(3)}",
                "res_num": pos_s,
                "clinical_significance": item.get("clinical_significance"),
                "structural_domain": domain,
                "resolved_in_5oc9": int(pos_s in ca5),
                "dist_to_nearest_Ca2_A": round(min_ca_dist, 2) if math.isfinite(min_ca_dist) else "NA",
                "alphafold_plddt": round(float(af_plddt[pos_s]), 2) if pos_s in af_plddt else "NA",
            })
    scar10_rows.sort(key=lambda x: int(x["res_num"]))
    with (STUDY_DIR / "output/tables/Table_S7B_ClinVar_SCAR10_Structural_Mapping.tsv").open("w", encoding="utf-8", newline="") as fh:
        if scar10_rows:
            w = csv.DictWriter(fh, fieldnames=list(scar10_rows[0].keys()), delimiter="\t")
            w.writeheader()
            w.writerows(scar10_rows)

    # 4. ANO1..ANO10 Ca2+-binding pocket sequence alignment (TM6 / TM7 / TM8 acidic pentad conservation)
    fa_p = STUDY_DIR / "work/plugin_sandbox/ano1_to_ano10_canonical.fasta"
    seqs: dict[str, str] = {}
    cur_k = ""
    for ln in fa_p.read_text(encoding="utf-8").splitlines():
        if ln.startswith(">"):
            cur_k = ln[1:].split("|")[0].strip()
            seqs[cur_k] = ""
        elif cur_k:
            seqs[cur_k] += ln.strip()

    ref_s = seqs["ANO10"]
    # Align TM6 (ANO10 438..453: SQILNQIMESFLPY) and TM7-TM8 (ANO10 491..538) separately across paralogs
    # because the extracellular TM6-TM7 loop varies in length by 10-25 aa across human ANO1..ANO10!
    ref_tm6 = ref_s[439:453]    # ANO10 440..453 (N444 = index 4, Q445 = index 5, E448 = index 8)
    ref_tm78 = ref_s[492:537]   # ANO10 493..537 (D497 = index 4, E500 = index 7, E529 = index 36, D533 = index 40)
    msa_rows = []

    def best_ungapped_motif(full_seq: str, motif: str, start_lo: int, start_hi: int) -> tuple[int, str]:
        mlen = len(motif)
        best_s = -10**9
        best_i = start_lo
        for i in range(max(0, start_lo), max(1, min(len(full_seq) - mlen + 1, start_hi))):
            cand = full_seq[i : i + mlen]
            sc = sum(
                5 if c1 == c2 else (3 if (c1 in "DE" and c2 in "DE") or (c1 in "NQ" and c2 in "NQ") or (c1 in "FYW" and c2 in "FYW") or (c1 in "ILVM" and c2 in "ILVM") else -2)
                for c1, c2 in zip(motif, cand)
            )
            if sc > best_s:
                best_s = sc
                best_i = i
        return best_i, full_seq[best_i : best_i + mlen]

    for k in range(1, 11):
        gnm = f"ANO{k}"
        full_p = seqs.get(gnm, "")
        if not full_p:
            continue
        # Locate TM7-TM8 (45-aa conserved block) in C-terminal half first, then TM6 40..90 aa upstream!
        i_78, seg_78 = best_ungapped_motif(full_p, ref_tm78, len(full_p) // 3, len(full_p) - 45)
        i_6, seg_6 = best_ungapped_motif(full_p, ref_tm6, max(0, i_78 - 95), max(1, i_78 - 35))
        tm6_s = seg_6
        tm7_s = seg_78[:13]   # 493..505
        tm8_s = seg_78[32:45] # 525..537
        p444 = tm6_s[4] if len(tm6_s) > 4 else "-"
        p448 = tm6_s[8] if len(tm6_s) > 8 else "-"
        p497 = seg_78[4] if len(seg_78) > 4 else "-"
        p500 = seg_78[7] if len(seg_78) > 7 else "-"
        p529 = seg_78[36] if len(seg_78) > 36 else "-"
        p533 = seg_78[40] if len(seg_78) > 40 else "-"
        pentad_conserved = sum(1 for ch in (p448, p497, p500, p529, p533) if ch in ("D", "E"))
        msa_rows.append({
            "gene_symbol": gnm,
            "protein_len_aa": len(full_p),
            "aligned_start_aa": i_6 + 1,
            "TM6_440_453": tm6_s,
            "TM7_493_505": tm7_s,
            "TM8_525_537": tm8_s,
            "pos444_eq": p444,
            "pos448_eq": p448,
            "pos497_eq": p497,
            "pos500_eq": p500,
            "pos529_eq": p529,
            "pos533_eq": p533,
            "acidic_pentad_conserved_of_5": pentad_conserved,
        })
    with (STUDY_DIR / "output/tables/Table_S7C_ANO_Family_Ca2_Pocket_MSA.tsv").open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(msa_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(msa_rows)

    # 5. Emit declarative PyMOL 3.1.0 scene_spec.json (Morandi_MultiOmics_Classic)
    scar_sel_res = "+".join(str(r) for r in sorted(r for r in seen_pos if r in ca5)[:12]) or "384+615"
    ledger = json.loads((STUDY_DIR / "work/figure_color_ledger.json").read_text(encoding="utf-8"))
    pr = ledger["pymol_roles"]

    scene_spec = {
        "palette": "Morandi_MultiOmics_Classic",
        "palette_overrides": {
            "primary": pr["chainA_scaffold"],
            "secondary": pr["chainA_ca2_coordinating_tm7_tm8"],
            "highlight": pr["scar10_missense"],
            "accent": pr["chainA_6r65_overlay"],
            "metal": pr["ca2_ions"],
            "dash": pr["coord_dash"],
            "stick_c": "#5E646C",
            "outline": pr["outline"],
        },
        "max_threads": 6,
        "field_of_view": 20.0,
        "structures": [
            {
                "name": "tmem16k_5oc9_A",
                "path": (pdb_dir / "5OC9.cif.gz").as_posix(),
                "chain": "A",
                "remove_sel": "hetatm and not resn CA",
                "representation": "cartoon",
                "color_hex": pr["chainA_scaffold"],
            },
            {
                "name": "tmem16k_5oc9_B",
                "path": (pdb_dir / "5OC9.cif.gz").as_posix(),
                "chain": "B",
                "remove_sel": "hetatm and not resn CA",
                "representation": "cartoon",
                "color_hex": pr["chainB_partner"],
                "cartoon_transparency": 0.35,
            },
            {
                "name": "tmem16k_6r65_A",
                "path": (pdb_dir / "6R65.cif.gz").as_posix(),
                "chain": "A",
                "remove_sel": "hetatm",
                "representation": "cartoon",
                "color_hex": pr["chainA_6r65_overlay"],
                "cartoon_transparency": 0.45,
            },
        ],
        "superpose": [{"mobile": "tmem16k_6r65_A", "target": "tmem16k_5oc9_A", "method": "align"}],
        "domain_highlights": [
            {"selection": "tmem16k_5oc9_A and polymer and resi 14-204", "color_hex": pr["chainA_nterm_ferredoxin"]},
            {"selection": "tmem16k_5oc9_A and polymer and resi 354-388+426-468", "color_hex": pr["chainA_groove_tm3_tm6"]},
            {"selection": "tmem16k_5oc9_A and polymer and resi 494-512+517-540", "color_hex": pr["chainA_ca2_coordinating_tm7_tm8"]},
            {"selection": "(tmem16k_5oc9_A or tmem16k_5oc9_B) and resn CA", "representation": "spheres", "color_hex": pr["ca2_ions"], "sphere_scale": 0.56},
            {"selection": f"tmem16k_5oc9_A and resi {scar_sel_res} and name CA", "representation": "spheres", "color_hex": pr["scar10_missense"], "sphere_scale": 0.48},
            {
                "selection": "tmem16k_5oc9_A and resi 444+445+448+497+500+529+533 and (sidechain or name CA)",
                "representation": "sticks",
                "atom_coloring": True,
                "stick_c_hex": "#5E646C",
                "stick_radius": 0.16,
            },
        ],
        "distances": [
            {"name": "d_n444_ca701", "sel1": "tmem16k_5oc9_A and resi 444 and name OD1", "sel2": "tmem16k_5oc9_A and resn CA and resi 701", "color_hex": pr["coord_dash"]},
            {"name": "d_e448_ca701", "sel1": "tmem16k_5oc9_A and resi 448 and name OE1", "sel2": "tmem16k_5oc9_A and resn CA and resi 701", "color_hex": pr["coord_dash"]},
            {"name": "d_e500_ca701", "sel1": "tmem16k_5oc9_A and resi 500 and name OE2", "sel2": "tmem16k_5oc9_A and resn CA and resi 701", "color_hex": pr["coord_dash"]},
            {"name": "d_e529_ca701", "sel1": "tmem16k_5oc9_A and resi 529 and name OE1", "sel2": "tmem16k_5oc9_A and resn CA and resi 701", "color_hex": pr["coord_dash"]},
            {"name": "d_d497_ca702", "sel1": "tmem16k_5oc9_A and resi 497 and name OD1", "sel2": "tmem16k_5oc9_A and resn CA and resi 702", "color_hex": pr["coord_dash"]},
            {"name": "d_e500_ca702", "sel1": "tmem16k_5oc9_A and resi 500 and name OE1", "sel2": "tmem16k_5oc9_A and resn CA and resi 702", "color_hex": pr["coord_dash"]},
            {"name": "d_e529_ca702", "sel1": "tmem16k_5oc9_A and resi 529 and name OE2", "sel2": "tmem16k_5oc9_A and resn CA and resi 702", "color_hex": pr["coord_dash"]},
            {"name": "d_d533_ca702", "sel1": "tmem16k_5oc9_A and resi 533 and name OD2", "sel2": "tmem16k_5oc9_A and resn CA and resi 702", "color_hex": pr["coord_dash"]},
        ],
        "views": [
            {
                "id": "homodimer_overview",
                "out_png": (out_m / "tmem16k_homodimer_overview.png").as_posix(),
                "width_px": 1800,
                "height_px": 1350,
                "dpi": 600,
                "hide_sels": ["tmem16k_5oc9_A and resi 444+445+448+497+500+529+533 and not name CA", "d_*"],
                "show_overrides": [
                    {"representation": "cartoon", "selection": "tmem16k_5oc9_A and polymer"},
                    {"representation": "spheres", "selection": "(tmem16k_5oc9_A or tmem16k_5oc9_B) and resn CA"},
                ],
                "orient_sel": "tmem16k_5oc9_A or tmem16k_5oc9_B",
                "turn_x": 0,
                "turn_y": 14,
                "turn_z": 0,
                "focus_sel": "tmem16k_5oc9_A or tmem16k_5oc9_B or tmem16k_6r65_A",
                "zoom_buffer": -3.0,
                "probe_selections": {
                    "nterm": "tmem16k_5oc9_A and resi 14-204 and name CA",
                    "groove": "tmem16k_5oc9_A and resi 354-388+426-468 and name CA",
                    "pocket": "tmem16k_5oc9_A and resn CA and resi 701+702",
                    "chainB": "tmem16k_5oc9_B and polymer and name CA",
                },
            },
            {
                "id": "ca2_pocket_zoom",
                "out_png": (out_m / "tmem16k_ca2_pocket_zoom.png").as_posix(),
                "width_px": 1500,
                "height_px": 1350,
                "dpi": 600,
                "hide_sels": [
                    "tmem16k_5oc9_B",
                    "tmem16k_6r65_A",
                    f"tmem16k_5oc9_A and resi {scar_sel_res} and name CA",
                    "tmem16k_5oc9_A and not (resi 426-545 or (resn CA and resi 701+702))",
                ],
                "show_overrides": [
                    {"representation": "dashes", "selection": "d_*"},
                    {"representation": "cartoon", "selection": "tmem16k_5oc9_A and polymer and resi 426-545"},
                    {"representation": "sticks", "selection": "tmem16k_5oc9_A and resi 444+445+448+497+500+529+533 and (sidechain or name CA)"},
                    {"representation": "spheres", "selection": "tmem16k_5oc9_A and resn CA and resi 701+702"},
                ],
                "cartoon_transparency_overrides": [{"selection": "tmem16k_5oc9_A and polymer and resi 426-545", "transparency": 0.45}],
                "orient_sel": "tmem16k_5oc9_A and (resi 444+448+497+500+529+533 or (resn CA and resi 701+702))",
                "turn_x": 12,
                "turn_y": -18,
                "turn_z": 4,
                "focus_sel": "tmem16k_5oc9_A and (resi 444+445+448+497+500+529+533 or (resn CA and resi 701+702))",
                "zoom_buffer": 2.8,
                "probe_selections": {
                    "ca701": "tmem16k_5oc9_A and resn CA and resi 701",
                    "ca702": "tmem16k_5oc9_A and resn CA and resi 702",
                    "e448": "tmem16k_5oc9_A and resi 448 and name CD",
                    "d497": "tmem16k_5oc9_A and resi 497 and name CG",
                    "e500": "tmem16k_5oc9_A and resi 500 and name CD",
                    "e529": "tmem16k_5oc9_A and resi 529 and name CD",
                    "d533": "tmem16k_5oc9_A and resi 533 and name CG",
                },
            },
        ],
    }
    (out_m / "scene_spec.json").write_text(json.dumps(scene_spec, indent=2) + "\n", encoding="utf-8")

    struct_summary = {
        "pdb_structures": {"5OC9": "3.20 A X-ray homodimer (open groove)", "6R65": "3.50 A X-ray homodimer (open groove)"},
        "n_shared_chain_a_ca_atoms": len(shared_res),
        "kabsch_chain_a_rmsd_A": round(full_rmsd, 4),
        "scramblase_groove_tm3_tm6_rmsd_A": round(groove_rmsd, 4),
        "ca2_sensor_tm7_tm8_rmsd_A": round(ca_hlx_rmsd, 4),
        "pocket_coordination": coord_rows,
        "n_clinvar_scar10_missense_mapped": len(scar10_rows),
        "n_alphafold_q9nw15_residues": len(af_plddt),
        "alphafold_core_14_615_mean_plddt": round(float(np.mean([v for k, v in af_plddt.items() if 14 <= k <= 615])), 2) if af_plddt else "NA",
        "alphafold_cterm_625_660_mean_plddt": round(float(np.mean([v for k, v in af_plddt.items() if k >= 625])), 2) if af_plddt else "NA",
        "ano_family_acidic_pentad_conserved_members": sum(1 for r in msa_rows if int(r["acidic_pentad_conserved_of_5"]) == 5),
    }
    (out_m / "structure_5oc9_6r65_summary.json").write_text(json.dumps(struct_summary, indent=2) + "\n", encoding="utf-8")

    log_p = STUDY_DIR / "output/logs/08a_compute_tmem16k_5oc9_6r65_metrics.sessionInfo.txt"
    log_p.parent.mkdir(parents=True, exist_ok=True)
    log_p.write_text(
        f"Script: 08a_compute_tmem16k_5oc9_6r65_metrics.py\n"
        f"UTC: {dt.datetime.now(dt.timezone.utc).isoformat()}\n"
        f"Python: {sys.version.splitlines()[0]}\n"
        f"Platform: {platform.platform()}\n"
        f"Packages: numpy=={np.__version__}\n",
        encoding="utf-8",
    )
    print(
        f"STRUCT_08A_OK shared_CA={len(shared_res)} full_RMSD={full_rmsd:.3f}A groove_RMSD={groove_rmsd:.3f}A "
        f"SCAR10_missense={len(scar10_rows)} pentad_5of5={struct_summary['ano_family_acidic_pentad_conserved_members']}/10"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
