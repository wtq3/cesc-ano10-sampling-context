#!/usr/bin/env python3
"""Within-slide spatial permutation null envelope (B = 1000, seed = 20261129) for Visium stromal-border bins.

Listed in sim_scripts. Strictly descriptive within-slide envelope (zero cross-slide hypothesis testing).
"""
from __future__ import annotations

import csv
import datetime as dt
import os
import pathlib
import platform
import sys

sys.dont_write_bytecode = True
for _tv in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_tv] = "6"

import numpy as np

STUDY_DIR = pathlib.Path(__file__).resolve().parents[1]


def main() -> int:
    in_tsv = STUDY_DIR / "work/M5_scrna/visium_3389_spots_hex_and_ckdtree.tsv"
    with in_tsv.open("r", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))

    rng = np.random.default_rng(20261129)
    n_perm = 1000
    bin_order = ["0_to_100_um", "100_to_200_um", "gt_200_um"]
    slides = sorted({(r["slide_id"], r["histology_stage"]) for r in rows})

    out_rows: list[dict[str, object]] = []
    for slide_id, stage_lbl in slides:
        sub = [r for r in rows if r["slide_id"] == slide_id and r["distance_bin"] in bin_order]
        bins = np.array([r["distance_bin"] for r in sub], dtype=object)
        y_raw = np.array([float(r["ano10_raw_log1p_cp10k"]) for r in sub], dtype=np.float64)
        y_res = np.array([float(r["ano10_stromal_adj_residual"]) for r in sub], dtype=np.float64)

        perm_raw = {b: np.empty(n_perm, dtype=np.float64) for b in bin_order}
        perm_res = {b: np.empty(n_perm, dtype=np.float64) for b in bin_order}

        for b_i in range(n_perm):
            idx_p = rng.permutation(y_raw.size)
            yr_p = y_raw[idx_p]
            ys_p = y_res[idx_p]
            for b in bin_order:
                m = bins == b
                perm_raw[b][b_i] = float(np.mean(yr_p[m])) if np.any(m) else float("nan")
                perm_res[b][b_i] = float(np.mean(ys_p[m])) if np.any(m) else float("nan")

        for b in bin_order:
            m = bins == b
            n_b = int(np.sum(m))
            out_rows.append({
                "slide_id": slide_id,
                "histology_stage": stage_lbl,
                "distance_bin": b,
                "n_spots": n_b,
                "obs_raw_mean": round(float(np.mean(y_raw[m])), 6) if n_b > 0 else float("nan"),
                "perm_raw_q025": round(float(np.nanquantile(perm_raw[b], 0.025)), 6),
                "perm_raw_q975": round(float(np.nanquantile(perm_raw[b], 0.975)), 6),
                "obs_resid_mean": round(float(np.mean(y_res[m])), 6) if n_b > 0 else float("nan"),
                "perm_resid_q025": round(float(np.nanquantile(perm_res[b], 0.025)), 6),
                "perm_resid_q975": round(float(np.nanquantile(perm_res[b], 0.975)), 6),
            })

    out_tsv = STUDY_DIR / "work/M5_scrna/visium_border_permutation_envelope.tsv"
    with out_tsv.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(out_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(out_rows)

    log_p = STUDY_DIR / "output/logs/02b_visium_border_permutation.sessionInfo.txt"
    log_p.parent.mkdir(parents=True, exist_ok=True)
    log_p.write_text(
        f"Script: 02b_visium_border_permutation.py\n"
        f"UTC: {dt.datetime.now(dt.timezone.utc).isoformat()}\n"
        f"Python: {sys.version.splitlines()[0]}\n"
        f"Platform: {platform.platform()}\n"
        f"Packages: numpy=={np.__version__}\n",
        encoding="utf-8",
    )
    print(f"VISIUM_PERM_OK rows={len(out_rows)} B={n_perm}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
