#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Clean-Room Minimal Reproducible Public Example (cesc-ano10-sampling-context):
Computes pre-registered pure-LCM GSE63514 H1 ordinal progression slope (n = 76),
H2 invasive transition contrast (20 SCC minus 40 CIN3), and pure-LCM SCC vs Normal
standardized Cohen's d directly from exported public GSE63514 specimen intensities.
"""
from __future__ import annotations

import csv
import json
import math
from pathlib import Path


def mean(xs: list[float]) -> float:
    return sum(xs) / float(len(xs))


def sample_var(xs: list[float]) -> float:
    m = mean(xs)
    return sum((x - m) ** 2 for x in xs) / float(len(xs) - 1)


def main() -> int:
    root = Path(__file__).resolve().parent.parent
    in_tsv = root / "work" / "M1_M2_lcm" / "gse63514_per_specimen_ano10.tsv"
    rows = list(csv.DictReader(in_tsv.read_text(encoding="utf-8").splitlines(), delimiter="\t"))

    by_stratum: dict[str, list[float]] = {}
    for r in rows:
        by_stratum.setdefault(r["stratum"], []).append(float(r["ano10_log2_expr"]))

    # 1. H1: Ordinal OLS slope across 76 pure-LCM pre-invasive lesions (14 CIN1, 22 CIN2, 40 CIN3)
    cin1 = by_stratum["CIN1_LCM"]
    cin2 = by_stratum["CIN2_LCM"]
    cin3 = by_stratum["CIN3_LCM"]
    xs_h1 = [1.0] * len(cin1) + [2.0] * len(cin2) + [3.0] * len(cin3)
    ys_h1 = cin1 + cin2 + cin3
    mx, my = mean(xs_h1), mean(ys_h1)
    sxx = sum((x - mx) ** 2 for x in xs_h1)
    sxy = sum((x - mx) * (y - my) for x, y in zip(xs_h1, ys_h1))
    beta_h1 = sxy / sxx
    alpha_h1 = my - beta_h1 * mx
    rss_h1 = sum((y - (alpha_h1 + beta_h1 * x)) ** 2 for x, y in zip(xs_h1, ys_h1))
    df_h1 = len(xs_h1) - 2
    se_h1 = math.sqrt((rss_h1 / float(df_h1)) / sxx)
    t_h1 = beta_h1 / se_h1

    # 2. H2: Pure-LCM SCC (n = 20) minus Pure-LCM CIN3 (n = 40) log2FC
    scc_lcm = by_stratum["SCC_LCM"]
    norm_lcm = by_stratum["Normal_LCM"]
    ws_scc = by_stratum["SCC_WholeSection"]
    log2fc_h2 = mean(scc_lcm) - mean(cin3)

    # 3. Pure-LCM SCC (n = 20) vs Normal (n = 24) pooled-SD Cohen's d
    n1, n0 = len(scc_lcm), len(norm_lcm)
    s_pool = math.sqrt(((n1 - 1) * sample_var(scc_lcm) + (n0 - 1) * sample_var(norm_lcm)) / float(n1 + n0 - 2))
    tau_unadj = mean(scc_lcm) - mean(norm_lcm)
    d_unadj = tau_unadj / s_pool

    # 4. Dissection sensitivity: WholeSection SCC (n = 8) minus Pure-LCM SCC (n = 20)
    nw, nl = len(ws_scc), len(scc_lcm)
    sp_ws = math.sqrt(((nw - 1) * sample_var(ws_scc) + (nl - 1) * sample_var(scc_lcm)) / float(nw + nl - 2))
    d_ws_minus_lcm = (mean(ws_scc) - mean(scc_lcm)) / sp_ws

    out_payload = {
        "cohort": "GSE63514",
        "n_pure_lcm_total": len(norm_lcm) + len(cin1) + len(cin2) + len(cin3) + len(scc_lcm),
        "n_h1_cin": len(xs_h1),
        "h1_ordinal_beta": round(beta_h1, 8),
        "h1_t_stat": round(t_h1, 8),
        "h2_scc20_minus_cin340_log2fc": round(log2fc_h2, 8),
        "lcm20_vs_norm24_cohen_d_unadj": round(d_unadj, 8),
        "ws8_minus_lcm20_cohen_d": round(d_ws_minus_lcm, 8),
    }
    out_p = root / "public_repro" / "minimal_example_output.json"
    out_p.parent.mkdir(parents=True, exist_ok=True)
    out_p.write_text(json.dumps(out_payload, indent=2) + "\n", encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
