#!/usr/bin/env python3
"""
Compile Online Resource 2 (10142_ESM2.xlsx) directly from the 24 bundled TSV tables in ./output/tables/.
"""
from __future__ import annotations

import csv
from pathlib import Path
import openpyxl
from openpyxl.styles import Alignment, Font, PatternFill

REPO_ROOT = Path(__file__).resolve().parent.parent
TBL_DIR = REPO_ROOT / "output" / "tables"
OUT_XLSX = REPO_ROOT / "output" / "Online_Resource_2_10142_ESM2.xlsx"


def main() -> None:
    wb = openpyxl.Workbook()
    ws0 = wb.active
    ws0.title = "Online_Resource_2_Index"
    ws0.append(["Functional & Integrative Genomics — Online Resource 2 (Supplementary Tables S1–S7)"])
    ws0.append(["Article Title", "Tissue sampling and the cellular context of ANO10 expression in cervical squamous cell carcinoma"])
    ws0.append(["Authors", "Tianqiang Wu, Xinyu Han, Xinxin Hu, and Yun Sun"])
    ws0.append(["Repository", "https://github.com/wtq3/cesc-ano10-sampling-context"])
    ws0.cell(row=1, column=1).font = Font(name="Arial", size=11, bold=True)

    sheet_order = sorted(
        [p for p in TBL_DIR.glob("Table_S*.tsv")],
        key=lambda p: p.stem,
    )
    hdr_fill = PatternFill("solid", fgColor="2F4858")
    hdr_font = Font(name="Arial", size=10, bold=True, color="FFFFFF")
    reg_font = Font(name="Arial", size=9.5)

    for tsv_p in sheet_order:
        ws = wb.create_sheet(tsv_p.stem[:31])
        with tsv_p.open("r", encoding="utf-8", newline="") as f:
            rows = list(csv.reader(f, delimiter="\t"))
        for r_i, row in enumerate(rows, start=1):
            ws.append(row)
            for c_i in range(1, len(row) + 1):
                cell = ws.cell(row=r_i, column=c_i)
                if r_i == 1:
                    cell.font = hdr_font
                    cell.fill = hdr_fill
                    cell.alignment = Alignment(horizontal="center", vertical="center")
                else:
                    cell.font = reg_font
        ws.freeze_panes = "A2"

    OUT_XLSX.parent.mkdir(parents=True, exist_ok=True)
    wb.save(OUT_XLSX)
    print(f"Built {OUT_XLSX} ({len(wb.sheetnames)} worksheets)")


if __name__ == "__main__":
    main()
