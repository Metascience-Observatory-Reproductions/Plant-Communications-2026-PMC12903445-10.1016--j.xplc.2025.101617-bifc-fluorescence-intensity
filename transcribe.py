"""Transcribe every non-empty cell of sources/mmc2.xlsx (the article's supplementary spreadsheet,
fetched from the publisher's open-access supplement) into the long CSV that replay.py and checks.py read.

Usage: python transcribe.py [sources/mmc2.xlsx] [out.csv]     (needs openpyxl; the CSV is committed, the xlsx is not)
Columns: sheet, cell, row, col, value.  Numbers are written with repr(), text as it is.
"""
import csv
import sys
from pathlib import Path

import openpyxl

HERE = Path(__file__).resolve().parent
src = Path(sys.argv[1]) if len(sys.argv) > 1 else HERE / "sources" / "mmc2.xlsx"
out = Path(sys.argv[2]) if len(sys.argv) > 2 else HERE / (HERE.name + ".csv")
wb = openpyxl.load_workbook(src, data_only=True)
n = 0
with open(out, "w", newline="", encoding="utf-8") as f:
    w = csv.writer(f)
    w.writerow(["sheet", "cell", "row", "col", "value"])
    for ws in wb:
        for row in ws.iter_rows():
            for c in row:
                if c.value is None:
                    continue
                v = c.value
                if isinstance(v, bool):
                    v = int(v)
                w.writerow([ws.title, c.coordinate, c.row, c.column_letter, repr(v) if isinstance(v, (int, float)) else str(v).strip()])
                n += 1
print(n, "cells written to", out)
