"""Build screen/columns.csv: every contiguous numeric run (>= 8 values) of mmc2.xlsx as one column,
plus a copy of each run without its first row (the first row of several runs is a block mean)."""
import csv, sys
from pathlib import Path
import openpyxl
src = Path(sys.argv[1]); out = Path(sys.argv[2])
wb = openpyxl.load_workbook(src, data_only=True)
cols = {}
for ws in wb:
    for col in ws.iter_cols():
        run = []
        def flush():
            if len(run) >= 8:
                tag = f"{ws.title}!{col[0].column_letter}{run[0][0]}-{run[-1][0]}"
                cols[tag] = [v for _, v in run]
                if len(run) >= 9:
                    cols[tag + "_skip1"] = [v for _, v in run[1:]]
        for c in col:
            v = c.value
            if isinstance(v, (int, float)) and not isinstance(v, bool):
                if run and c.row != run[-1][0] + 1:
                    flush(); run.clear()
                run.append((c.row, v))
            else:
                flush(); run.clear()
        flush()
n = max(len(v) for v in cols.values())
with open(out, "w", newline="", encoding="utf-8") as f:
    w = csv.writer(f); w.writerow(list(cols))
    for i in range(n):
        w.writerow([v[i] if i < len(v) else "" for v in cols.values()])
print(len(cols), "columns,", n, "rows")
