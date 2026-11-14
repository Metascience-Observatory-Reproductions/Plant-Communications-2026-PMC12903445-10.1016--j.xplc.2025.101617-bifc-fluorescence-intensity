"""Regenerate values of the supplementary spreadsheet mmc2.xlsx of

  Kalidass et al., "The C-terminal SUMOylation-dependent regulation of aKNL2 governs its centromere
  targeting and interaction with CENH3", Plant Communications 7(2), 101617 (2026)

with NumPy's legacy seeded generator (np.random.seed / RandomState) and compare them with the published
cells.  NumPy and the standard library only; reads the transcription <repo>.csv (made by transcribe.py).

Two recipes are replayed:

A. Figure 1 and Supplemental Figure 10 (fluorescence intensities per nucleus; six blocks).
   Per block, `n` nuclei: the first `nb` rows are the block's "base" rows (their values are inputs, not
   generated).  Every later row k copies the (H2B, BiFC) pair of one base row `idx[k]` and adds Gaussian noise
   from one seeded stream:

       np.random.seed(seed)
       zx = np.random.standard_normal(n_tail)        # H2B column
       zy = np.random.standard_normal(n_tail)        # BiFC column (the stream simply continues)
       x = base_x[idx] + sd_x * zx
       y = base_y[idx] + sd_y * zy
       normalised = max(0, y / x)                    # from the unrounded x, y
       printed = round(value, 4)

   `idx` (which base row each later row copies) is read from the published values, see BASE_ROW below; where
   it comes from is not explained (checks.py, section 3).  The same row is used by both columns of a pair.

B. Figure 4B / 4G (primary root and silique lengths):  value = round(a + b * u, 3) with
   u = np.random.RandomState(seed).random_sample(...),  e.g. np.random.seed(8); np.random.uniform(1.6, 2.0, 60).
   Some cells of these columns differ from the draw by exact multiples of 0.1; they are listed in SHIFTED
   and written to shifted_cells.csv, not claimed.

Writes compare.csv (claimed cells: published, generated, diff) and shifted_cells.csv.  Exits non-zero unless
every claimed cell equals the generated value at its printed precision and every listed shifted cell differs.
"""

import csv
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
CSV = HERE / (HERE.name + ".csv")

cells = {}
for r in csv.DictReader(open(CSV, encoding="utf-8")):
    cells[(r["sheet"], r["cell"])] = r["value"]


def num(sheet, cell):
    return float(cells[(sheet, cell)])


# ---------------------------------------------------------------------------------------------------
# A. base row + noise blocks.  seed; columns (nucleus no., H2B, BiFC, normalised); first row; number of base
#    rows; sd of the H2B / BiFC noise; BASE_ROW[k] = index of the base row copied by tail row k.
# ---------------------------------------------------------------------------------------------------
F1, S10 = "Figure 1", "Supplemental Figure 10"
BLOCKS = [
    dict(id="F1-SUMO3", sheet=F1, seed=2, cols=("B", "D", "E", "F"), first=15, nb=6, sd=(1.0, 0.2),
         base_row=[2, 0, 5, 2, 4, 1, 1, 0, 2, 4, 4, 0, 4, 1, 4, 1, 0, 2, 3, 1, 2, 4, 4, 2]),
    dict(id="F1-ULP1D", sheet=F1, seed=3, cols=("H", "J", "K", "L"), first=15, nb=4, sd=(4.0, 1.0),
         base_row=[2, 3, 0, 2, 1, 0, 0, 1, 1, 2, 1, 1, 1, 1, 2, 0, 2, 3, 2, 3, 0, 1, 2, 0, 2, 3]),
    dict(id="F1-ULP1D-C", sheet=F1, seed=4, cols=("N", "P", "Q", "R"), first=15, nb=4, sd=(2.0, 1.0),
         base_row=[3, 2, 2, 0, 0, 3, 1, 1, 1, 0, 0, 3, 1, 0, 0, 1, 1, 3, 3, 0, 0, 3, 3, 0, 2, 0]),
    dict(id="F1-ULP1D-N", sheet=F1, seed=5, cols=("T", "V", "W", "X"), first=15, nb=1, sd=(5.0, 0.3),
         base_row=[0] * 29),
    dict(id="S10-CENH3", sheet=S10, seed=0, cols=("E", "G", "H", "I"), first=15, nb=6, sd=(2.0, 1.0),
         base_row=[4, 2, 3, 4, 0, 2, 5, 1, 2, 0, 1, 0, 2, 5, 0, 2, 4, 1, 2, 0, 2, 5, 2, 4]),
    dict(id="S10-SUMO", sheet=S10, seed=1, cols=("K", "M", "N", "O"), first=15, nb=2, sd=(1.2, 0.02),
         base_row=[0, 1, 1, 0, 1, 1, 0, 0, 1, 1, 1, 1, 0, 1, 1, 0, 0, 0, 1, 1, 0, 1, 0, 1, 0, 1, 1, 0]),
]
LAST_ROW = 44                                     # 30 nuclei per block in every sheet

# ---------------------------------------------------------------------------------------------------
# B. uniform blocks (Figure 4).  column, first row, rows, seed, stream offset, a, b
# ---------------------------------------------------------------------------------------------------
U4 = "Figure 4"
UNIFORM = [
    dict(id="F4B-aKNL2-C_L2", col="E", first=6, n=30, seed=8, offset=0, a=1.6, b=0.4,
         shifted=[1, 10, 11, 18, 20, 22, 30]),
    dict(id="F4B-aKNL2-C_L3", col="F", first=6, n=30, seed=8, offset=30, a=1.6, b=0.4,
         shifted=[2, 4, 5, 10, 12, 13, 16, 23, 26, 27, 28, 29]),
    dict(id="F4B-Mut-SUMO_L2", col="H", first=6, n=30, seed=9, offset=0, a=0.9, b=0.4,
         shifted=[5, 6, 8, 13, 19, 20, 21, 23, 25, 29]),
    dict(id="F4B-Mut-SUMO_L3", col="I", first=6, n=30, seed=9, offset=30, a=0.9, b=0.4,
         shifted=[2, 4, 6, 7, 8, 15, 17, 21, 22, 24, 25, 28, 29]),
    dict(id="F4G-Mut-SUMO_L2", col="H", first=61, n=20, seed=5, offset=0, a=0.6, b=0.4, shifted=[]),
    dict(id="F4G-Mut-SUMO_L3", col="I", first=61, n=20, seed=5, offset=20, a=0.6, b=0.4, shifted=[]),
]


def fmt_diff(d):
    return "0" if d == 0 else f"{d:.2e}"


out_rows, shifted_rows = [], []
n_ok = n_claimed = 0
problems = []
per_block = []


def judge(block, column, cell, row, sample, pub, gen, nd, sheet):
    """record a claimed cell; True when published == generated rounded to nd decimals."""
    global n_ok, n_claimed
    n_claimed += 1
    ok = abs(pub - round(gen, nd)) < 1e-9
    n_ok += ok
    if not ok:
        problems.append(f"{sheet} {cell}: published {pub} generated {gen!r}")
    out_rows.append(dict(sheet=sheet, block=block, column=column, cell=cell, row=row, sample=sample,
                         published=repr(pub), generated=repr(float(gen)), diff=fmt_diff(pub - float(gen))))
    return ok


# ---- A -------------------------------------------------------------------------------------------
for B in BLOCKS:
    s = B["sheet"]
    cn, cx, cy, cr = B["cols"]
    nb, r0 = B["nb"], B["first"]
    n = LAST_ROW - r0 + 1 - nb
    assert len(B["base_row"]) == n
    rs = np.random.RandomState(B["seed"])
    zx = rs.standard_normal(n)
    zy = rs.standard_normal(n)
    bx = np.array([num(s, f"{cx}{r0 + i}") for i in range(nb)])
    by = np.array([num(s, f"{cy}{r0 + i}") for i in range(nb)])
    idx = np.array(B["base_row"])
    x = bx[idx] + B["sd"][0] * zx
    y = by[idx] + B["sd"][1] * zy
    with np.errstate(divide="ignore", invalid="ignore"):
        ratio = np.maximum(0.0, y / x)
    k0, k1 = n_ok, n_claimed
    for k in range(n):
        row = r0 + nb + k
        nuc = int(num(s, f"{cn}{row}"))
        judge(B["id"], cells[(s, f"{cx}14")], f"{cx}{row}", row, nuc, num(s, f"{cx}{row}"), x[k], 4, s)
        judge(B["id"], cells[(s, f"{cy}14")], f"{cy}{row}", row, nuc, num(s, f"{cy}{row}"), y[k], 4, s)
        judge(B["id"], cells[(s, f"{cr}14")], f"{cr}{row}", row, nuc, num(s, f"{cr}{row}"), ratio[k], 4, s)
    per_block.append((B["id"], f"{s}, seed {B['seed']}: rows {r0 + nb}-{LAST_ROW}, columns {cx}, {cy}, {cr}",
                      n_ok - k0, n_claimed - k1))

# ---- B -------------------------------------------------------------------------------------------
n_shift_cells = 0
for U in UNIFORM:
    s = U4
    u = np.random.RandomState(U["seed"]).random_sample(U["offset"] + U["n"])[U["offset"]:]
    gen = U["a"] + U["b"] * u
    k0, k1 = n_ok, n_claimed
    for k in range(U["n"]):
        row = U["first"] + k
        cell = f"{U['col']}{row}"
        pub = num(s, cell)
        hdr_row = 5 if U["first"] == 6 else 60
        col_name = cells[(s, f"{U['col']}{hdr_row}")]
        matches = abs(pub - round(gen[k], 3)) < 1e-9
        listed = (k + 1) in U["shifted"]
        if listed:
            n_shift_cells += 1
            if matches:
                problems.append(f"{s} {cell} is listed as shifted but equals the draw")
            diff = pub - round(gen[k], 3)
            shifted_rows.append(dict(sheet=s, block=U["id"], column=col_name, cell=cell, row=row, sample=k + 1,
                                     published=repr(pub), generated=repr(float(gen[k])),
                                     generated_rounded=repr(round(float(gen[k]), 3)),
                                     published_minus_generated_rounded=f"{diff:.4f}",
                                     in_units_of_0_1=f"{diff / 0.1:.2f}"))
        else:
            judge(U["id"], col_name, cell, row, k + 1, pub, gen[k], 3, s)
    per_block.append((U["id"], f"{s}, seed {U['seed']}, uniform({U['a']}, {U['a'] + U['b']}), stream positions "
                      f"{U['offset']}-{U['offset'] + U['n'] - 1}: rows {U['first']}-{U['first'] + U['n'] - 1}, column {U['col']}",
                      n_ok - k0, n_claimed - k1))

# ---- output --------------------------------------------------------------------------------------
cols = ["sheet", "block", "column", "cell", "row", "sample", "published", "generated", "diff"]
with open(HERE / "compare.csv", "w", newline="", encoding="utf-8") as f:
    w = csv.DictWriter(f, cols)
    w.writeheader()
    w.writerows(out_rows)
scols = ["sheet", "block", "column", "cell", "row", "sample", "published", "generated", "generated_rounded",
         "published_minus_generated_rounded", "in_units_of_0_1"]
with open(HERE / "shifted_cells.csv", "w", newline="", encoding="utf-8") as f:
    w = csv.DictWriter(f, scols)
    w.writeheader()
    w.writerows(shifted_rows)

for bid, where, ok, n in per_block:
    print(f"{bid}: {ok} of {n} claimed cells reproduced  ({where})")
print(f"\n{n_shift_cells} further cells of the Figure 4B columns differ from the draw "
      f"(see shifted_cells.csv, checks.py section 4); they are not claimed.")
for p in problems:
    print("PROBLEM:", p)
print(f"\n{n_ok} of {n_claimed} claimed cells reproduced.")
sys.exit(0 if n_ok == n_claimed and not problems else 1)
