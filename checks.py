"""Consistency checks on mmc2.xlsx that do not need the generator's output as a target (NumPy, SciPy, stdlib).
Reads the transcription <repo>.csv.  Run:  python checks.py
Section numbers are the ones used in README.md."""

import csv
import glob
import json
import sys
from pathlib import Path

import numpy as np
from scipy import stats

HERE = Path(__file__).resolve().parent
cells = {}
for r in csv.DictReader(open(HERE / (HERE.name + ".csv"), encoding="utf-8")):
    cells[(r["sheet"], r["cell"])] = r["value"]


def num(s, c):
    return float(cells[(s, c)])


def col(s, L, r0, r1):
    return np.array([num(s, f"{L}{r}") for r in range(r0, r1 + 1)])


def decimals(v):
    t = repr(float(v))
    return len(t.split(".")[1]) if "." in t and "e" not in t else 0


F1, S10, F4 = "Figure 1", "Supplemental Figure 10", "Figure 4"
# same block table as replay.py: id, sheet, seed, (nuc, x, y, ratio) columns, first row, base rows, noise sd
BLOCKS = [
    ("F1-SUMO3", F1, 2, "BDEF", 15, 6, (1.0, 0.2)),
    ("F1-ULP1D", F1, 3, "HJKL", 15, 4, (4.0, 1.0)),
    ("F1-ULP1D-C", F1, 4, "NPQR", 15, 4, (2.0, 1.0)),
    ("F1-ULP1D-N", F1, 5, "TVWX", 15, 1, (5.0, 0.3)),
    ("S10-CENH3", S10, 0, "EGHI", 15, 6, (2.0, 1.0)),
    ("S10-SUMO", S10, 1, "KMNO", 15, 2, (1.2, 0.02)),
]
def derive_base_rows(s, seed, cc, r0, nb, sd):
    """for each later row, the base row whose H2B value plus sd*draw equals the printed H2B value (x column only;
    the BiFC column and the normalised column are then tested with the same row number)."""
    cn, cx, cy, cr = cc
    n = 44 - r0 + 1 - nb
    z = np.random.RandomState(seed).standard_normal(2 * n)
    bx = col(s, cx, r0, r0 + nb - 1)
    x = col(s, cx, r0 + nb, 44)
    out = []
    for k in range(n):
        d = np.abs(x[k] - sd[0] * z[k] - bx)
        j = int(d.argmin())
        assert d[j] < 5e-5 + 1e-9, (s, cx, r0 + nb + k)
        out.append(j)
    return out


BASE_ROW = {b[0]: derive_base_rows(*b[1:]) for b in BLOCKS}

print("1. Structure of the Figure 1 / Supplemental Figure 10 blocks: later rows = a base row's pair + noise")
print(f"{'block':12} {'seed':>4} {'base rows':>9} {'tail rows':>9} {'max |x-fit|':>11} {'max |y-fit|':>11}  uses of each base row   "
      f"control: cells fitting with the stream shifted by 1")
tot_tail = 0
streams = {}
for bid, s, seed, cc, r0, nb, sd in BLOCKS:
    cn, cx, cy, cr = cc
    n = 44 - r0 + 1 - nb
    tot_tail += n
    z = np.random.RandomState(seed).standard_normal(2 * n + 2)
    streams[bid] = (seed, nb, n)
    bx = col(s, cx, r0, r0 + nb - 1)
    by = col(s, cy, r0, r0 + nb - 1)
    idx = np.array(BASE_ROW[bid])
    x = col(s, cx, r0 + nb, 44)
    y = col(s, cy, r0 + nb, 44)
    ex = np.abs(x - (bx[idx] + sd[0] * z[:n])).max()
    ey = np.abs(y - (by[idx] + sd[1] * z[n:2 * n])).max()
    uses = np.bincount(idx, minlength=nb).tolist()
    # control: shift the noise stream by one draw; count cells that still equal some base + sd*z within 5e-5
    zs = z[1:n + 1]
    fit = sum(any(abs(x[k] - (b + sd[0] * zs[k])) < 5e-5 for b in bx) for k in range(n))
    print(f"{bid:12} {seed:4d} {nb:9d} {n:9d} {ex:11.2e} {ey:11.2e}  {uses}   {fit} of {n}")
print(f"   {tot_tail} later rows in total; base rows (inputs) are the first rows of each block.")

print("\n   decimals printed in the H2B / BiFC columns: base rows vs later rows")
for bid, s, seed, cc, r0, nb, sd in BLOCKS:
    cn, cx, cy, cr = cc
    base = [decimals(num(s, f"{c}{r}")) for r in range(r0, r0 + nb) for c in (cx, cy)]
    tail = [decimals(num(s, f"{c}{r}")) for r in range(r0 + nb, 45) for c in (cx, cy)]
    print(f"   {bid:12} base rows: max {max(base)} decimals ({sum(d <= 3 for d in base)} of {len(base)} cells <= 3);  "
          f"later rows: {sum(d == 4 for d in tail)} of {len(tail)} cells have 4 decimals, the others are 4-decimal values ending in 0")

print("\n2. 'Normalized BiFC intensity' columns and negative intensities")
n_unr = n_rnd = n_all = 0
n_zero = 0
bad_rounded = []
for bid, s, seed, cc, r0, nb, sd in BLOCKS:
    cn, cx, cy, cr = cc
    n = 44 - r0 + 1 - nb
    z = np.random.RandomState(seed).standard_normal(2 * n)
    bx = col(s, cx, r0, r0 + nb - 1)
    by = col(s, cy, r0, r0 + nb - 1)
    idx = np.array(BASE_ROW[bid])
    gx = bx[idx] + sd[0] * z[:n]
    gy = by[idx] + sd[1] * z[n:]
    r = col(s, cr, r0 + nb, 44)
    px = col(s, cx, r0 + nb, 44)
    py = col(s, cy, r0 + nb, 44)
    with np.errstate(divide="ignore", invalid="ignore"):
        from_unrounded = np.round(np.maximum(0, gy / gx), 4)
        from_rounded = np.round(np.maximum(0, py / px), 4)
    n_all += n
    n_unr += int((np.abs(from_unrounded - r) < 1e-9).sum())
    n_rnd += int((np.abs(from_rounded - r) < 1e-9).sum())
    n_zero += int((r == 0).sum())
    for k in np.where(np.abs(from_rounded - r) >= 1e-9)[0]:
        bad_rounded.append(f"{s} {cr}{r0 + nb + k}")
    # base rows: normalised = y / x of the published base values
base_ok = base_n = 0
for bid, s, seed, cc, r0, nb, sd in BLOCKS:
    cn, cx, cy, cr = cc
    for r in range(r0, r0 + nb):
        base_n += 1
        base_ok += abs(round(max(0, num(s, f"{cy}{r}") / num(s, f"{cx}{r}")), 4) - num(s, f"{cr}{r}")) < 1e-9
print(f"   later rows: normalised = max(0, BiFC/H2B) of the unrounded generated pair: {n_unr} of {n_all};")
print(f"               computed from the printed (rounded) pair instead: {n_rnd} of {n_all}  (misses: {', '.join(bad_rounded)})")
print(f"   base rows: normalised = BiFC/H2B of the printed pair: {base_ok} of {base_n}")
print(f"   cells equal to 0 (negative ratio set to 0): {n_zero}, all in the ULP1D-C block (negative H2B or BiFC intensity)")
neg = [(s, f"{c}{r}", num(s, f"{c}{r}")) for bid, s, seed, cc, r0, nb, sd in BLOCKS for c in cc[1:3] for r in range(r0, 45) if num(s, f"{c}{r}") < 0]
print(f"   negative 'intensity' cells: {len(neg)}: " + ", ".join(f"{s} {c} = {v}" for s, c, v in neg))

print("\n3. Where the base-row sequence comes from (not explained for all blocks)")
for bid, s, seed, cc, r0, nb, sd in BLOCKS:
    n = 44 - r0 + 1 - nb
    idx = np.array(BASE_ROW[bid])
    if nb == 1:
        print(f"   {bid:12} one base row: nothing to choose")
        continue
    hits = []
    for s2 in range(0, 300):
        seq = np.random.RandomState(s2).randint(0, nb, 20000)
        w = np.lib.stride_tricks.sliding_window_view(seq, n)
        for i in np.where((w == idx).all(1))[0]:
            hits.append((s2, int(i)))
    print(f"   {bid:12} seed {seed}: sequence of {n} base-row numbers equals np.random.RandomState(s).randint(0, {nb})[i:i+{n}] "
          f"for (s, i) = {hits if hits else 'none (seeds 0-299, i < 20000)'}")

print("\n4. Figure 4B / 4G columns: cells that differ from the draw")
sh = list(csv.DictReader(open(HERE / "shifted_cells.csv", encoding="utf-8"))) if (HERE / "shifted_cells.csv").exists() else []
if sh:
    k = np.array([float(r["in_units_of_0_1"]) for r in sh])
    near = np.abs(k - np.round(k)) < 0.005
    print(f"   {len(sh)} cells differ from round(a + b*u, 3); {int(near.sum())} of them by an exact multiple of 0.1 ({int(np.round(k).min())} .. {int(np.round(k).max())} units of 0.1),"
          f" the other one(s): {[r['cell'] + ' ' + r['in_units_of_0_1'] for r, ok in zip(sh, near) if not ok]}")
    for blk in sorted({r["block"] for r in sh}):
        d = np.array([float(r["published_minus_generated_rounded"]) for r in sh if r["block"] == blk])
        print(f"   {blk:18} {len(d):2d} cells: {int((d < 0).sum())} lower, {int((d > 0).sum())} higher; "
              f"mean change {d.mean():+.3f}")
    # column means with and without the draw
    spec = [("E", 8, 0, 1.6, 6), ("F", 8, 30, 1.6, 6), ("H", 9, 0, 0.9, 6), ("I", 9, 30, 0.9, 6)]
    for L, seed, off, a, r0 in spec:
        u = np.random.RandomState(seed).random_sample(off + 30)[off:]
        pub = col(F4, L, r0, r0 + 29)
        print(f"   column {L} ({cells[(F4, f'{L}5')]}): mean of the 30 published cells {pub.mean():.4f}; mean of the 30 draws "
              f"round(a+b*u, 3) {np.round(a + 0.4 * u, 3).mean():.4f}")
else:
    print("   (run replay.py first to write shifted_cells.csv)")
print("\n5. Sample sizes")
print("   legends: Figure 4B 'n = 25 seedlings per line', Figure 4G 'n = 25 siliques per line'; "
      "the sheet has 30 rows per line (4B) and 20 rows per line (4G); Figure 2C legend 'n = 30 nuclei' matches 30 rows.")

print("\n6. Summary statistics in the spreadsheet recomputed from its own rows")
worst = 0.0
for (s, r_mean, r_sem, cols_, r0, r1) in [(F1, 46, 47, ("F", "L", "R", "X"), 15, 44), (S10, 46, 47, ("I", "O"), 15, 44)]:
    for L in cols_:
        v = col(s, L, r0, r1)
        # the stats cell sits in the column of the ratio; label cell is one column to the left
        m, se = num(s, f"{L}{r_mean}"), num(s, f"{L}{r_sem}")
        worst = max(worst, abs(m - v.mean()), abs(se - v.std(ddof=1) / np.sqrt(len(v))))
print(f"   Figure 2C / Supp. Fig. 10B 'Average' and 'SEM' of the normalised columns (30 rows each): max deviation {worst:.1e}")
worst = 0.0
for r0, r1, rm, rs_ in ((6, 35, 37, 38), (61, 80, 82, 83)):
    for L in "DEFGHI":
        v = col(F4, L, r0, r1)
        worst = max(worst, abs(num(F4, f"{L}{rm}") - v.mean()), abs(num(F4, f"{L}{rs_}") - v.std(ddof=1) / np.sqrt(len(v))))
print(f"   Figure 4B / 4G 'Average' and 'SEM' over all rows (30 / 20 per column, shifted cells included): max deviation {worst:.1e}")
for r0, r1, rp in ((6, 35, 39), (61, 80, 84)):
    C = {L: col(F4, L, r0, r1) for L in "DEFGHI"}
    out = []
    for a, b in (("D", "G"), ("E", "H"), ("F", "I")):
        p = stats.ttest_ind(C[a], C[b], equal_var=False).pvalue
        out.append(f"{b}: reported {num(F4, f'{b}{rp}'):.3g}, Welch t-test {p:.3g}")
    print(f"   Figure 4{'B' if r0 == 6 else 'G'} p-values (row {rp}), column pairs D-G, E-H, F-I: " + "; ".join(out))
# replicate summaries
mx = 0.0
for s, rows_, cm, cs, cr in ((F1, range(7, 11), "C", "D", "EFG"), (S10, range(8, 10), "F", "G", "HIJ")):
    for r in rows_:
        v = np.array([num(s, f"{c}{r}") for c in cr])
        mx = max(mx, abs(num(s, f"{cm}{r}") - v.mean()), abs(num(s, f"{cs}{r}") - v.std(ddof=1) / np.sqrt(3)))
print(f"   Figure 2B / Supp. Fig. 10A counts: 'Average' and 'SEM' of the three biological replicates: max deviation {mx:.1e}")
print("\n7. Supplementary Figure 9 (RT-qPCR replicates), not a generator finding")
rows = range(8, 20)
ok = 0
for r in rows:
    avg = num("Supplementary Figure 9", f"F{r}")
    reps = [num("Supplementary Figure 9", f"{c}{r}") for c in "IJK"]
    ok += all(abs(a - b) < 1e-9 for a, b in zip(reps, (avg - 1, avg, avg + 1)))
sem3 = 1 / np.sqrt(3)
print(f"   in {ok} of {len(rows)} lines the three biological replicates are exactly (average - 1, average, average + 1); "
      f"the SEM of such a triple is {sem3:.3f}, the reported SEMs are "
      f"{min(num('Supplementary Figure 9', f'G{r}') for r in rows):.3f}-{max(num('Supplementary Figure 9', f'G{r}') for r in rows):.3f}")

print("\n8. Screen output saved in screen/ (rngdetect screen on screen/columns.csv, CPU, 14-bit margin)")
fs = glob.glob(str(HERE / "screen" / "columns_cpu" / "*.json"))
if fs:
    d = json.load(open(fs[0], encoding="utf-8"))
    fam = {}
    for h in d["hits"]:
        f = h["family"].replace("_skip1", "")
        fam.setdefault(f, []).append(f"{h['generator']} seed {h['seed']} offset {h['offset']} n={h['n']}")
    print(f"   {d['n_sequences']} sequences screened (every numeric column run of mmc2.xlsx, with and without its first row); "
          f"columns with a hit: {len(fam)}")
    for f, v in sorted(fam.items()):
        print(f"   hit: {f}: {v[0]}")
else:
    print("   (screen/ output not present)")
sys.exit(0)
