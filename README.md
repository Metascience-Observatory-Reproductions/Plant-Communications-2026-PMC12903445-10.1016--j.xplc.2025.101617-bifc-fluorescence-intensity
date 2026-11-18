# Reproducing data in "The C-terminal SUMOylation-dependent regulation of αKNL2 governs its centromere targeting and interaction with CENH3" with a random number generator

## Summary

- 589 cells of the supplementary spreadsheet `mmc2.xlsx` equal the output of NumPy's legacy seeded generator at the printed precision: per-nucleus fluorescence intensities (sheets "Figure 1" and "Supplemental Figure 10", six blocks of 30 nuclei) and root and silique lengths (sheet "Figure 4", six columns). The screen flagged 85 of them in 3 columns; the rest were found by extending the search.
- Recipe: in each fluorescence block the first 1–6 rows are inputs; every later row copies one of them (its H2B and BiFC value) and adds `np.random.normal(0, sd)` noise from a seeded stream (seeds 0–5); the normalised column is BiFC / H2B. In Figure 4 the cells are `uniform(a, b)` draws (seeds 8, 9, 5); 42 more cells in four columns differ from the draws, 41 of them by exact multiples of 0.1.
- The paper presents the values as measured ("quantified using ImageJ software") and does not say they were simulated.
- With the stream shifted by one draw, 0 of the 157 later rows fit; four "intensities" are negative; the Figure 4 legends give n = 25 per line, the sheet has 30 (4B) or 20 (4G) rows per line.

## Paper

Manikandan Kalidass, Jitka Vaculíková, Jothipriya Ramakrishnan Chandra, Barbora Králová, Venkata Ganesh Jarubula, Sevim D. Kara Öztürk, Dmitri Demidov, Veit Schubert, David Potesil, Jan J. Palecek, Inna Lermontova. "The C-terminal SUMOylation-dependent regulation of αKNL2 governs its centromere targeting and interaction with CENH3". *Plant Communications* 7(2): 101617 (2026; published online 19 November 2025). DOI: [10.1016/j.xplc.2025.101617](https://doi.org/10.1016/j.xplc.2025.101617). Europe PMC: [PMC12903445](https://europepmc.org/article/PMC/PMC12903445).

## Important

Findings discussed in this README file are presented for informational purposes only. Nothing shown or expressed is intended to be an accusation of misconduct against any party, nor should be used in place of an independent investigation by responsible authorities. We believe the material included here is accurate; however, this material has not been independently verified, audited, or tested. We cannot and do not guarantee that it is error-free. Everything here is based on publicly available information, which may be incomplete or in error. Additional information, such as raw data or clarification by the authors, could affect the information presented and any concerns expressed. So far as we know, none of the authors involved in the production of this material have any financial conflicts of interest with the research or researchers discussed.

## Dataset

`mmc2.xlsx` is the article's "Supplemental Data Set 1. Summary of statistical analysis" (seven sheets). Sheet "Figure 1" holds the per-nucleus data of Figure 2C, "Supplemental Figure 10" those of Supplemental Figure 10B, "Figure 4" those of Figures 4B and 4G. Figure 2 legend (Results): "Fluorescence intensity was normalized using H2B signals (n = 30 nuclei per sample)." Methods, "Quantification and statistical analysis": "Primary root lengths, silique lengths, and BiFC fluorescence intensity were quantified using ImageJ software." and "All statistical outputs are provided in Supplemental Data Set 1." The only data-availability statement concerns mass-spectrometry data. The article text has no mention of simulated, random or synthetic values.

## Finding

```python
import numpy as np
# Figure 1, block "αKNL2-C + SUMO3" (columns B-F, rows 15-44): rows 15-20 are inputs, rows 21-44 are generated
np.random.seed(2)
x = h2b[base_row]  + np.random.normal(0, 1.0, 24)     # 'Mean intensity H2B'
y = bifc[base_row] + np.random.normal(0, 0.2, 24)     # 'αKNL2-C + SUMO3' (the stream simply continues)
normalized = np.maximum(0, y / x)                     # 'Normalized BiFC intensity', then round(., 4)
# Figure 4B, column "αKNL2-C_L2" / "αKNL2-C_L3":  np.random.seed(8); round(np.random.uniform(1.6, 2.0, 60), 3), 30 per column
```

| block (sheet, columns) | seed | base rows | noise sd (H2B / BiFC) | generated rows | cells |
|---|---|---|---|---|---|
| Figure 1, B–F "αKNL2-C + SUMO3" | 2 | 15–20 | 1.0 / 0.2 | 21–44 | 72 |
| Figure 1, H–L "αKNL2-C + ULP1D" | 3 | 15–18 | 4.0 / 1.0 | 19–44 | 78 |
| Figure 1, N–R "αKNL2-C + ULP1D-C" | 4 | 15–18 | 2.0 / 1.0 | 19–44 | 78 |
| Figure 1, T–X "αKNL2-C + ULP1D-N" | 5 | 15 | 5.0 / 0.3 | 16–44 | 87 |
| Supplemental Figure 10, E–I "αKNL2-C + CENH3" | 0 | 15–20 | 2.0 / 1.0 | 21–44 | 72 |
| Supplemental Figure 10, K–O "SUMO-αKNL2-C + CENH3" | 1 | 15–16 | 1.2 / 0.02 | 17–44 | 84 |
| Figure 4B, E, F (αKNL2-C_L2, _L3) | 8 | – | uniform(1.6, 2.0), positions 0–29, 30–59 | 6–35 | 23 + 18 |
| Figure 4B, H, I (Mut-SUMO_L2, _L3) | 9 | – | uniform(0.9, 1.3), positions 0–29, 30–59 | 6–35 | 20 + 17 |
| Figure 4G, H, I (Mut-SUMO_L2, _L3) | 5 | – | uniform(0.6, 1.0), positions 0–19, 20–39 | 61–80 | 20 + 20 |

- **Fluorescence blocks.** With one base row it is a mean (63.378 and 1.098 in T–X; 0.408 in N), so the draws are `normal(63.378, 5)`, `normal(1.098, 0.3)`, `normal(0.408, 0.02)`. Otherwise each later row copies the pair of one base row; both columns use the same row. Cells per block: H2B, BiFC, normalised.
- **Which base row** a later row copies is read from the published values (`BASE_ROW` in `replay.py`); its source is not explained (Supporting observation 3).
- **Derived column.** "Normalized BiFC intensity" is `max(0, BiFC / H2B)` from the *unrounded* generated pair (157 of 157 rows; from the printed pair 155 of 157). Negative ratios print as 0.
- **Figure 4.** Draws are rounded to 3 decimals; cells that differ from the draw are in `shifted_cells.csv` and not claimed.
- The kit's blocks (V, W, N) are included; N41, left out of the kit's fit, also reproduces (0.3851 vs 0.38515).

Run `python replay.py`; its last line is `589 of 589 claimed cells reproduced.` The 589 claimed cells are the cells of `compare.csv`.

## Published vs generated values

Generated values are rounded as printed. All rows are in `compare.csv`.

<p><b>Figure 1</b>, block "αKNL2-C + ULP1D-N" (seed 5), nuclei 2-4 and 29-30:</p>
<table><tr><th rowspan="2">Nucleus</th><th colspan="2">Mean intensity H2B</th><th colspan="2">αKNL2-C + ULP1D-N</th><th colspan="2">Normalized BiFC intensity</th></tr>
<tr><th>published</th><th>generated</th><th>published</th><th>generated</th><th>published</th><th>generated</th></tr>
<tr><td>2</td><td>65.5841</td><td>65.5841</td><td>1.0662</td><td>1.0662</td><td>0.0163</td><td>0.0163</td></tr>
<tr><td>3</td><td>61.7236</td><td>61.7236</td><td>1.3359</td><td>1.3359</td><td>0.0216</td><td>0.0216</td></tr>
<tr><td>4</td><td>75.5319</td><td>75.5319</td><td>0.9085</td><td>0.9085</td><td>0.012</td><td>0.012</td></tr>
<tr><td>29</td><td>61.5614</td><td>61.5614</td><td>1.0659</td><td>1.0659</td><td>0.0173</td><td>0.0173</td></tr>
<tr><td>30</td><td>63.3944</td><td>63.3944</td><td>1.776</td><td>1.776</td><td>0.028</td><td>0.028</td></tr>
</table>
<p><b>Supplemental Figure 10</b>, block "SUMO-αKNL2-C + CENH3" (seed 1), nuclei 3-5 and 29-30:</p>
<table><tr><th rowspan="2">Nucleus</th><th colspan="2">Mean intensity H2B</th><th colspan="2">SUMO-αKNL2-C + CENH3</th><th colspan="2">Normalized BiFC intensity</th></tr>
<tr><th>published</th><th>generated</th><th>published</th><th>generated</th><th>published</th><th>generated</th></tr>
<tr><td>3</td><td>26.4102</td><td>26.4102</td><td>0.4026</td><td>0.4026</td><td>0.0152</td><td>0.0152</td></tr>
<tr><td>4</td><td>23.0989</td><td>23.0989</td><td>0.4186</td><td>0.4186</td><td>0.0181</td><td>0.0181</td></tr>
<tr><td>5</td><td>23.1992</td><td>23.1992</td><td>0.3942</td><td>0.3942</td><td>0.017</td><td>0.017</td></tr>
<tr><td>29</td><td>23.6855</td><td>23.6855</td><td>0.4038</td><td>0.4038</td><td>0.017</td><td>0.017</td></tr>
<tr><td>30</td><td>23.3381</td><td>23.3381</td><td>0.4197</td><td>0.4197</td><td>0.018</td><td>0.018</td></tr>
</table>
<p><b>Figure 4</b> (* = published cell differs from the draw; all cells in <code>shifted_cells.csv</code>):</p>
<table><tr><th rowspan="2">Seedling / silique</th><th colspan="2">4B αKNL2-C_L2 (seed 8)</th><th colspan="2">4B αKNL2-C Mut-SUMO_L2 (seed 9)</th><th colspan="2">4G αKNL2-C Mut-SUMO_L2 (seed 5)</th></tr>
<tr><th>published</th><th>generated</th><th>published</th><th>generated</th><th>published</th><th>generated</th></tr>
<tr><td>1</td><td>1.649*</td><td>1.949</td><td>0.904</td><td>0.904</td><td>0.689</td><td>0.689</td></tr>
<tr><td>2</td><td>1.987</td><td>1.987</td><td>1.101</td><td>1.101</td><td>0.948</td><td>0.948</td></tr>
<tr><td>3</td><td>1.948</td><td>1.948</td><td>1.098</td><td>1.098</td><td>0.683</td><td>0.683</td></tr>
<tr><td>4</td><td>1.812</td><td>1.812</td><td>0.954</td><td>0.954</td><td>0.967</td><td>0.967</td></tr>
<tr><td>10</td><td>1.291*</td><td>1.791</td><td>1.038</td><td>1.038</td><td>0.675</td><td>0.675</td></tr>
<tr><td>20</td><td>1.388*</td><td>1.688</td><td>1.681*</td><td>1.181</td><td>0.832</td><td>0.832</td></tr>
</table>

## Supporting observations

Numbers match the section numbers printed by `python checks.py`.

1. **Structure.** Each of the 157 later rows equals a base row's value plus `sd` times a draw, in both columns, within the printed half-step (5e-05); with the stream shifted by one draw, 0 of 157 fit. All 46 base-row cells print at most 3 decimals; all 314 later-row cells are 4-decimal values (39 end in 0).
2. **Negative intensities.** Four cells of the ULP1D-C block are negative "mean intensities" (Figure 1: P21 = −0.7448, Q26 = −2.0211, Q27 = −0.7686, Q35 = −1.0105); their normalised values print as 0.
3. **Base-row sequences.** For seeds 2, 3 and 4 the sequence equals `RandomState(s−1).randint(0, n_base)` at stream offsets 114, 100 and 116 (found by search, not an explanation). For seeds 0 and 1 no `RandomState(s).randint` stream (s < 300, offsets < 20,000) gives it.
4. **Figure 4B shifts.** Of the 42 cells that differ from the draw, 41 differ by an exact multiple of 0.1 ; F34 differs by −0.710. In E and F 16 of 19 shifts are downward, in H and I 19 of 23 upward. Published vs drawn column means: E 1.709 vs 1.802, F 1.627 vs 1.794, H 1.179 vs 1.106, I 1.189 vs 1.102.
5. **Sample sizes.** Figure 4B and 4G legends: n = 25 per line ("n = 25 seedlings per line", "n = 25 siliques per line"); the sheet has 30 (4B) and 20 (4G) rows per line. Figure 2C's n = 30 matches its 30 rows.
6. **Reported statistics.** The sheet's averages, SEMs and Welch p-values (Figures 2C, 4B, 4G, Supplemental Figure 10B) agree with recomputation from the same rows, shifted cells included; e.g. Figure 4B, E vs H: p = 1.47e-13.
7. **Supplementary Figure 9 (not a generator finding).** In 12 of 12 lines the three biological replicates are exactly (average − 1, average, average + 1); the reported SEMs (0.413–0.843) differ from the 0.577 such a triple gives.
8. **Screen.** `screen/` holds the saved `rngdetect screen` output (hits in 7 columns) and the search scripts with their outputs.

## Not explained

- The base rows (first 1–6 rows per block) are not reproduced; they are the inputs. The paper presents them as nuclei quantified in ImageJ.
- The source of the base-row sequences (Supporting observation 3).
- The 42 shifted cells in Figure 4B.
- Figure 4B columns D ("αKNL2-C_L1") and G ("αKNL2-C Mut-SUMO_L1") and Figure 4G columns D, E, F, G: no generator, seed or base-row recipe found (`screen/search_uniform_grid.txt`, `search_base_noise_fig4.txt`, `search_partial_ordered.txt`).
- Not tested: sheets and columns with fewer than 8 numbers (counts, Figure 3H, 4E, 6D, 7D, E, Supplemental Figure 9), and any generator or distribution outside the screen's index.

## Open checks

- The bioRxiv preprint (doi 10.1101/2025.08.18.670863, 21 August 2025) may hold an earlier version of the spreadsheet; its supplementary files could not be fetched (HTTP 429), so nothing was compared.
- Raw ImageJ measurements and analysis code are not available here; whether the published figures were drawn from these cells was not checked.

## Status

- Found with `rngdetect` version 0.1.0 (PMC Open Access supplementary-spreadsheet screen, 2026-11-13).
- Reviewer verdict: *pending*.
- The authors and the journal have not been contacted.

The repository documents a reproducible numerical match and does not establish how or why the values entered the paper.

## Technical notes

- Generator `numpy_legacy:normal:even` (fluorescence blocks) and `numpy_legacy:uniform` (Figure 4). `np.random.normal(0, sd, n)` is `sd * standard_normal(n)`.
- H2B draws come first (stream positions 0..n−1), BiFC draws follow directly (n..2n−1). Two calls of 29 draws equal one call of 58 (seed 5).

## About this reproduction

> This repository documents one paper. A short script reproduces values that the paper
> presents as data or results exactly from a standard random-number generator with a
> well-known seed. The scripts are self-contained (NumPy, and MATLAB/GNU Octave or R where the
> authors probably used that language), so you do not need to trust any detection tool: run
> them and compare the output with the published values.
>
> The match was replayed independently and reviewed against the paper's text. The scripts and
> this write-up were prepared with AI assistance (Claude Sonnet 5.5); `replay.py` fails unless every
> cell it reports as reproduced equals the published value, and any published cell that does
> not reproduce is listed under "Not explained".
>
> **Reading it.** A reproduced column shows that the published numbers equal a generator's
> output. It does not show how they got there. There can be innocent explanations, such as a
> placeholder table left in by mistake, a disclosed simulation we missed, or undisclosed
> anonymisation. The sections above state what the paper says about the values and what is
> still unexplained.

<!-- rngdetect-kit:start -->
## Generator details

Every block the `rngdetect` screen matched in this paper, with the call that regenerates it.
`rngdetect_replay_kit/` replays each block in a fresh session and checks it cell by cell against the
published values (`published_values.csv` gives each value's sheet and cell). The kit is
written automatically from the screen's fits and covers only those blocks; the sections above
cover the rest of the reproduction.

| block | where | Python (NumPy) | MATLAB / R | stream positions | values reproduced |
|---|---|---|---|---|---|
| F1B1 | mmc2.xlsx [Figure 1], column 'Mean intensity H2B' | `np.random.seed(5)`, then `np.random.normal(63.378, 5, 29)` | — | 0–28 | 29 of 29 |
| F1B2 | mmc2.xlsx [Figure 1], column 'αKNL2-C + ULP1D-N' | `np.random.seed(5)`, then `np.random.normal(1.098, 0.3, 58)` | — | 29–57 | 29 of 29 |
| F2B1 | mmc2.xlsx [Supplemental Figure 10], column 'SUMO-αKNL2-C + CENH3' | `np.random.seed(1)`, then `np.random.normal(0.408, 0.02, 56)` | — | 28–55 | 27 of 27 |

- **Stream positions** are 0-based draws after seeding. A block starting at position *k* takes
  the values that follow the first *k* draws; the code draws through the block's last position
  and keeps the block's slice (see `replay.py`).
- **Consecutive blocks.** Blocks under one seed whose positions follow on from each other are
  consistent with one run of the generator drawing them in order.
- **Normal draws** count standard-normal values (NumPy's legacy polar method, generated in pairs).
<!-- rngdetect-kit:end -->

## Files

| file | contents |
|---|---|
| `README.md` | this write-up |
| `Plant-Communications-2026-PMC12903445-10.1016--j.xplc.2025.101617-bifc-fluorescence-intensity.csv` | every non-empty cell of `mmc2.xlsx`, from `transcribe.py` (needs `openpyxl`) |
| `replay.py` | regenerates the cells with NumPy; writes `compare.csv` and `shifted_cells.csv` |
| `compare.csv` | published, generated, diff for the 589 claimed cells |
| `shifted_cells.csv` | the 42 Figure 4B cells that differ from the draw |
| `checks.py` | the supporting observations (needs `scipy`) |
| `screen/` | screen input and output, search scripts |
| `sources/` | downloaded material, not committed |
| `rngdetect_replay_kit/` | the `rngdetect` replay kit: `published_values.csv` (each matched value with its sheet and cell), `replay.py`, and the `compare.csv` they write |

## Run

```
pip install -r requirements.txt
python replay.py
python checks.py
cd rngdetect_replay_kit && python replay.py
```

**Funding stated** (Funding). "This work was supported by Deutsche Forschungsgemeinschaft (DFG) grant DFG LE 2299/5-1. J.V. acknowledges support from ProteoCure COST (10.13039/501100000921European Cooperation in Science and Technology) Action CA20113, which funded the research stay during which the methodology applied in this publication was acquired. J.R.C. was supported by DFG grant DFG LE 2299/8-1. J.J.P. was supported by the 10.13039/501100001824Czech Science Foundation (GA23-05284S). The CEITEC Proteomics Core Facility of CIISB, Instruct-CZ Centre, was supported by MEYS CR (LM2023042, CZ.02.01.01/00/23_015/0008175, and e-INFRA CZ [ID: 90 254])."
