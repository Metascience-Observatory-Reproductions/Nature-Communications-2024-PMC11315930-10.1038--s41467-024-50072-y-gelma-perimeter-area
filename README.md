# Reproducing data in "Hydrogel crosslinking modulates macrophages, fibroblasts, and their communication, during wound healing" with a random number generator

**Summary**

- 800 cells of the paper's Source Data workbook are reproduced exactly: 8 of the 10 columns (100 rows each) of the sheet `Fig. Sup. 9c`, the per-cell "perimeter/area" values behind Supplementary Fig. 9c, all to the printed 3 decimals.
- The recipe is R's default generator, `set.seed(123)`, then one long run of `rnorm()` split into consecutive blocks of 100 draws, one block per column, each with its own mean and SD and rounded to 3 decimals.
- The paper presents these values as measured data: "Violin plot showing the dendritic morphology index by dividing cell perimeter to the cell area. n=100 (BMDMs from 3 individual mice)." It does not say they were simulated.
- The blocks follow the order of the figure's violins, not of the sheet's columns. The α-CD11c and CD columns are not reproduced; both are sorted ascending in two runs.
- In the published violin plot, 5 of the 8 reproduced columns sit 0.015 to 0.028 lower than in the sheet; the other five plotted violins are within about 0.005 of the sheet.

## Paper

Sergei Butenko, Raji R. Nagalla, Christian F. Guerrero-Juarez, Francesco Palomba, Li-Mor David, Ronald Q. Nguyen, Denise Gay, Axel A. Almet, Michelle A. Digman, Qing Nie, Philip O. Scumpia, Maksim V. Plikus, Wendy F. Liu. "Hydrogel crosslinking modulates macrophages, fibroblasts, and their communication, during wound healing". *Nature Communications* 15, 6820 (2024). DOI: [10.1038/s41467-024-50072-y](https://doi.org/10.1038/s41467-024-50072-y). Europe PMC: [PMC11315930](https://europepmc.org/article/PMC/PMC11315930).

## Important

Findings discussed in this README file are presented for informational purposes only. Nothing shown or expressed is intended to be an accusation of misconduct against any party, nor should be used in place of an independent investigation by responsible authorities. We believe the material included here is accurate; however, this material has not been independently verified, audited, or tested. We cannot and do not guarantee that it is error-free. Everything here is based on publicly available information, which may be incomplete or in error. Additional information, such as raw data or clarification by the authors, could affect the information presented and any concerns expressed. So far as we know, none of the authors involved in the production of this material have any financial conflicts of interest with the research or researchers discussed.

## Dataset

The sheet `Fig. Sup. 9c` of the Source Data workbook (`41467_2024_50072_MOESM4_ESM.xlsx`, listed in the article as "Source Data") is titled "perimeter/area all". It has 100 rows (`cell# 1` to `cell# 100`) and 10 columns of values with at most 3 decimals: `lo-GelMA` Vehicle, `hi-GelMA` Vehicle, then (under a merged `lo-GelMA` header) α-CD18, α-CD11c, α-CD18+CD11c, α-CD11b, α-CD11a, α-CD51, Iso Ctrl and CD (presumably Cytoch.D, cytochalasin D, the label of the last violin). The sheet is transcribed in `gelma_perimeter_area.csv`.

What the paper says they are:

- Results, "Modulation of macrophage phagocytosis by GelMA crosslinking": "Mϕ morphology aligned with phagocytic activity: phalloidin staining showed a dendritic shape of BMDM on lo-GelMA, which was reduced by blocking CD18 and CD11c, and flattened cells on hi-GelMA (Supplementary Fig. 9c)."
- Supplementary Fig. 9 caption (Supplementary Information, file `41467_2024_50072_MOESM1_ESM.pdf`): "Violin plot showing the dendritic morphology index by dividing cell perimeter to the cell area. n=100 (BMDMs from 3 individual mice). p < 0.0001(one-way ANOVA, Tukey's HSD)." The caption ends "Source data are provided as a Source Data file."
- Methods, "GelMA uptake": "Morphology analyzed using Fiji-ImageJ software MorphoLibJ".
- Data availability: "All data supporting the findings of this study are available within the article and its supplementary files." and "Source data are provided with this paper."

## Finding

Recipe, in R (the generator is R's, so R is the language the authors probably used):

```r
set.seed(123)
lo        <- round(rnorm(100, 0.17667, 0.03),    3)   # lo-GelMA Vehicle        draws   0-99
hi        <- round(rnorm(100, 0.0775,  0.015),   3)   # hi-GelMA Vehicle        draws 100-199
cd18      <- round(rnorm(100, 0.0725,  0.0155),  3)   # α-CD18                  draws 200-299
          <-       rnorm(100)                         # draws 300-399: no column reproduces (α-CD11c slot)
cd18_11c  <- round(rnorm(100, 0.0775,  0.01),    3)   # α-CD18+ CD11c           draws 400-499
cd51      <- round(rnorm(100, 0.18464, 0.03666), 3)   # α-CD51                  draws 500-599
cd11a     <- round(rnorm(100, 0.18666, 0.03),    3)   # α-CD11a                 draws 600-699
cd11b     <- round(rnorm(100, 0.16734, 0.02934), 3)   # α-CD11b                 draws 700-799
iso       <- round(rnorm(100, 0.17966, 0.03446), 3)   # Iso Ctrl                draws 800-899
```

- **Distribution and ranges.** Normal draws, one block of 100 per column. Every one of the 800 published values equals the generated value rounded to 3 decimals; the largest difference is 5.0e-04, half the printed step. Correlation of published with generated values: at least 0.9996 per column.
- **Stream positions.** The blocks are consecutive: 0-99, 100-199, 200-299, then 400-499, 500-599, 600-699, 700-799, 800-899. Positions 300-399 are the slot of the α-CD11c column, which does not reproduce.
- **No derived columns**; each column is one block. **The paper does not say the values were simulated.**

Run `python replay.py` (NumPy only). Its last line is:

```
800 of 800 values reproduced (8 of the 10 columns of the sheet; see README for the other two).
```

`Rscript replay.R` prints `800 of 800 values reproduced in R.`

## Published vs generated values

Generated values are rounded to 3 decimals; `compare.csv` has the unrounded values and differences.

<table>
<tr><th rowspan="2">cell</th><th colspan="2">lo-GelMA, Vehicle<br>(positions 0-99)</th><th colspan="2">hi-GelMA, Vehicle<br>(100-199)</th><th colspan="2">α-CD18<br>(200-299)</th><th colspan="2">α-CD18+ CD11c<br>(400-499)</th></tr>
<tr><th>published</th><th>generated</th><th>published</th><th>generated</th><th>published</th><th>generated</th><th>published</th><th>generated</th></tr>
<tr><td>cell# 1</td><td>0.16</td><td>0.16</td><td>0.067</td><td>0.067</td><td>0.107</td><td>0.107</td><td>0.077</td><td>0.077</td></tr>
<tr><td>cell# 2</td><td>0.17</td><td>0.17</td><td>0.081</td><td>0.081</td><td>0.093</td><td>0.093</td><td>0.066</td><td>0.066</td></tr>
<tr><td>cell# 3</td><td>0.223</td><td>0.223</td><td>0.074</td><td>0.074</td><td>0.068</td><td>0.068</td><td>0.071</td><td>0.071</td></tr>
<tr><td colspan="9">&hellip; (rows 4-97 in <code>compare.csv</code>)</td></tr>
<tr><td>cell# 98</td><td>0.223</td><td>0.223</td><td>0.059</td><td>0.059</td><td>0.052</td><td>0.052</td><td>0.079</td><td>0.079</td></tr>
<tr><td>cell# 99</td><td>0.17</td><td>0.17</td><td>0.068</td><td>0.068</td><td>0.073</td><td>0.073</td><td>0.081</td><td>0.081</td></tr>
<tr><td>cell# 100</td><td>0.146</td><td>0.146</td><td>0.06</td><td>0.06</td><td>0.092</td><td>0.092</td><td>0.083</td><td>0.083</td></tr>
</table>

<table>
<tr><th rowspan="2">cell</th><th colspan="2">α-CD51<br>(500-599)</th><th colspan="2">α-CD11a<br>(600-699)</th><th colspan="2">α-CD11b<br>(700-799)</th><th colspan="2">Iso Ctrl<br>(800-899)</th></tr>
<tr><th>published</th><th>generated</th><th>published</th><th>generated</th><th>published</th><th>generated</th><th>published</th><th>generated</th></tr>
<tr><td>cell# 1</td><td>0.163</td><td>0.163</td><td>0.219</td><td>0.219</td><td>0.146</td><td>0.146</td><td>0.192</td><td>0.192</td></tr>
<tr><td>cell# 2</td><td>0.148</td><td>0.148</td><td>0.186</td><td>0.186</td><td>0.122</td><td>0.122</td><td>0.157</td><td>0.157</td></tr>
<tr><td>cell# 3</td><td>0.222</td><td>0.222</td><td>0.186</td><td>0.186</td><td>0.147</td><td>0.147</td><td>0.209</td><td>0.209</td></tr>
<tr><td colspan="9">&hellip; (rows 4-97 in <code>compare.csv</code>)</td></tr>
<tr><td>cell# 98</td><td>0.113</td><td>0.113</td><td>0.184</td><td>0.184</td><td>0.154</td><td>0.154</td><td>0.168</td><td>0.168</td></tr>
<tr><td>cell# 99</td><td>0.228</td><td>0.228</td><td>0.199</td><td>0.199</td><td>0.174</td><td>0.174</td><td>0.192</td><td>0.192</td></tr>
<tr><td>cell# 100</td><td>0.253</td><td>0.253</td><td>0.138</td><td>0.138</td><td>0.186</td><td>0.186</td><td>0.188</td><td>0.188</td></tr>
</table>

## Supporting observations

`python checks.py` prints each of these.

1. **Draw order equals the figure's violin order.** In the stream the columns come as lo, hi, CD18, (gap), CD18+11c, CD51, CD11a, CD11b, Isotype. That is the left-to-right order of the violins in Supplementary Fig. 9c. In the sheet, the columns α-CD11b, α-CD11a and α-CD51 are in the reverse order (CD11b, CD11a, CD51).
2. **The two unreproduced columns are sorted.** α-CD11c is ascending except for one drop at row 13 (runs of 12 and 88 values); CD is ascending except for one drop at row 54 (runs of 53 and 47). The other eight columns have 40 to 56 drops each, as unordered values do.
3. **Statistics.** A one-way ANOVA over the 10 columns gives F = 433.5, p < 1e-300, in line with the caption's "p < 0.0001". Tukey's HSD against lo-GelMA Vehicle flags exactly hi, CD18, CD11c, CD18+11c and Cytoch.D (CD), the five columns marked with an asterisk in the figure. The column means (lo 0.179, hi 0.076, α-CD18 0.074, α-CD11c 0.085, α-CD18+CD11c 0.079, the other four 0.170 to 0.183, CD 0.0935) follow the pattern the quoted Results sentence describes.
4. **Sample size.** The caption says n=100 (BMDMs from 3 individual mice). The sheet has exactly 100 rows in every column and no mouse, well or image identifier.

## Is the published violin plot drawn from these values?

`figure_readings.py` reads the medians and extremes of the ten violins off the Supplementary Information PDF (about ±0.002).

| violin | reproduced | median read off the figure | median in the sheet | sheet minus figure | range read off the figure | range in the sheet |
|---|---|---|---|---|---|---|
| lo | yes | 0.156 | 0.178 | +0.022 | 0.086-0.220 | 0.107-0.242 |
| hi | yes | 0.078 | 0.074 | -0.004 | 0.048-0.126 | 0.047-0.126 |
| CD18 | yes | 0.077 | 0.073 | -0.004 | 0.046-0.113 | 0.045-0.108 |
| CD11c | no | 0.085 | 0.083 | -0.002 | 0.050-0.144 | 0.055-0.145 |
| CD18+11c | yes | 0.082 | 0.079 | -0.003 | 0.054-0.105 | 0.051-0.101 |
| CD51 | yes | 0.153 | 0.181 | +0.028 | 0.084-0.222 | 0.082-0.274 |
| CD11a | yes | 0.160 | 0.183 | +0.023 | 0.086-0.236 | 0.109-0.260 |
| CD11b | yes | 0.159 | 0.174 | +0.015 | 0.063-0.248 | 0.102-0.246 |
| Isotype | yes | 0.160 | 0.183 | +0.023 | 0.070-0.248 | 0.093-0.272 |
| Cytoch.D | no | 0.096 | 0.097 | +0.002 | 0.060-0.121 | 0.061-0.122 |

The violins for hi, CD18, CD18+11c, CD11c and Cytoch.D agree with the sheet to within about 0.005 in median and at both ends of the range. The lo, CD51, CD11a, CD11b and Isotype violins do not: their medians are 0.015 to 0.028 lower than the sheet's, and the range differs at one or both ends (lo: 0.086-0.220 against 0.107-0.242; CD51: 0.084-0.222 against 0.082-0.274). All five of these columns are among the reproduced ones. The numbers are read from the image.

### Shape comparison

The figure in the Supplementary Information PDF is one embedded raster image (about 900 dpi), not vector graphics. `violin_comparison.py` traces each violin's outline from it, calibrates it to the y axis, and compares its shape with a violin drawn from the sheet's column the way GraphPad Prism draws them (kernel density, cut at the column's minimum and maximum, median and quartile lines). The results are in `violin_comparison.csv`.

![Published Supplementary Fig. 9c above violins drawn from the Source Data sheet](violin_published_vs_regenerated.png)

![Violins drawn from the Source Data sheet (blue) over the published violins (faded)](violin_overlay.png)

| violin | reproduced | centre of the plotted violin | mean in the sheet | shape match with the sheet (r) |
|---|---|---|---|---|
| lo | yes | 0.157 | 0.179 | 0.74 |
| hi | yes | 0.080 | 0.076 | 0.95 |
| CD18 | yes | 0.078 | 0.074 | 0.93 |
| CD11c | no | 0.086 | 0.085 | 0.95 |
| CD18+11c | yes | 0.081 | 0.079 | 0.97 |
| CD51 | yes | 0.150 | 0.183 | 0.55 |
| CD11a | yes | 0.159 | 0.182 | 0.75 |
| CD11b | yes | 0.160 | 0.170 | 0.90 |
| Isotype | yes | 0.160 | 0.183 | 0.81 |
| Cytoch.D | no | 0.092 | 0.093 | 0.94 |

- **Five published violins were drawn from the sheet's values.** hi, CD18, CD11c, CD18+11c and Cytoch.D match the sheet in centre and range to within about 0.005, and they show the same distinctive features: the small bump near 0.10-0.12 at the top of hi, the long upper tail of CD11c, and the separate lower lobe of Cytoch.D. Three of them (hi, CD18 and CD18+11c) are columns the generator reproduces, so the published figure itself, not only the Source Data file, shows generated values for those groups.
- **The other five were drawn from different values.** lo, CD51, CD11a, CD11b and Isotype are centred 0.010 to 0.033 lower than the sheet's columns and their ranges differ. All five are columns the generator reproduces.
- **Not compared.** Spread: the plotted quartile lines are narrower than the sheet's quartiles for every violin, including the five that match, so the dashed lines are not used here. Shifting the sheet up or down improves the match of the five mismatched violins (`shape_r_shifted` in the CSV), but smooth single-peaked shapes correlate well with each other in general, so this does not show that they are shifted copies of the sheet.

The published panel is reproduced from Butenko et al., *Nature Communications* 15, 6820 (2024), Supplementary Fig. 9c, under the article's CC BY 4.0 licence.

## Not explained

- **α-CD11c and CD (Cytoch.D) columns.** They do not reproduce, and neither do their two ascending runs. `rngdetect screen` on the ten columns and on each of these two columns' two runs separately (`screen/`) found no match for them in any indexed generator and seed, ordered or sorted; it reported only the eight blocks above. The sorting could come from a different source or procedure; this repository does not tell.
- **The five violins that differ from the sheet** (previous section). Possible explanations include a different version of the data behind the figure, a different subset of cells, or an undescribed transformation; none is tested here.
- **Stream positions 300-399 and after 899.** The α-CD11c slot has no match; whether Cytoch.D would be the next block (900-999) was not confirmed.

## Open checks

- No dissertation, preprint or earlier version of this analysis was found by a web search, so no earlier version of the sheet was compared.
- The underlying images and per-cell measurements are not available here.
- The comparison with the published violin plot rests on readings from the image (about ±0.002), not on the plotted data.
- The screen tested 197 sequences from the whole workbook and filed only this sheet; the other sheets were not examined by hand.

## Status

- Found with `rngdetect` version 0.1.0 (PMC Open Access supplementary-spreadsheet screen, 2026-11-13).
- Reviewer verdict: *pending*.
- The authors and the journal have not been contacted.

The repository documents a reproducible numerical match and does not establish how or why the values entered the paper.

## Technical notes

- R's `set.seed(123)` scrambles the seed (50 steps of `69069 * s + 1`, then 625 words) and loads the Mersenne Twister; `rnorm()` takes two uniforms per normal (one 32-bit word each, scaled by 2^-32) and combines them as `qnorm((floor(2^27 u1) + u2) / 2^27)`. So block k of 100 normals uses words 200k to 200k + 199 after the seed set-up. `replay.py` implements this with NumPy's raw `MT19937` words and AS 241 for `qnorm`; its first 2,000 normals agree with `Rscript` (R 4.3.3) to within 2e-16.
- The screen named the generator `r_mt:normal:even`, seed 123. Values are compared after rounding to 3 decimals; the sheet drops trailing zeros (`0.16` is 0.160).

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
| F1B1 | 41467_2024_50072_MOESM4_ESM.xlsx [Fig. Sup. 9c], column 'lo-GelMA' | — (R's generator) | R: `set.seed(123)`, then `rnorm(100, 0.17667, 0.03)` | 0–99 | 100 of 100 |
| F1B2 | 41467_2024_50072_MOESM4_ESM.xlsx [Fig. Sup. 9c], column 'hi-GelMA' | — (R's generator) | R: `set.seed(123)`, then `rnorm(200, 0.078, 0.015)` | 100–199 | 100 of 100 |
| F1B3 | 41467_2024_50072_MOESM4_ESM.xlsx [Fig. Sup. 9c], column 'lo-GelMA' | — (R's generator) | R: `set.seed(123)`, then `rnorm(300, 0.0725, 0.0155)` | 200–299 | 100 of 100 |
| F1B4 | 41467_2024_50072_MOESM4_ESM.xlsx [Fig. Sup. 9c], column 'α-CD18+ CD11c' | — (R's generator) | R: `set.seed(123)`, then `rnorm(500, 0.078, 0.01)` | 400–499 | 100 of 100 |
| F1B5 | 41467_2024_50072_MOESM4_ESM.xlsx [Fig. Sup. 9c], column 'α-CD11b' | — (R's generator) | R: `set.seed(123)`, then `rnorm(800, 0.16735, 0.02934)` | 700–799 | 100 of 100 |
| F1B6 | 41467_2024_50072_MOESM4_ESM.xlsx [Fig. Sup. 9c], column 'α-CD11a' | — (R's generator) | R: `set.seed(123)`, then `rnorm(700, 0.18666, 0.03)` | 600–699 | 100 of 100 |
| F1B7 | 41467_2024_50072_MOESM4_ESM.xlsx [Fig. Sup. 9c], column 'α-CD51' | — (R's generator) | R: `set.seed(123)`, then `rnorm(600, 0.18465, 0.03667)` | 500–599 | 100 of 100 |
| F1B8 | 41467_2024_50072_MOESM4_ESM.xlsx [Fig. Sup. 9c], column 'Iso Ctrl' | — (R's generator) | R: `set.seed(123)`, then `rnorm(900, 0.17966, 0.03446)` | 800–899 | 100 of 100 |

- **Stream positions** are 0-based draws after seeding. A block starting at position *k* takes
  the values that follow the first *k* draws; the code draws through the block's last position
  and keeps the block's slice (see `replay.py` and `replay.R`).
- **Consecutive blocks.** Blocks under one seed whose positions follow on from each other are
  consistent with one run of the generator drawing them in order.
<!-- rngdetect-kit:end -->

## Files

| file | contents |
|---|---|
| `README.md` | this write-up |
| `gelma_perimeter_area.csv` | the sheet `Fig. Sup. 9c`, transcribed (all 100 rows, 10 columns) |
| `transcribe.py` | rebuilds the CSV from the workbook in `sources/` |
| `replay.py` | regenerates the 800 values with NumPy only, writes `compare.csv`, exits non-zero on any mismatch |
| `replay.R` | the same recipe in base R |
| `compare.csv` | published, generated and difference for the 8 reproduced columns |
| `checks.py` | the supporting observations |
| `figure_readings.py`, `figure_readings.csv` | medians and extremes read off the published violin plot |
| `violin_comparison.py`, `violin_comparison.csv` | traces the published violins and compares their shapes with the sheet (needs `pdfimages`, `pillow`, `matplotlib`) |
| `violin_published_vs_regenerated.png`, `violin_overlay.png` | the comparison images written by `violin_comparison.py` |
| `screen/` | the `rngdetect screen` input and output for all ten columns and the two sorted runs |
| `requirements.txt` | `numpy`, `scipy`, `pillow`, `matplotlib` |
| `sources/` | the workbook and the Supplementary Information PDF (not committed) |
| `rngdetect_replay_kit/` | the `rngdetect` replay kit: `published_values.csv` (each matched value with its sheet and cell), `replay.py`, `replay.R`, and the `compare.csv` they write |

## Run

```
pip install -r requirements.txt
python replay.py
python checks.py
python violin_comparison.py   # needs sources/ and pdfimages (poppler)
Rscript replay.R
cd rngdetect_replay_kit && python replay.py && Rscript replay.R
```

**Funding stated** (Acknowledgements). "This work was supported by the National Institutes of Health: National Institute of Allergy and Infectious Disease (NIAID) Grant Number 1R01AI151301 (W.F.L.), National Institute of Arthritis and Musculoskeletal and Skin Diseases (NIAMS) Grant Number 1R21AR077288 (W.F.L.), P30AR075047 Skin Biology Resource Center Seed Grant (W.F.L., M.V.P., Q.N.), R01AR079150 and U01AR073159 (Q.N. and M.V.P.), National Science Foundation grant DMS1763272 (Q.N.), a Simons Foundation grant (594598, Q.N.), LEO Foundation grants LF-AW-RAM-19-400008 and LF-OC-20-000611 (M.V.P.), Horizon Europe grant 101137006 (M.V.P.) and W.M. Keck Foundation grant WMKF-5634988 (M.V.P.). We also acknowledge NIH Office of Director (OD) Grant S10OD025064 to E.L.B. for support of a confocal microscope facility, which enabled imaging work."
