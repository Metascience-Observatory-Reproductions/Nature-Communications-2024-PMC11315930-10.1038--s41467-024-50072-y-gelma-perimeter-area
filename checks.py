"""Consistency checks on the sheet 'Fig. Sup. 9c' that need no random-number generator.

Reads gelma_perimeter_area.csv (published values), compare.csv (written by replay.py) and
figure_readings.csv (written by figure_readings.py, optional).
"""
import csv
import sys
from pathlib import Path

import numpy as np
from scipy import stats

HERE = Path(__file__).resolve().parent
rows = list(csv.DictReader(open(HERE / "gelma_perimeter_area.csv", encoding="utf-8")))
COLS = [k for k in rows[0] if k != "cell"]
V = {k: np.array([float(r[k]) for r in rows]) for k in COLS}
SHORT = dict(zip(COLS, ["lo", "hi", "CD18", "CD11c", "CD18+11c", "CD11b", "CD11a", "CD51", "Isotype", "Cytoch.D"]))
# the order of the 100-value stream blocks in replay.py (first stream position), and of the violins in the figure
STREAM_ORDER = [("lo", 0), ("hi", 100), ("CD18", 200), ("CD18+11c", 400), ("CD51", 500), ("CD11a", 600),
                ("CD11b", 700), ("Isotype", 800)]
FIGURE_ORDER = ["lo", "hi", "CD18", "CD11c", "CD18+11c", "CD51", "CD11a", "CD11b", "Isotype", "Cytoch.D"]
SHEET_ORDER = [SHORT[k] for k in COLS]

print("1. Shape of the sheet")
print(f"   {len(rows)} rows ('{rows[0]['cell']}' ... '{rows[-1]['cell']}') x {len(COLS)} columns; every value has at most 3 decimals:",
      all(abs(x * 1000 - round(x * 1000)) < 1e-6 for v in V.values() for x in v))
print("   no formulas in the sheet: values only (checked when transcribing)")

print("\n2. Per-column summary (n = 100 each)")
print(f"   {'column':10s} {'min':>6s} {'median':>7s} {'max':>6s} {'mean':>7s} {'SD':>7s}  ascending-run breaks (rows where the value drops)")
for k in COLS:
    v = V[k]
    print(f"   {SHORT[k]:10s} {v.min():6.3f} {np.median(v):7.4f} {v.max():6.3f} {v.mean():7.4f} {v.std(ddof=1):7.4f}  {int((np.diff(v) < 0).sum())}")

print("\n3. Order of the values inside each column")
for k in COLS:
    drops = (np.where(np.diff(V[k]) < 0)[0] + 2).tolist()   # 1-based row number of the first value after a drop
    if len(drops) <= 2:
        print(f"   {SHORT[k]}: ascending except at row(s) {drops} (run lengths {[b - a for a, b in zip([1] + drops, drops + [101])]}); "
              f"a random column of 100 values has about 49.5 drops")
print("   The other 8 columns have 40 to 56 drops each, as unordered values do.")

print("\n4. Order of the generated blocks against the order of the columns")
print("   stream order (replay.py):  ", " -> ".join(f"{n}@{o}" for n, o in STREAM_ORDER), "  (300-399 is the unreproduced CD11c slot)")
print("   violin order (figure):     ", " -> ".join(FIGURE_ORDER))
print("   sheet column order:        ", " -> ".join(SHEET_ORDER))
fig_wo = [n for n in FIGURE_ORDER if n in dict(STREAM_ORDER)]
print("   stream order equals the figure order of those 8 columns:", [n for n, _ in STREAM_ORDER] == fig_wo)
sheet_wo = [n for n in SHEET_ORDER if n in dict(STREAM_ORDER)]
print("   stream order equals the sheet column order of those 8 columns:", [n for n, _ in STREAM_ORDER] == sheet_wo)

print("\n5. Statistics the caption reports: 'p < 0.0001 (one-way ANOVA, Tukey's HSD)'")
F, p = stats.f_oneway(*[V[k] for k in COLS])
print(f"   one-way ANOVA over the 10 columns: F = {F:.1f}, p " + (f"= {p:.2e}" if p > 0 else "< 1e-300 (underflows to 0)"))
tk = stats.tukey_hsd(*[V[k] for k in COLS])
lo = 0
star = [SHORT[COLS[j]] for j in range(1, 10) if tk.pvalue[lo, j] < 0.05]
print("   Tukey HSD, columns different from lo-GelMA Vehicle at p < 0.05:", star)
print("   the figure marks with * (vs lo): hi, CD18, CD11c, CD18+11c, Cytoch.D")
print("   same set:", set(star) == {"hi", "CD18", "CD11c", "CD18+11c", "Cytoch.D"})
print("   n: the caption says 'n=100 (BMDMs from 3 individual mice)'; the sheet has 100 rows for every column, "
      "with no mouse or well identifier.")

print("\n6. Differences published - generated (compare.csv, 8 reproduced columns)")
cmp_rows = list(csv.DictReader(open(HERE / "compare.csv", encoding="utf-8")))
mx = 0.0
for k in COLS:
    if k + "_diff" in cmp_rows[0]:
        d = np.array([float(r[k + "_diff"]) for r in cmp_rows])
        mx = max(mx, np.abs(d).max())
        pu = np.array([float(r[k + "_published"]) for r in cmp_rows])
        ge = np.array([float(r[k + "_generated"]) for r in cmp_rows])
        print(f"   {SHORT[k]:10s} max |diff| = {np.abs(d).max():.2e} (half the printed step is 5.00e-04); "
              f"Pearson r, published vs generated = {np.corrcoef(pu, ge)[0, 1]:.5f}")
print(f"   largest |diff| in the file: {mx:.2e}")

fr = HERE / "figure_readings.csv"
print("\n7. Plotted violins (Supplementary Fig. 9c) against the sheet (readings are +/- 0.002)")
if not fr.is_file():
    print("   figure_readings.csv not found (run figure_readings.py with the Supplementary Information PDF in sources/)")
else:
    rd = {r["violin"]: r for r in csv.DictReader(open(fr, encoding="utf-8"))}
    print(f"   {'violin':10s} {'median fig':>10s} {'median sheet':>12s} {'diff':>7s}  {'low fig':>7s} {'low sheet':>9s}  {'high fig':>8s} {'high sheet':>10s}  generated")
    gen = {n for n, _ in STREAM_ORDER}
    for k in COLS:
        s = SHORT[k]; r = rd[s]; v = V[k]
        m = float(r["median"]); sm = float(np.median(v))
        print(f"   {s:10s} {m:10.4f} {sm:12.4f} {sm - m:7.4f}  {float(r['lowest']):7.4f} {v.min():9.3f}  {float(r['highest']):8.4f} {v.max():10.3f}  {'yes' if s in gen else 'no'}")
sys.exit(0)
