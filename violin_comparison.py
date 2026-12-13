"""Compare the shapes of the published violins in Supplementary Fig. 9c with violins drawn from the
Source Data sheet (optional step).

Input:  sources/41467_2024_50072_MOESM1_ESM.pdf  (Supplementary Information; the figure on page 12 is one
        embedded raster image, about 6024 x 7184 pixels, so there are no vector paths to read)
        gelma_perimeter_area.csv                 (the sheet `Fig. Sup. 9c`, transcribed)
Needs:  pdfimages (poppler), numpy, pillow, matplotlib.
Output: violin_comparison.csv                    per violin: centre and range of the traced outline, the same
                                                 for the sheet, and how well the sheet's shape matches the outline
        violin_published_vs_regenerated.png      the published panel above violins drawn from the sheet
        violin_overlay.png                       violins drawn from the sheet (blue) over the published ones

How: the orange/red outline pixels of each violin are traced row by row and calibrated to the y axis from
the tick marks at 0 and 0.3 (one pixel is about 0.00036). The outline's half-width at each height, minus
half the stroke width, is taken as the plotted density. The sheet's violin is a Gaussian kernel density
cut at the column's minimum and maximum, as GraphPad Prism draws them. `shape_r` is the correlation of
the two shapes on a common grid (kernel width fitted per violin); `shape_r_shifted` and `best_shift` allow
the sheet to move up or down. The "centre" is the mean of the traced density.
"""
import csv
import subprocess
import tempfile
from pathlib import Path

import numpy as np
from PIL import Image, ImageDraw

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

Image.MAX_IMAGE_PIXELS = None
HERE = Path(__file__).resolve().parent
PDF = HERE / "sources" / "41467_2024_50072_MOESM1_ESM.pdf"
NAMES = ["lo", "hi", "CD18", "CD11c", "CD18+11c", "CD51", "CD11a", "CD11b", "Isotype", "Cytoch.D"]
COLS = ["lo-GelMA Vehicle", "hi-GelMA Vehicle", "lo-GelMA α-CD18", "lo-GelMA α-CD11c", "lo-GelMA α-CD18+ CD11c",
        "lo-GelMA α-CD51", "lo-GelMA α-CD11a", "lo-GelMA α-CD11b", "lo-GelMA Iso Ctrl", "lo-GelMA CD"]
REPRODUCED = [True, True, True, False, True, True, True, True, True, False]
CROP = (2000, 1700, 4800, 3700)          # the violin panel in the embedded image (left, top, right, bottom)

with tempfile.TemporaryDirectory() as td:
    subprocess.run(["pdfimages", "-f", "12", "-l", "12", "-png", str(PDF), f"{td}/im"], check=True)
    page = Image.open(next(Path(td).glob("im*.png"))).convert("RGB")
    page.load()
panel = page.crop(CROP)
im = np.array(panel).astype(int)
dark = im.sum(axis=2) < 200
r, g, b = im[..., 0], im[..., 1], im[..., 2]
colored = (r > 200) & (b < 140) & (g < 200) & (g > 40)       # orange or red outline pixels


def runs(idx, gap):
    out, cur = [], [idx[0]]
    for i in idx[1:]:
        if i - cur[-1] <= gap:
            cur.append(i)
        else:
            out.append(float(np.mean(cur)))
            cur = [i]
    out.append(float(np.mean(cur)))
    return out


xa = int(np.argmax(dark.sum(axis=0)[300:700])) + 300          # y axis line
ticks = runs([y for y in range(im.shape[0]) if dark[y, xa - 60:xa - 15].sum() >= 30], 1)
assert len(ticks) == 4, ticks
y3, y0 = ticks[0], ticks[-1]                                  # 0.3 and 0
k = 0.3 / (y0 - y3)
val = lambda y: (y0 - y) * k
band = dark[int(y0) + 15:int(y0) + 40, :].sum(axis=0)
centres = [int(round(c)) for c in runs([x for x in range(xa + 50, im.shape[1]) if band[x] >= 20], 3)]
assert len(centres) == 10, centres

rows = list(csv.DictReader(open(HERE / "gelma_perimeter_area.csv", encoding="utf-8")))
data = [np.array([float(x[c]) for x in rows]) for c in COLS]
G = np.linspace(0, 0.3, 1200)


def traced(c):
    sub = colored[:int(y0) - 5, c - 95:c + 95]
    ys = np.where(sub.any(axis=1))[0]
    prof = np.array([(y, np.where(sub[y])[0].min(), np.where(sub[y])[0].max()) for y in ys if sub[y].any()], float)
    width = prof[:, 2] - prof[:, 1] + 1
    stroke = np.median(width[:5])                             # at the top tip only the stroke is drawn
    half = np.clip(width / 2 - stroke / 2, 0, None)
    v = val(prof[:, 0])
    o = np.argsort(v)
    dens = np.interp(G, v[o], half[o], left=0, right=0)
    return dens / dens.max(), val(ys.max() - stroke / 2), val(ys.min() + stroke / 2), (prof, stroke)


def kde(v, bw, grid=G):
    d = np.exp(-0.5 * ((grid[:, None] - v[None]) / bw) ** 2).sum(axis=1)
    d[(grid < v.min()) | (grid > v.max())] = 0
    return d / d.max()


out_rows, fitted_bw = [], []
for name, c, v, rep in zip(NAMES, centres, data, REPRODUCED):
    f, lo, hi, _ = traced(c)
    centre = float((G * f).sum() / f.sum())
    r0, bw = max((np.corrcoef(f, kde(v, bw))[0, 1], bw) for bw in np.linspace(0.002, 0.012, 21))
    r1, sh = max((np.corrcoef(f, kde(v + s, bw))[0, 1], s) for s in np.linspace(-0.04, 0.02, 61))
    fitted_bw.append(bw)
    out_rows.append({"violin": name, "reproduced_by_rng": "yes" if rep else "no",
                     "figure_centre": f"{centre:.3f}", "sheet_mean": f"{v.mean():.3f}",
                     "figure_range": f"{lo:.3f}-{hi:.3f}", "sheet_range": f"{v.min():.3f}-{v.max():.3f}",
                     "shape_r": f"{r0:.3f}", "shape_r_shifted": f"{r1:.3f}", "best_shift": f"{sh:+.3f}"})
with open(HERE / "violin_comparison.csv", "w", newline="", encoding="utf-8") as fh:
    w = csv.DictWriter(fh, list(out_rows[0]))
    w.writeheader()
    w.writerows(out_rows)


def q(v, p):                                                  # quartiles as Prism computes them, (n+1)p
    v = np.sort(v)
    h = (len(v) + 1) * p - 1
    i = int(np.floor(h))
    return v[i] + (h - i) * (v[min(i + 1, len(v) - 1)] - v[i])


# 1. the sheet's violins drawn over the published ones
ov = Image.blend(panel, Image.new("RGB", panel.size, "white"), 0.45)
dr = ImageDraw.Draw(ov)
for c, v, bw in zip(centres, data, fitted_bw):
    _, _, _, (prof, stroke) = traced(c)
    hwmax = ((prof[:, 2] - prof[:, 1]) / 2).max() - stroke / 2
    grid = np.linspace(v.min(), v.max(), 400)
    hw = kde(v, bw, grid) * hwmax
    left = [(c - h, y0 - t / k) for t, h in zip(grid, hw)]
    right = [(c + h, y0 - t / k) for t, h in zip(grid, hw)]
    dr.line(left + right[::-1] + [left[0]], fill=(0, 90, 255), width=5)
    for p, wd in ((0.5, 9), (0.25, 4), (0.75, 4)):
        yy = y0 - q(v, p) / k
        dr.line([(c - hwmax * 0.9, yy), (c + hwmax * 0.9, yy)], fill=(0, 90, 255), width=wd)
ov.save(HERE / "violin_overlay.png")

# 2. the published panel above violins drawn from the sheet
fig, ax = plt.subplots(figsize=(9, 3.6), dpi=200)
for i, (name, v, bw, rep) in enumerate(zip(NAMES, data, fitted_bw, REPRODUCED)):
    grid = np.linspace(v.min(), v.max(), 300)
    d = kde(v, bw, grid) * 0.35
    ax.plot(np.r_[i - d, (i + d)[::-1], i - d[0]], np.r_[grid, grid[::-1], grid[0]],
            color="#e8413c" if name == "hi" else "#f7a040", lw=2)
    ax.plot([i - .3, i + .3], [np.median(v)] * 2, "k", lw=2)
    for p in (.25, .75):
        ax.plot([i - .22, i + .22], [q(v, p)] * 2, "k--", lw=.7)
    if not rep:
        ax.text(i, 0.005, "not RNG", ha="center", fontsize=7, color="gray")
ax.set_xticks(range(10))
ax.set_xticklabels(NAMES, rotation=40, ha="right")
ax.set_ylim(0, 0.3)
ax.set_yticks([0, .1, .2, .3])
ax.set_ylabel("perimeter/area")
ax.spines[["top", "right"]].set_visible(False)
ax.set_title('Drawn from the Source Data sheet "Fig. Sup. 9c" (kernel density violins, median and quartiles)', fontsize=8)
plt.tight_layout()
with tempfile.TemporaryDirectory() as td:
    plt.savefig(f"{td}/rec.png")
    rec = Image.open(f"{td}/rec.png").convert("RGB")
    rec.load()
plt.close()
top = panel.crop((300, 0, 2800, 1200))
top = top.resize((top.width // 2, top.height // 2))
both = Image.new("RGB", (max(top.width, rec.width), top.height + rec.height + 40), "white")
both.paste(top, (0, 30))
both.paste(rec, (0, top.height + 40))
ImageDraw.Draw(both).text((10, 5), "Published Supplementary Fig. 9c (raster image in the Supplementary Information PDF)", fill="black")
both.save(HERE / "violin_published_vs_regenerated.png")

for row in out_rows:
    print(row)
print("wrote violin_comparison.csv, violin_overlay.png, violin_published_vs_regenerated.png")
