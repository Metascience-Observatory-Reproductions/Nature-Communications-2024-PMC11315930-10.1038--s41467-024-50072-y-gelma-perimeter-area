"""Read the plotted violins of Supplementary Fig. 9c off the Supplementary Information PDF (optional step).

Input:  sources/41467_2024_50072_MOESM1_ESM.pdf  (Supplementary Information, page 12; open access, from
        https://pmc-oa-opendata.s3.amazonaws.com/PMC11315930.1/41467_2024_50072_MOESM1_ESM.pdf, md5 8f5c065da7ab889af36762641b67e062)
Needs:  pdftoppm (poppler), numpy, pillow.
Output: figure_readings.csv  -> per violin: the thick median line and the
        lowest / highest point of the outline, converted to the y-axis scale (0 to 0.3) from the tick marks.
Accuracy is about +/- 0.002 (one pixel at 400 dpi is 0.0008, the outline is 3-4 pixels thick).
"""
import csv
import subprocess
import tempfile
from pathlib import Path

import numpy as np
from PIL import Image

HERE = Path(__file__).resolve().parent
PDF = HERE / "sources" / "41467_2024_50072_MOESM1_ESM.pdf"
NAMES = ["lo", "hi", "CD18", "CD11c", "CD18+11c", "CD51", "CD11a", "CD11b", "Isotype", "Cytoch.D"]

with tempfile.TemporaryDirectory() as td:
    subprocess.run(["pdftoppm", "-f", "12", "-l", "12", "-r", "400", "-x", "1200", "-y", "880", "-W", "1300", "-H", "800",
                    "-png", str(PDF), f"{td}/crop"], check=True)
    im = np.array(Image.open(next(Path(td).glob("crop*.png"))).convert("RGB")).astype(int)

dark = im.sum(axis=2) < 200
r, g, b = im[..., 0], im[..., 1], im[..., 2]
colored = (r > 200) & (b < 140) & (g < 200) & (g > 40)          # orange or red outline pixels

# y axis: the vertical axis line, its tick marks at 0, 0.1, 0.2, 0.3
xa = int(np.argmax(dark.sum(axis=0)[200:400])) + 200
left = dark[:, xa - 25:xa - 8].sum(axis=1)
ticks = [y for y in range(im.shape[0]) if left[y] >= 12]
groups, cur = [], [ticks[0]]
for y in ticks[1:]:
    if y - cur[-1] <= 1:
        cur.append(y)
    else:
        groups.append(np.mean(cur))
        cur = [y]
groups.append(np.mean(cur))
assert len(groups) == 4, groups
y0, y3 = groups[3], groups[0]                                    # 0 and 0.3
val = lambda y: (y0 - y) / (y0 - y3) * 0.3

# category tick marks under the x axis
row = dark[490:500, :].sum(axis=0)
xs = [x for x in range(300, 1250) if row[x] >= 8]
centres, cur = [], [xs[0]]
for x in xs[1:]:
    if x - cur[-1] <= 2:
        cur.append(x)
    else:
        centres.append(int(round(np.mean(cur))))
        cur = [x]
centres.append(int(round(np.mean(cur))))
assert len(centres) == 10, centres

rows_out = []
for name, c in zip(NAMES, centres):
    ys = np.where(colored[:470, c - 60:c + 60].any(axis=1))[0]
    d = dark[:470, c - 45:c + 45].sum(axis=1)
    lines, cur = [], []
    for y in range(470):
        if d[y] >= 14:
            if cur and y - cur[-1] > 1:
                lines.append(cur)
                cur = []
            cur.append(y)
    if cur:
        lines.append(cur)
    thick = max(lines, key=len)                                  # the median is the thick line
    rows_out.append({"violin": name, "median": f"{val(np.mean(thick)):.4f}",
                     "lowest": f"{val(ys.max()):.4f}", "highest": f"{val(ys.min()):.4f}"})
with open(HERE / "figure_readings.csv", "w", newline="", encoding="utf-8") as f:
    w = csv.DictWriter(f, list(rows_out[0]))
    w.writeheader()
    w.writerows(rows_out)
print("wrote figure_readings.csv")
