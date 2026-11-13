"""Transcribe the sheet 'Fig. Sup. 9c' of the paper's Source Data workbook into gelma_perimeter_area.csv.

Reads sources/41467_2024_50072_MOESM4_ESM.xlsx (the workbook from the paper's supplementary files,
kept locally, not committed). Every row and column of the sheet is kept; the column names are the
paper's own two header rows joined (row 3: 'lo-GelMA' / 'hi-GelMA', merged across E:L; row 4: the
treatment), the first column is the row label ('cell# 1' ... 'cell# 100').
"""
import csv
from pathlib import Path

import openpyxl

HERE = Path(__file__).resolve().parent
wb = openpyxl.load_workbook(HERE / "sources" / "41467_2024_50072_MOESM4_ESM.xlsx", data_only=True)
ws = wb["Fig. Sup. 9c"]

# row 3 holds the group label in C, D and E (E3:L3 is merged and applies to E..L); row 4 the treatment
group = {3: "lo-GelMA", 4: "hi-GelMA"}
names = ["cell"]
for c in range(3, 13):
    g = group.get(c, "lo-GelMA")
    t = str(ws.cell(4, c).value).replace("\n", " ")
    names.append(f"{g} {t}")

with open(HERE / "gelma_perimeter_area.csv", "w", newline="", encoding="utf-8") as f:
    w = csv.writer(f)
    w.writerow(names)
    for r in range(5, 105):
        w.writerow([ws.cell(r, 2).value] + [repr(float(ws.cell(r, c).value)) for c in range(3, 13)])
print(f"wrote gelma_perimeter_area.csv: {len(names) - 1} columns x 100 rows")
