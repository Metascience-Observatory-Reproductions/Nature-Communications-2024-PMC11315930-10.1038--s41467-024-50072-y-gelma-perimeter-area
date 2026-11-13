"""Regenerate values of PMC11315930 (sheet 'Fig. Sup. 9c') from R's set.seed(123); rnorm(), with NumPy only.

Paper: "Hydrogel crosslinking modulates macrophages, fibroblasts, and their communication, during
wound healing", Butenko et al., Nature Communications 15, 6820 (2024).
https://doi.org/10.1038/s41467-024-50072-y
Source data: 41467_2024_50072_MOESM4_ESM.xlsx, sheet 'Fig. Sup. 9c' ("perimeter/area all"), transcribed in
gelma_perimeter_area.csv (100 rows 'cell# 1' ... 'cell# 100', 10 columns).

The stream is R's default generator: set.seed(123), then one long rnorm(). R scrambles the seed, loads the
Mersenne Twister, and turns each normal from two uniforms by inversion (norm.type "Inversion"). This script
does all of that itself (R's RNG.c, norm_rand.c and qnorm.c, algorithm AS 241); NumPy's raw MT19937 only
supplies the 32-bit words. z[k] below is the k-th rnorm() draw counting from 0 (R's rnorm(n)[k + 1]).

Recipe (value = round(mean + sd * z[p], 3), p = stream positions of the 100 rows, in row order):
  column                         stream positions   mean     sd
  lo-GelMA Vehicle                 0 -  99          0.17667  0.03
  hi-GelMA Vehicle               100 - 199          0.0775   0.015
  lo-GelMA a-CD18                200 - 299          0.0725   0.0155
  (lo-GelMA a-CD11c)             300 - 399          not reproduced (the column is sorted in two runs)
  lo-GelMA a-CD18+ CD11c         400 - 499          0.0775   0.01
  lo-GelMA a-CD51                500 - 599          0.18464  0.03666
  lo-GelMA a-CD11a               600 - 699          0.18666  0.03
  lo-GelMA a-CD11b               700 - 799          0.16734  0.02934
  lo-GelMA Iso Ctrl              800 - 899          0.17966  0.03446
  (lo-GelMA CD)                  900 - 999 ?        not reproduced (the column is sorted in two runs)
The means and SDs are the roundest values that reproduce all 100 printed values of a column; each interval of
(mean, sd) that does so is small but not a single point, so they are not claimed to be the authors' numbers.

Run:  python replay.py   (needs only numpy; writes compare.csv; exits non-zero if any claimed cell differs)
"""

import csv
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
SEED = 123
DECIMALS = 3

# column, first stream position, mean, sd
BLOCKS = [
    ("lo-GelMA Vehicle", 0, 0.17667, 0.03),
    ("hi-GelMA Vehicle", 100, 0.0775, 0.015),
    ("lo-GelMA α-CD18", 200, 0.0725, 0.0155),
    ("lo-GelMA α-CD18+ CD11c", 400, 0.0775, 0.01),
    ("lo-GelMA α-CD51", 500, 0.18464, 0.03666),
    ("lo-GelMA α-CD11a", 600, 0.18666, 0.03),
    ("lo-GelMA α-CD11b", 700, 0.16734, 0.02934),
    ("lo-GelMA Iso Ctrl", 800, 0.17966, 0.03446),
]


def r_unif(seed, n):
    """R: set.seed(seed); runif(n) as floats (Mersenne Twister, R's own seed scrambling)."""
    s = seed & 0xFFFFFFFF
    for _ in range(50):                                   # R: initial scrambling of the seed
        s = (69069 * s + 1) & 0xFFFFFFFF
    words = []
    for _ in range(625):                                  # R: 625 words, the first one is overwritten
        s = (69069 * s + 1) & 0xFFFFFFFF
        words.append(s)
    bg = np.random.MT19937()
    bg.state = {"bit_generator": "MT19937",
                "state": {"key": np.array(words[1:], dtype=np.uint32), "pos": 624}}   # R: dummy[0] = 624
    raw = bg.random_raw(n).astype(np.float64)
    u = raw * 2.3283064365386963e-10                      # R: MT_genrand() = genrand * 2^-32
    return np.clip(u, 0.5 * 2.328306437080797e-10, 1 - 0.5 * 2.328306437080797e-10)   # R: fixup()


def qnorm(p):
    """R's qnorm(p), lower tail, mean 0, sd 1 (Wichura's AS 241), vectorised."""
    p = np.asarray(p, dtype=np.float64)
    q = p - 0.5
    out = np.empty_like(p)
    c = np.abs(q) <= 0.425
    r = 0.180625 - q[c] * q[c]
    out[c] = q[c] * (((((((r * 2509.0809287301226727 + 33430.575583588128105) * r + 67265.770927008700853) * r
                         + 45921.953931549871457) * r + 13731.693765509461125) * r + 1971.5909503065514427) * r
                      + 133.14166789178437745) * r + 3.387132872796366608) / (
        ((((((r * 5226.495278852545925 + 28729.085735721942674) * r + 39307.89580009271061) * r
            + 21213.794301586595867) * r + 5394.1960214247511077) * r + 687.1870074920579083) * r
          + 42.313330701600911252) * r + 1.0)
    t = ~c
    r = np.where(q[t] < 0, p[t], 1.0 - p[t])
    r = np.sqrt(-np.log(r))
    val = np.empty_like(r)
    m = r <= 5.0
    a = r[m] - 1.6
    val[m] = (((((((a * 7.7454501427834140764e-4 + 0.0227238449892691845833) * a + 0.24178072517745061177) * a
                  + 1.27045825245236838258) * a + 3.64784832476320460504) * a + 5.7694972214606914055) * a
               + 4.6303378461565452959) * a + 1.42343711074968357734) / (
        ((((((a * 1.05075007164441684324e-9 + 5.475938084995344946e-4) * a + 0.0151986665636164571966) * a
            + 0.14810397642748007459) * a + 0.68976733498510000455) * a + 1.6763848301838038494) * a
          + 2.05319162663775882187) * a + 1.0)
    a = r[~m] - 5.0
    val[~m] = (((((((a * 2.01033439929228813265e-7 + 2.71155556874348757815e-5) * a + 0.0012426609473880784386) * a
                   + 0.026532189526576123093) * a + 0.29656057182850489123) * a + 1.7848265399172913358) * a
                + 5.4637849111641143699) * a + 6.6579046435011037772) / (
        ((((((a * 2.04426310338993978564e-15 + 1.4215117583164458887e-7) * a + 1.8463183175100546818e-5) * a
            + 7.868691311456132591e-4) * a + 0.0148753612908506148525) * a + 0.13692988092273580531) * a
          + 0.59983220655588793769) * a + 1.0)
    val = np.where(q[t] < 0, -val, val)
    out[t] = val
    return out


def r_rnorm(seed, n):
    """R: set.seed(seed); rnorm(n)  (norm.type 'Inversion': two uniforms per normal, BIG = 2^27)."""
    big = 134217728.0
    u = r_unif(seed, 2 * n)
    u1, u2 = u[0::2], u[1::2]
    return qnorm((np.floor(big * u1) + u2) / big)


def main():
    last = max(off for _, off, _, _ in BLOCKS) + 100
    z = r_rnorm(SEED, last)
    rows = list(csv.DictReader(open(HERE / "gelma_perimeter_area.csv", encoding="utf-8")))
    assert len(rows) == 100
    out = [{"cell": r["cell"]} for r in rows]
    ok = n = 0
    for col, off, mean, sd in BLOCKS:
        gen = mean + sd * z[off:off + 100]
        k = 0
        for i, r in enumerate(rows):
            pub = float(r[col])
            g = float(gen[i])
            hit = round(g, DECIMALS) == round(pub, DECIMALS)       # printed value = round(generated, 3)
            d = pub - g
            out[i][col + "_published"] = r[col]
            out[i][col + "_generated"] = repr(g)
            out[i][col + "_diff"] = "0" if d == 0 else f"{d:.2e}"
            k += hit
        print(f"{col}: {k} of {len(rows)} values reproduced (stream positions {off}-{off + 99}, "
              f"round({mean} + {sd} * z, {DECIMALS}))")
        ok += k
        n += len(rows)
    with open(HERE / "compare.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, list(out[0]))
        w.writeheader()
        w.writerows(out)
    print(f"\n{ok} of {n} values reproduced (8 of the 10 columns of the sheet; see README for the other two).")
    return 0 if ok == n else 1


if __name__ == "__main__":
    sys.exit(main())
