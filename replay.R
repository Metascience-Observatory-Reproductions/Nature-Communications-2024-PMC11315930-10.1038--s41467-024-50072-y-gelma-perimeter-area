# Regenerate values of PMC11315930 (sheet 'Fig. Sup. 9c') with base R: set.seed(123), then rnorm() in
# the order of the figure's violins. Same recipe as replay.py; exits non-zero on any mismatch.
# Needs gelma_perimeter_area.csv in the working directory.

pub <- read.csv("gelma_perimeter_area.csv", encoding = "UTF-8", check.names = FALSE, stringsAsFactors = FALSE)

set.seed(123)
gen <- list()
gen[["lo-GelMA Vehicle"]]          <- round(rnorm(100, 0.17667, 0.03), 3)     # positions   0-99
gen[["hi-GelMA Vehicle"]]          <- round(rnorm(100, 0.0775, 0.015), 3)     # positions 100-199
gen[["lo-GelMA α-CD18"]]           <- round(rnorm(100, 0.0725, 0.0155), 3)    # positions 200-299
junk <- rnorm(100)                                                            # positions 300-399: no column reproduces
gen[["lo-GelMA α-CD18+ CD11c"]]    <- round(rnorm(100, 0.0775, 0.01), 3)      # positions 400-499
gen[["lo-GelMA α-CD51"]]           <- round(rnorm(100, 0.18464, 0.03666), 3)  # positions 500-599
gen[["lo-GelMA α-CD11a"]]          <- round(rnorm(100, 0.18666, 0.03), 3)     # positions 600-699
gen[["lo-GelMA α-CD11b"]]          <- round(rnorm(100, 0.16734, 0.02934), 3)  # positions 700-799
gen[["lo-GelMA Iso Ctrl"]]         <- round(rnorm(100, 0.17966, 0.03446), 3)  # positions 800-899

ok <- 0; n <- 0
for (col in names(gen)) {
  k <- sum(abs(gen[[col]] - round(pub[[col]], 3)) < 1e-9)
  cat(sprintf("%s: %d of %d values reproduced in R\n", col, k, nrow(pub)))
  ok <- ok + k; n <- n + nrow(pub)
}
cat(sprintf("\n%d of %d values reproduced in R.\n", ok, n))
quit(status = if (ok == n) 0 else 1)
