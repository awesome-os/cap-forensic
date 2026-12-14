# SPDX-License-Identifier: GPL-3.0-or-later
# Coverage summaries shared by dev/dtcov.R and its source-tree regression.
# Counts are LR+/LR- coverage, LR+/LR- missing intervals, then replicates.
dtcvr <- function(s) {
  n <- s[5L] - s[3:4]
  p <- s[1:2] / n
  list(p = p, mcse = sqrt(p * (1 - p) / n), n = n, miss = s[3:4])
}
