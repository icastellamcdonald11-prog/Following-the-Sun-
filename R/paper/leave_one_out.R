source("config.R")  # repository paths; run scripts from the repository root
# =============================================================================
# leave_one_out.R: leave-one-province-out test of the post-2020 dip
# (Supplementary Note 7, Supplementary Table S9)
#
# Run from the project root:  Rscript paper/analysis/leave_one_out.R
#
# Series: capacity-weighted PVOUT of the cumulative installed fleet by quarter,
# as in Fig. 3a and paper/analysis/foregone_generation.R. For the full sample
# and for each province excluded in turn:
#   q2_2020   value at Q2 2020
#   minimum   lowest value from Q2 2020 to Q2 2024, and its quarter
#   fall      q2_2020 - minimum          (lower bound of the dip in Methods)
#   q2_2024   value at Q2 2024
#   recovery  q2_2024 - minimum
# Output: paper/analysis/leave_one_out.csv
# =============================================================================

p <- readRDS("fig_cache/plants_quad.rds")
qs <- sort(unique(p$year_quarter))
en <- function(x) ifelse(x == "Neimenggu", "Inner Mongolia", ifelse(x == "Xizang", "Tibet", x))

one <- function(d, label) {
  s <- sapply(qs, function(q) { k <- d$year_quarter <= q; weighted.mean(d$pvout[k], d$cap_mw[k]) })
  post <- s[qs >= "2020Q2"]
  data.frame(excluded = label, gw = sum(d$cap_mw) / 1e3, q2_2020 = s[["2020Q2"]],
             minimum = min(post), min_quarter = names(post)[which.min(post)],
             fall = s[["2020Q2"]] - min(post), q2_2024 = s[["2024Q2"]],
             recovery = s[["2024Q2"]] - min(post))
}
out <- do.call(rbind, c(list(one(p, "None (full sample)")),
                        lapply(sort(unique(p$prov)), function(pr) one(p[p$prov != pr, ], en(pr)))))
num <- sapply(out, is.numeric); out[num] <- round(out[num], 1)
write.csv(out, "outputs/analysis/leave_one_out.csv", row.names = FALSE)

loo <- out[-1, ]
cat(sprintf("Full sample: fall %.1f to %s, recovery %.1f\n", out$fall[1], out$min_quarter[1], out$recovery[1]))
cat(sprintf("Excluding one province (n = %d): fall %.1f to %.1f; positive in %d; recovery %.1f to %.1f; positive in %d\n",
            nrow(loo), min(loo$fall), max(loo$fall), sum(loo$fall > 0),
            min(loo$recovery), max(loo$recovery), sum(loo$recovery > 0)))
cat(sprintf("Q2 2024 above Q2 2020 in %d of %d exclusions\n", sum(loo$q2_2024 > loo$q2_2020), nrow(loo)))
print(out[order(out$fall), ][c(1:4, (nrow(out) - 3):nrow(out)), ], row.names = FALSE)
sel <- c("None (full sample)", "Qinghai", "Guizhou", "Hubei", "Inner Mongolia", "Xinjiang")
print(out[match(sel, out$excluded), ], row.names = FALSE)
