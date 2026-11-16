source("config.R")  # repository paths; run scripts from the repository root
# =============================================================================
# rank_regressions.R: within-province rank (Methods eq. 8), the province
# fixed-effects model (eq. 13) and the deployment-speed regression (eq. 14),
# all on one rank definition.
#
# Run from the project root:  Rscript paper/analysis/rank_regressions.R
#
# Rank: R_ip = 100 x ECDF of PVOUT over the feasible 10 km cells of province p,
# evaluated at the plant's PVOUT (as in 11_siting_efficiency_regression.R).
# Post-2020: commissioned in Q2 2020 or later.
# Outputs: paper/analysis/rank_regressions.csv (statistics) and
#          paper/analysis/rank_by_province.csv (used by si_figures.R)
# =============================================================================
suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(fixest) })

p <- readRDS("fig_cache/plants_quad.rds")
g <- readRDS("fig_cache/grid_access.rds")
g <- g[g$feasible & is.finite(g$pvout_annual), ]

ecdfs <- lapply(split(g$pvout_annual, g$prov), ecdf)
p$rank <- mapply(function(v, pr) ecdfs[[pr]](v) * 100, p$pvout, p$prov)
stopifnot(!anyNA(p$rank))
yr <- as.integer(substr(p$year_quarter, 1, 4)); qt <- as.integer(substr(p$year_quarter, 6, 6))
p$post   <- !(yr < 2020 | (yr == 2020 & qt == 1))
p$year_c <- yr - 2020

# ---- fixed-effects model (eq. 13) --------------------------------------------
fe <- feols(rank ~ post + year_c | prov, data = p, weights = ~cap_mw, cluster = ~prov)
ct <- coeftable(fe)
mean_pre  <- weighted.mean(p$rank[!p$post], p$cap_mw[!p$post])
mean_post <- weighted.mean(p$rank[p$post],  p$cap_mw[p$post])

# ---- deployment-speed regression (eq. 14) ------------------------------------
prov <- p |> group_by(prov, post) |>
  summarise(rank = weighted.mean(rank, cap_mw), gw = sum(cap_mw) / 1e3, .groups = "drop") |>
  mutate(post = ifelse(post, "post", "pre")) |>
  pivot_wider(names_from = post, values_from = c(rank, gw)) |>
  filter(!is.na(rank_pre), !is.na(rank_post)) |>
  mutate(delta_rank = rank_post - rank_pre, log_growth = log(gw_post / gw_pre),
         total_gw = gw_pre + gw_post) |> arrange(delta_rank)
ols <- lm(delta_rank ~ log_growth, prov)
wls <- lm(delta_rank ~ log_growth, prov, weights = total_gw)
st <- function(m) c(coef(m)[[2]], summary(m)$coefficients[2, 2], summary(m)$r.squared,
                    summary(m)$coefficients[2, 4])

out <- data.frame(
  quantity = c("FE beta post-2020", "FE s.e.", "FE p", "mean rank pre", "mean rank post",
               "speed OLS b", "speed OLS s.e.", "speed OLS R2", "speed OLS p",
               "speed WLS b", "speed WLS s.e.", "speed WLS R2", "speed WLS p", "provinces"),
  value = c(ct["postTRUE", 1], ct["postTRUE", 2], ct["postTRUE", 4], mean_pre, mean_post,
            st(ols), st(wls), nrow(prov)))
out$value <- signif(out$value, 4)
write.csv(out, "outputs/analysis/rank_regressions.csv", row.names = FALSE)
write.csv(prov, "outputs/analysis/rank_by_province.csv", row.names = FALSE)
print(out, row.names = FALSE)
cat("\nLargest falls among the 25 largest provincial fleets:\n")
print(as.data.frame(prov |> slice_max(total_gw, n = 25) |> arrange(delta_rank) |> head(5) |>
                      transmute(prov, pre = round(rank_pre, 1), post = round(rank_post, 1),
                                change = round(delta_rank, 1))))
