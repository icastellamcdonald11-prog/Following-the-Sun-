source("config.R")  # repository paths; run scripts from the repository root
# =============================================================================
# si_figures.R: Supplementary figures redrawn in the manuscript style, replacing
# images carried over from the thesis (embedded titles, non-English text,
# inconsistent province names). No analysis is changed.
#
# Run from the project root:  Rscript paper/analysis/si_figures.R
#
#   figS_timeline.pdf              policy timeline (events transcribed from thesis Fig. 1.1)
#   figS_nea_added.pdf             annual additions, NEA (06_nea_capacity_figs.R)
#   figS_nea_cumulative.pdf        cumulative capacity, NEA (06_nea_capacity_figs.R)
#   figS_pvout_plants_map.pdf      PVOUT and plant locations
#   figS_validation.pdf            PVOUT vs utilization hours (10_pvout_validation_casestudy.R)
#   figS_premium_share_map.pdf     Premium share of capacity by province
#   figS_capacity_vs_premium.pdf   capacity vs Premium share by province
#   figS_quadrants_by_province.pdf quadrant shares, selected provinces
#   figS_growth_rank.pdf           growth vs change in rank (11b_siting_efficiency_1km.R, T4)
#   figS_rank_prepost.pdf          rank before and after Q2 2020 (11b_siting_efficiency_1km.R)
# Inputs: fig_cache/plants_quad.rds, fig_cache/grid_access.rds,
#         cache_1km/deploy_df_1km.rds, pvout_annual_10km.tif, china_basemap_bundle.rds
# =============================================================================
suppressPackageStartupMessages({
  library(ggplot2); library(dplyr); library(tidyr); library(scales); library(patchwork)
  library(ggrepel); library(sf); library(terra)
})
sf_use_s2(FALSE)
invisible(Sys.setlocale("LC_CTYPE", "en_US.UTF-8"))
P4  <- FTS_ROOT
P3  <- FTS_PROCESSED
setwd(P4)
OUT <- "outputs/figures/si"

# ----------------------------------------------------------------- style ----
OI_BLUE <- "#0072B2"; OI_ORANGE <- "#E69F00"; OI_GREEN <- "#009E73"; OI_BROWN <- "#9A4200"
GREY_DARK <- "#3B3B3B"; GREY <- "#7A7A7A"; GREY_LITE <- "#C8C8C8"
QUAD_LEVELS <- c("Premium", "Stranded", "Grid-convenient", "Dominated")
QUAD_COLS <- c(Premium = "#0060A0", Stranded = "#7FC7EF",
               `Grid-convenient` = "#F2C166", Dominated = "#9A4200")
PROV_EN <- c(Neimenggu = "Inner Mongolia", Xizang = "Tibet", Aomen = "Macao",
             HongKong = "Hong Kong")
en <- function(x) ifelse(x %in% names(PROV_EN), PROV_EN[x], x)
th <- theme_classic(base_size = 7, base_family = "Helvetica") +
  theme(text = element_text(colour = "black"), axis.text = element_text(colour = "black", size = 7),
        axis.title = element_text(size = 7.5), axis.line = element_line(linewidth = 0.25),
        axis.ticks = element_line(linewidth = 0.25), legend.position = "bottom",
        legend.title = element_text(size = 7), legend.text = element_text(size = 7),
        legend.key.size = unit(9, "pt"), legend.margin = margin(0, 0, 0, 0))
th_map <- th + theme(axis.line = element_blank(), axis.text = element_blank(),
                     axis.ticks = element_blank(), axis.title = element_blank())
lab_pvout <- expression("PVOUT (kWh kWp"^-1*" yr"^-1*")")
save <- function(p, f, h, w = 183) {
  ggsave(file.path(OUT, f), p, device = grDevices::pdf, width = w, height = h, units = "mm",
         useDingbats = FALSE)
  cat("wrote", f, "\n")
}

# ------------------------------------------------------------------ data ----
plants  <- readRDS("fig_cache/plants_quad.rds")
grid_df <- readRDS("fig_cache/grid_access.rds")
plants$quadrant <- factor(plants$quadrant, levels = QUAD_LEVELS)
basemap <- suppressWarnings(readRDS(file.path(P3, "china_basemap_bundle.rds")))
provs   <- basemap$china_provinces[, c("name", "geometry")]
CRS_CN  <- "+proj=aea +lat_1=25 +lat_2=47 +lat_0=0 +lon_0=105 +datum=WGS84 +units=m"
pr  <- st_transform(provs, CRS_CN)
nat <- st_transform(basemap$china_nation, CRS_CN)
ndl <- st_transform(basemap$nine_dotted_line, CRS_CN)

# National map with a South China Sea inset (layout of main-text Fig. 5).
china_map <- function(layers, fill_scale, fill_scale_inset = fill_scale) {
  box <- function(b) st_bbox(st_transform(st_segmentize(st_as_sfc(st_bbox(b, crs = 4326)), 0.5), CRS_CN))
  lim <- st_bbox(nat)
  lim[["ymin"]] <- box(c(xmin = 105, ymin = 17.8, xmax = 112, ymax = 25))[["ymin"]]
  lim[["xmax"]] <- lim[["xmax"]] + 0.10 * (lim[["xmax"]] - lim[["xmin"]])
  scs <- box(c(xmin = 106, ymin = 3, xmax = 123, ymax = 24))
  outline <- list(geom_sf(data = pr, fill = NA, colour = "white", linewidth = 0.15),
                  geom_sf(data = nat, fill = NA, colour = GREY_DARK, linewidth = 0.4),
                  geom_sf(data = ndl, colour = GREY_DARK, linewidth = 0.4))
  main <- ggplot() + layers$below + outline + layers$above + fill_scale +
    coord_sf(crs = CRS_CN, datum = NA, expand = FALSE,
             xlim = lim[c("xmin", "xmax")], ylim = lim[c("ymin", "ymax")]) + th_map
  inset <- ggplot() + layers$below + outline + layers$above + fill_scale_inset +
    coord_sf(crs = CRS_CN, datum = NA, expand = FALSE,
             xlim = scs[c("xmin", "xmax")], ylim = scs[c("ymin", "ymax")]) +
    th_map + theme(legend.position = "none", plot.margin = margin(0, 0, 0, 0),
                   panel.border = element_rect(fill = NA, colour = GREY_DARK, linewidth = 0.25),
                   panel.background = element_rect(fill = "white", colour = NA))
  main + inset_element(inset, left = 0.845, bottom = 0.0, right = 1.0, top = 0.30,
                       align_to = "panel")
}

# ============================================================== timeline ====
# Events and dates transcribed from the thesis timeline (Fig. 1.1).
ev <- tribble(
  ~track,   ~t,      ~label,                               ~side, ~lvl,
  "Policy", 2009.50, "Golden Sun\nprogramme",                1,    1,
  "Policy", 2011.60, "FIT launched\n(Aug 2011)",            -1,    1,
  "Policy", 2013.50, "FIT\ndegression",                      1,    1,
  "Policy", 2018.50, "531: FIT cap\nand subsidy cut",       -1,    1,
  "Policy", 2020.75, "Dual-carbon\nannouncement",            1,    1,
  "Policy", 2021.50, "RPS\nbinding",                        -1,    1,
  "Policy", 2022.10, "Desert base\nprojects",                1,    2,
  "Policy", 2022.60, "Central subsidy\nsunset",             -1,    2,
  "Policy", 2023.60, "FIT phase-out and\nmarket reform",     1,    1,
  "Market", 2015.30, "Curtailment\nquota (NW)",             -1,    1,
  "Market", 2018.30, "Grid-parity\npilots",                 -1,    1,
  "Grid",   2015.70, "NW curtailment\ncrisis",              -1,    1,
  "Grid",   2017.50, "Spot market\npilots (8 prov.)",        1,    1,
  "Grid",   2020.30, "UHV expansion\n(Qinghai-Henan)",      -1,    1,
  "Grid",   2024.20, "Spot market\nnational rules",          1,    1)
tracks <- c(Policy = 4.1, Market = 2.3, Grid = 1)
tcol   <- c(Policy = OI_BLUE, Market = OI_GREEN, Grid = OI_BROWN)
ev$y  <- tracks[ev$track]
ev$yl <- ev$y + ev$side * (0.40 + 0.42 * (ev$lvl - 1))   # label height; level 2 clears level 1
eras <- tribble(~x0, ~x1, ~name,
                2009, 2013, "Golden\nsubsidy era",
                2013, 2017, "Rapid\nexpansion",
                2017, 2019, "Constraint\nand 531",
                2019, 2021, "Grid-parity\npivot",
                2021, 2026, "Dual-carbon\nboom")
eras$shade <- rep(c("a", "b"), length.out = nrow(eras))
p_tl <- ggplot() +
  geom_rect(data = eras, aes(xmin = x0, xmax = x1, ymin = 0.3, ymax = 5.35, fill = shade),
            show.legend = FALSE) +
  scale_fill_manual(values = c(a = "grey96", b = "grey90")) +
  geom_text(data = eras, aes((x0 + x1) / 2, 5.65, label = name), size = 2.5, fontface = "bold",
            lineheight = 0.9, family = "Helvetica") +
  geom_hline(yintercept = c(1.72, 3.05), colour = "white", linewidth = 0.8) +
  geom_segment(data = ev, aes(x = t, xend = t, y = y + side * 0.17, yend = yl, colour = track),
               linewidth = 0.25) +
  geom_segment(data = ev, aes(x = t, xend = t, y = y - 0.17, yend = y + 0.17, colour = track),
               linewidth = 1.6, lineend = "round") +
  geom_label(data = ev, aes(t, yl, label = label, colour = track), size = 2.1,
             lineheight = 0.9, linewidth = 0.2, label.padding = unit(1.5, "pt"),
             fill = "white", family = "Helvetica") +
  scale_colour_manual(values = tcol, guide = "none") +
  scale_x_continuous(breaks = 2009:2026, limits = c(2008.6, 2026.4), expand = c(0, 0)) +
  scale_y_continuous(breaks = tracks, labels = names(tracks), limits = c(0.3, 5.95),
                     expand = c(0, 0)) +
  labs(x = NULL, y = NULL) + th +
  theme(axis.line.y = element_blank(), axis.ticks.y = element_blank(),
        axis.text.y = element_text(face = "bold", size = 7.5))
save(p_tl, "figS_timeline.pdf", 105)

# ============================================================ NEA series ====
# National Energy Administration press releases (Supplementary Table S5).
nea <- tribble(
  ~year, ~upv_added, ~dpv_added, ~total_added, ~upv_cum, ~dpv_cum, ~total_cum,
  2017,      33.62,      19.44,        53.06,   100.59,    26.66,      130,
  2018,      23.32,      20.95,        44.26,   123.84,    50.61,      174,
  2019,      17.91,      12.20,        30.11,   141.75,    62.81,      204,
  2020,      32.86,      15.52,        48.20,   172.10,    81.17,      253,
  2021,      25.60,      29.28,        54.88,   203.00,   110.45,      306,
  2022,      36.30,      51.11,        87.41,   239.20,   154.10,      393,
  2023,     120.00,      96.28,       216.30,   354.48,   254.43,   608.91,
  2024,     159.00,     120.00,       279.00,   511.00,   370.00,      881,
  2025,     164.00,     153.00,       317.00,   670.00,   530.00,     1200)
DUAL_CARBON_X <- 2020 + 9 / 12   # announcement of 22 September 2020
SEG <- c("Total", "Utility-scale", "Distributed")
nea_plot <- function(cols, ylab) {
  d <- nea |> select(year, all_of(cols)) |> setNames(c("year", SEG)) |>
    pivot_longer(-year, names_to = "segment", values_to = "gw") |>
    mutate(segment = factor(segment, levels = SEG))
  ggplot(d, aes(year, gw, colour = segment, linetype = segment, shape = segment)) +
    geom_vline(xintercept = DUAL_CARBON_X, linetype = "dotted", colour = GREY, linewidth = 0.3) +
    annotate("text", x = DUAL_CARBON_X - 0.08, y = max(d$gw), hjust = 1, vjust = 1, size = 2.3,
             colour = GREY_DARK, label = "Dual-carbon goals\nannounced", lineheight = 0.9) +
    geom_line(linewidth = 0.5) + geom_point(size = 1.5, fill = "white") +
    scale_colour_manual(values = setNames(c("black", OI_BLUE, OI_ORANGE), SEG), name = NULL) +
    scale_linetype_manual(values = setNames(c("solid", "longdash", "dotted"), SEG), name = NULL) +
    scale_shape_manual(values = setNames(c(16, 24, 22), SEG), name = NULL) +
    scale_x_continuous(breaks = 2017:2025) + scale_y_continuous(labels = comma) +
    labs(x = "Year", y = ylab) + th + theme(legend.key.width = unit(26, "pt"))
}
save(nea_plot(c("total_added", "upv_added", "dpv_added"), "Capacity added (GW)"),
     "figS_nea_added.pdf", 80)
save(nea_plot(c("total_cum", "upv_cum", "dpv_cum"), "Cumulative capacity (GW)"),
     "figS_nea_cumulative.pdf", 80)

# ======================================================= PVOUT and plants ====
pvr <- rast(file.path(P3, "pvout_annual_10km.tif"))
pv_cn <- project(pvr, CRS_CN, method = "bilinear", res = 10000)
pv_df <- as.data.frame(pv_cn, xy = TRUE, na.rm = TRUE); names(pv_df)[3] <- "pvout"
pts <- st_transform(st_as_sf(plants, coords = c("lon", "lat"), crs = 4326), CRS_CN)
pt_layer <- geom_sf(data = pts, colour = "black", size = 0.12, shape = 16, alpha = 0.6)
p_map <- china_map(
  list(below = list(geom_sf(data = pr, fill = "grey92", colour = NA),
                    geom_raster(data = pv_df, aes(x, y, fill = pvout))),
       above = list(pt_layer)),
  scale_fill_viridis_c(option = "cividis", limits = c(800, 2200), oob = squish, name = lab_pvout,
                       guide = guide_colourbar(barwidth = unit(45, "mm"), barheight = unit(2.5, "mm"),
                                               title.position = "left", title.vjust = 0.9,
                                               theme = theme(legend.title = element_text(margin = margin(r = 8))))),
  scale_fill_viridis_c(option = "cividis", limits = c(800, 2200), oob = squish, guide = "none"))
save(p_map, "figS_pvout_plants_map.pdf", 140)

# ============================================================ validation ====
# Provincial utilization hours, 2018: National Energy Administration monitoring
# report for 2018; flag = curtailment above 10% in 2017-2018.
hours <- tribble(~prov, ~hours, ~high_curt,
  "Qinghai", 1461, FALSE, "Neimenggu", 1587, FALSE, "Heilongjiang", 1311, FALSE,
  "Shaanxi", 1316, FALSE, "Jilin", 1283, FALSE, "Ningxia", 1376, TRUE,
  "Hebei", 1372, FALSE, "Shanxi", 1355, FALSE, "Liaoning", 1207, FALSE,
  "Gansu", 1264, TRUE, "Xinjiang", 1285, TRUE, "Jiangsu", 1050, FALSE)
pv_prov <- grid_df |> filter(feasible, is.finite(pvout_annual)) |> group_by(prov) |>
  summarise(pvout = mean(pvout_annual))
val <- inner_join(hours, pv_prov, by = "prov") |>
  mutate(group = ifelse(high_curt, "High curtailment (above 10%, 2017-2018)", "Other provinces"))
stopifnot(nrow(val) == 12)
fit <- lm(hours ~ pvout, data = filter(val, !high_curt))
cat(sprintf("Validation: R2 = %.3f excluding high-curtailment provinces; %.3f for all\n",
            summary(fit)$r.squared, summary(lm(hours ~ pvout, val))$r.squared))
p_val <- ggplot(val, aes(pvout, hours)) +
  geom_smooth(data = filter(val, !high_curt), method = "lm", formula = y ~ x, colour = "black",
              fill = "grey85", linewidth = 0.4) +
  geom_point(aes(colour = group, shape = group), size = 2) +
  geom_text_repel(aes(label = en(prov)), size = 2.3, seed = 2, segment.size = 0.2) +
  scale_colour_manual(values = c(OI_ORANGE, OI_BLUE), name = NULL) +
  scale_shape_manual(values = c(17, 16), name = NULL) +
  scale_x_continuous(labels = comma) + scale_y_continuous(labels = comma) +
  labs(x = expression("Provincial mean PVOUT of feasible land (kWh kWp"^-1*" yr"^-1*")"),
       y = "Utilization hours, 2018 (h)") + th
save(p_val, "figS_validation.pdf", 95)

# ================================================== quadrants by province ====
qp <- plants |> group_by(prov, quadrant, .drop = FALSE) |>
  summarise(mw = sum(cap_mw), .groups = "drop") |> group_by(prov) |>
  mutate(gw = sum(mw) / 1e3, share = 100 * mw / sum(mw)) |> ungroup()
ps <- qp |> select(prov, quadrant, share, gw) |> pivot_wider(names_from = quadrant, values_from = share) |>
  mutate(above = Premium + Stranded, name = en(prov))
cat("Premium share (%), largest fleets:\n")
print(as.data.frame(ps |> arrange(desc(gw)) |> head(8) |>
                      transmute(name, gw = round(gw, 1), Premium = round(Premium, 1),
                                Stranded = round(Stranded, 1), Dominated = round(Dominated, 1))))

# Premium share map
pm <- left_join(pr, ps[, c("prov", "Premium")], by = c("name" = "prov"))
p_pm <- china_map(
  list(below = list(geom_sf(data = pm, aes(fill = Premium), colour = NA)), above = list()),
  scale_fill_distiller(palette = "Blues", direction = 1, limits = c(0, 100), na.value = "grey88",
                       name = "Premium share of capacity (%)",
                       guide = guide_colourbar(barwidth = unit(45, "mm"), barheight = unit(2.5, "mm"),
                                               title.position = "left", title.vjust = 0.9,
                                               theme = theme(legend.title = element_text(margin = margin(r = 8))))),
  scale_fill_distiller(palette = "Blues", direction = 1, limits = c(0, 100), na.value = "grey88",
                       guide = "none"))
save(p_pm, "figS_premium_share_map.pdf", 140)

# Capacity against Premium share
p_cp <- ggplot(ps, aes(Premium, gw)) +
  geom_vline(xintercept = 50, linetype = "dashed", colour = GREY, linewidth = 0.3) +
  geom_point(aes(size = gw, fill = above), shape = 21, colour = "black", stroke = 0.2) +
  geom_text_repel(data = filter(ps, gw >= 3), aes(label = name), size = 2.2, seed = 4,
                  segment.size = 0.2, max.overlaps = 40, min.segment.length = 0.3,
                  box.padding = 0.35) +
  scale_fill_distiller(palette = "Blues", direction = 1, limits = c(0, 100),
                       name = "Capacity above the\nresource median (%)") +
  scale_size_area(max_size = 7, guide = "none") +
  scale_x_continuous(limits = c(0, 100)) +
  labs(x = "Share of provincial capacity in the Premium quadrant (%)",
       y = "Installed capacity (GW)") + th +
  theme(legend.position = "right", legend.key.height = unit(14, "pt"))
save(p_cp, "figS_capacity_vs_premium.pdf", 100)

# Quadrant shares: the provinces selected in the thesis figure, and the rest
sel <- c("Xinjiang", "Xizang", "Qinghai", "Ningxia", "Jiangsu", "Neimenggu", "Hebei", "Gansu")
qs <- plants |> mutate(g = ifelse(prov %in% sel, en(prov), "Other provinces")) |>
  group_by(g, quadrant, .drop = FALSE) |> summarise(mw = sum(cap_mw), .groups = "drop") |>
  group_by(g) |> mutate(gw = sum(mw) / 1e3, share = 100 * mw / sum(mw)) |> ungroup()
ord <- qs |> filter(quadrant == "Premium") |> arrange(share) |> pull(g)
qs$g <- factor(qs$g, levels = ord)
p_qs <- ggplot(qs, aes(share, g, fill = quadrant)) +
  geom_col(width = 0.7, position = position_stack(reverse = TRUE)) +
  geom_text(data = distinct(qs, g, gw), aes(x = 101.5, y = g, label = sprintf("%.1f GW", gw)),
            inherit.aes = FALSE, hjust = 0, size = 2.3) +
  scale_fill_manual(values = QUAD_COLS, name = NULL) +
  scale_x_continuous(limits = c(0, 112), breaks = seq(0, 100, 25), expand = c(0, 0)) +
  labs(x = "Share of installed capacity (%)", y = NULL) + th
save(p_qs, "figS_quadrants_by_province.pdf", 85)

# ============================================== growth and rank (1 km) ====
d1 <- readRDS("cache_1km/deploy_df_1km.rds")
pp <- d1 |> filter(is.finite(pct_rank_1km)) |> group_by(prov_name, post2020) |>
  summarise(rank = weighted.mean(pct_rank_1km, cap_mw), gw = sum(cap_mw) / 1e3, .groups = "drop") |>
  pivot_wider(names_from = post2020, values_from = c(rank, gw)) |>
  filter(!is.na(rank_0), !is.na(rank_1)) |>
  mutate(delta = rank_1 - rank_0, log_growth = log(gw_1 / gw_0), total = gw_0 + gw_1,
         name = en(prov_name),
         dir = ifelse(delta >= 0, "Rank rose after Q2 2020", "Rank fell after Q2 2020"))
m_w <- lm(delta ~ log_growth, pp, weights = total)
cat(sprintf("Growth vs rank (1 km, %d provinces): capacity-weighted b = %.3f, R2 = %.3f, p = %.3f\n",
            nrow(pp), coef(m_w)[2], summary(m_w)$r.squared, summary(m_w)$coefficients[2, 4]))
m_u <- lm(delta ~ log_growth, pp)
cat(sprintf("  unweighted: b = %.3f, R2 = %.3f, p = %.3f\n", coef(m_u)[2], summary(m_u)$r.squared,
            summary(m_u)$coefficients[2, 4]))
cat(sprintf("Capacity-weighted mean rank: %.1f before, %.1f after\n",
            weighted.mean(d1$pct_rank_1km[d1$post2020 == 0], d1$cap_mw[d1$post2020 == 0], na.rm = TRUE),
            weighted.mean(d1$pct_rank_1km[d1$post2020 == 1], d1$cap_mw[d1$post2020 == 1], na.rm = TRUE)))
DIRC <- c("Rank rose after Q2 2020" = OI_BLUE, "Rank fell after Q2 2020" = OI_ORANGE)
p_gr <- ggplot(pp, aes(log_growth, delta)) +
  geom_hline(yintercept = 0, colour = GREY, linewidth = 0.3) +
  geom_smooth(method = "lm", mapping = aes(weight = total), formula = y ~ x, colour = "black",
              fill = "grey85", linewidth = 0.4) +
  geom_point(aes(size = total, fill = dir), shape = 21, colour = "white", stroke = 0.2) +
  geom_text_repel(aes(label = name), size = 2.3, seed = 3, segment.size = 0.2, max.overlaps = 40) +
  scale_fill_manual(values = DIRC, name = NULL,
                    guide = guide_legend(override.aes = list(size = 3))) +
  scale_size_area(max_size = 7, guide = "none") +
  labs(x = "log(capacity added from Q2 2020 / capacity before Q2 2020)",
       y = "Change in capacity-weighted mean\nwithin-province rank (percentile points)") + th
save(p_gr, "figS_growth_rank.pdf", 100)

top <- pp |> arrange(desc(total)) |> head(25)
top$name <- factor(top$name, levels = top$name[order(top$delta)])
cat("Largest falls in rank:", paste(sprintf("%s %.1f", levels(top$name)[1:4], sort(top$delta)[1:4]),
                                   collapse = "; "), "\n")
p_rk <- ggplot(top) +
  geom_vline(xintercept = 50, linetype = "dotted", colour = GREY, linewidth = 0.3) +
  geom_segment(aes(x = rank_0, xend = rank_1, y = name, yend = name, colour = dir),
               arrow = arrow(length = unit(1.3, "mm"), type = "closed"), linewidth = 0.5) +
  geom_point(aes(rank_0, name), shape = 21, fill = "white", colour = GREY_DARK, size = 1.4,
             stroke = 0.3) +
  scale_colour_manual(values = DIRC, name = NULL) +
  scale_x_continuous(breaks = seq(0, 100, 10)) +
  labs(x = "Capacity-weighted mean within-province PVOUT rank (percentile)", y = NULL) + th
save(p_rk, "figS_rank_prepost.pdf", 110)
