# Use the Natural Earth outline with representative points or 10 km grid means.
# The maps omit administrative polygons and road centerlines.
source("R/00_setup.R")
source("R/functions_tables.R")
suppressPackageStartupMessages({
  library(sf); library(dplyr); library(readr); library(tidyr); library(ggplot2); library(rnaturalearth)
})

DIR_PD <- file.path(DIR_FIG, "public_domain"); dir.create(DIR_PD, recursive = TRUE, showWarnings = FALSE)
CELL_KM <- 10
SRC <- paste("Base outline: Natural Earth. Author-generated in R (sf, ggplot2, ggspatial).",
             "Projection UTM 51N (EPSG:32651).")
notes <- function(stem, ...) writeLines(paste(c(...), collapse = " "), file.path(DIR_PD, paste0(stem, "_notes.txt")))

norm_cluster <- function(x) { x <- tolower(gsub("[^a-z]", "", tolower(x)))
  c(highhigh = "High-High", hh = "High-High", lowlow = "Low-Low", ll = "Low-Low", highlow = "High-Low", hl = "High-Low", lowhigh = "Low-High", lh = "Low-High",
    notsignificant = "Not significant", ns = "Not significant", insignificant = "Not significant")[x] }

# Natural Earth base
land <- ne_countries(country = "Philippines", scale = "medium", returnclass = "sf") %>%
  st_transform(CRS_METRIC) %>% st_make_valid()
bb <- st_bbox(land)
pd_base <- function() {
  ggplot() +
    geom_sf(data = land, fill = "grey94", colour = "grey55", linewidth = 0.2) +
    map_extras(bb) +
    coord_sf(xlim = c(bb["xmin"], bb["xmax"]), ylim = c(bb["ymin"], bb["ymax"]), expand = FALSE, datum = NA) +
    theme_map()
}
LEG <- theme(legend.position = "inside", legend.position.inside = c(0.02, 0.55), legend.justification = c(0, 0.5),
             legend.background = element_rect(fill = "white", colour = NA))

# study values at representative coordinates
gpkg <- file.path(DIR_PROC, "barangay_analysis.gpkg")
gc <- attr(st_read(gpkg, query = "SELECT * FROM barangay_analysis LIMIT 1", quiet = TRUE), "sf_column")
bgy <- st_read(gpkg, query = sprintf(paste("SELECT Bgy_Code, dpov_1518_c4aw, pov2015_c4aw, iri_lw_2015s,",
                                           "c4aw_cell_2015, %s FROM barangay_analysis"), gc), quiet = TRUE)
if (is.na(st_crs(bgy)$epsg) || st_crs(bgy)$epsg != CRS_METRIC) bgy <- st_transform(bgy, CRS_METRIC)
pts <- st_sf(st_drop_geometry(bgy), geometry = suppressWarnings(st_point_on_surface(st_geometry(bgy))))
ids <- read_csv(file.path(DIR_DIAG, "analytical_sample_ids.csv"), show_col_types = FALSE)$Bgy_Code

# Average barangay values within each occupied grid cell.
lattice <- st_sf(cell = seq_along(st_make_grid(land, cellsize = CELL_KM * 1000)), st_make_grid(land, cellsize = CELL_KM * 1000))
lattice <- lattice[lengths(st_intersects(lattice, land)) > 0, ]
on_lattice <- function(p, value) {
  st_join(p, lattice, join = st_within) %>% st_drop_geometry() %>% filter(!is.na(cell)) %>%
    group_by(cell) %>% summarise(v = mean(.data[[value]], na.rm = TRUE), n = n(), .groups = "drop") %>%
    filter(is.finite(v)) %>% right_join(lattice, by = "cell") %>% filter(!is.na(v)) %>% st_sf()
}
qcut <- function(x, digits = 1) {
  br <- unname(quantile(x, seq(0, 1, 0.2), na.rm = TRUE))
  lab <- sprintf(paste0("%.", digits, "f to %.", digits, "f"), br[-length(br)], br[-1])
  lab[1] <- sprintf(paste0("≤ %.", digits, "f"), br[2])
  lab[length(lab)] <- sprintf(paste0("≥ %.", digits, "f"), br[length(br) - 1])
  list(br = br, lab = lab)
}

# Figure 2. Study area and 2015 secondary-road roughness category
cov_pts <- pts %>% filter(!is.na(iri_lw_2015s), iri_lw_2015s > 0) %>%
  mutate(cat = cut(iri_lw_2015s, c(-Inf, 3, 5, 7, Inf),
                   labels = c("good (1–3)", "fair (>3–5)", "poor (>5–7)", "bad (>7)")))
p2 <- pd_base() +
  geom_sf(data = cov_pts, aes(colour = cat), size = 0.5) +
  scale_colour_manual(name = "DPWH IRI category\n(barangay length-weighted,\nm/km)",
                      values = c("#1a9641", "#a6d96a", "#fdae61", "#d7191c"), drop = FALSE) +
  guides(colour = guide_legend(override.aes = list(size = 3))) +
  labs(title = "Study area and 2015 secondary-road roughness") + LEG
save_fig(p2, "Fig2_pd_study_area_iri", 7, 9, out_dir = DIR_PD)
notes("Fig2_pd_study_area_iri",
      sprintf("Figure 2. Study area and 2015 secondary-road roughness. Each mark is one of the %s barangays with a valid length-weighted IRI from the 2015 DPWH secondary-road survey, placed at its representative coordinate and shaded by the DPWH condition category (good 1-3, fair >3-5, poor >5-7, bad >7 m/km). Surveyed road centrelines are not drawn.", fmt_n(nrow(cov_pts))), SRC)

# Figure 3. Spatial coverage of the 2015 survey
cover <- pts %>% mutate(covered = !is.na(iri_lw_2015s) & iri_lw_2015s > 0)
cov_rate <- on_lattice(cover %>% mutate(cv = as.numeric(covered)), "cv") %>% mutate(pct = 100 * v)
p3 <- pd_base() +
  geom_sf(data = cov_rate, aes(fill = pct), colour = NA) +
  scale_fill_distiller(name = "Barangays covered by\nthe 2015 survey (%)", palette = "Blues", direction = 1, limits = c(0, 100)) +
  labs(title = sprintf("Spatial coverage of the 2015 secondary-road IRI survey (%d km lattice)", CELL_KM)) + LEG
save_fig(p3, "Fig3_pd_survey_coverage", 7, 9, out_dir = DIR_PD)
notes("Fig3_pd_survey_coverage",
      sprintf("Figure 3. Spatial coverage of the 2015 secondary-road IRI survey. Barangays are aggregated onto a %d km lattice constructed by the authors; each cell is shaded by the share of its barangays with a valid 2015 IRI. %s of %s barangays nationwide are covered.", CELL_KM, fmt_n(sum(cover$covered)), fmt_n(nrow(cover))), SRC)

# Figure 4. Change in estimated poverty incidence
dp <- pts %>% filter(!is.na(dpov_1518_c4aw)) %>% mutate(pp = 100 * dpov_1518_c4aw)
q4 <- qcut(dp$pp)
lat4 <- on_lattice(dp, "pp") %>% mutate(cls = cut(v, q4$br, include.lowest = TRUE, labels = q4$lab))
p4 <- pd_base() +
  geom_sf(data = lat4, aes(fill = cls), colour = NA) +
  scale_fill_brewer(palette = "RdBu", direction = -1,
                    name = "Change in estimated\npoverty incidence,\n2015–2018\n(quintiles, percentage\npoints)") +
  labs(title = "Change in estimated poverty incidence across Philippine barangays, 2015–2018") + LEG
save_fig(p4, "Fig4_pd_poverty_change", 7, 9, out_dir = DIR_PD)
notes("Fig4_pd_poverty_change",
      sprintf("Figure 4. Change in estimated poverty incidence, 2015-2018 (percentage points). The %s barangays with a common-support change are aggregated onto a %d km lattice constructed by the authors (%s cells carry data); cells are shaded by quintile of the mean change. Negative values (blue) are improvements. Poverty is the C4aw construction: ADB gridded estimates for both years area-weighted over the same barangay polygon by the authors. The distribution is concentrated (median %.1f pp, interquartile range %.1f to %.1f pp); the end classes are open because the extremes are isolated units where the independently modelled 2015 and 2018 surfaces disagree.",
              fmt_n(nrow(dp)), CELL_KM, fmt_n(nrow(lat4)), median(dp$pp), quantile(dp$pp, .25), quantile(dp$pp, .75)), SRC)

# Figure 5. Raster grid misalignment (no administrative polygons)
r15 <- terra::rast(F_POV[["2015"]]); r18 <- terra::rast(F_POV[["2018"]])
res15 <- terra::xres(r15); res18 <- terra::xres(r18)
o15 <- c(terra::xmin(r15), terra::ymin(r15)); o18 <- c(terra::xmin(r18), terra::ymin(r18))
w <- c(123.10, 123.40, 13.50, 13.75)                      # Camarines Sur window, display choice only
land4 <- ne_countries(country = "Philippines", scale = "medium", returnclass = "sf")
seqline <- function(lo, hi, o, r) o + r * (floor((lo - o) / r):ceiling((hi - o) / r))
pa <- ggplot() +
  geom_sf(data = land4, fill = "grey96", colour = "grey55", linewidth = 0.3) +
  geom_vline(xintercept = seqline(w[1], w[2], o15[1], res15), colour = "#2c7bb6", linewidth = 0.45) +
  geom_hline(yintercept = seqline(w[3], w[4], o15[2], res15), colour = "#2c7bb6", linewidth = 0.45) +
  geom_vline(xintercept = seqline(w[1], w[2], o18[1], res18), colour = "#d7191c", linewidth = 0.35, linetype = "dashed") +
  geom_hline(yintercept = seqline(w[3], w[4], o18[2], res18), colour = "#d7191c", linewidth = 0.35, linetype = "dashed") +
  coord_sf(xlim = w[1:2], ylim = w[3:4], expand = FALSE) +
  labs(title = "A. The 2012/2015 and 2018 poverty grids do not nest") +
  theme_paper(9) + theme(panel.grid = element_blank(), axis.title = element_blank(),
                         axis.text = element_text(size = 6, colour = "grey40"))
share <- st_drop_geometry(bgy) %>% filter(!is.na(c4aw_cell_2015)) %>% count(c4aw_cell_2015, name = "n_bgy")
pb <- ggplot(share, aes(x = pmin(n_bgy, 30))) +
  geom_histogram(binwidth = 1, fill = "#2c7bb6", colour = "white", linewidth = 0.2) +
  scale_x_continuous(breaks = c(1, 5, 10, 15, 20, 25, 30), labels = c("1", "5", "10", "15", "20", "25", "30+")) +
  labs(title = "B. Barangays sharing one 2015 poverty-grid cell",
       x = "Barangays per 2015 grid cell", y = "Number of cells") + theme_paper(9)
p5 <- panel_grid(list(pa, pb), ncol = 2)
save_fig(p5, "Fig5_pd_grid_misalignment", 11, 5.2, out_dir = DIR_PD)
notes("Fig5_pd_grid_misalignment",
      sprintf("Figure 5. Raster grid misalignment and change of support. (A) The 2012/2015 poverty grid (blue solid, %.6f degrees, about %.1f km at the equator) and the 2018 grid (red dashed, %.6f degrees, about %.1f km) over a window in Camarines Sur chosen for display only: the origins are offset, so no 2015 cell boundary coincides with a 2018 boundary. (B) How many barangays share a single 2015 grid cell across the national frame: median %d, 90th percentile %d, maximum %d. Administrative boundaries are deliberately not drawn; the change-of-support problem is quantified in panel B instead. Grid parameters read from the delivered rasters.",
              res15, res15 * 111.32, res18, res18 * 111.32,
              median(share$n_bgy), quantile(share$n_bgy, .9), max(share$n_bgy)),
      "Base outline: Natural Earth. Author-generated in R (sf, terra, ggplot2). Panel A in WGS 84 (EPSG:4326).")

# Figure 6. Poverty change and survey coverage
p6a <- p4 + labs(title = "A. Change in estimated poverty incidence, 2015–2018")
# Of the covered barangays, 169 lack complete data and 10 are queen isolates.
cover <- cover %>%
  mutate(status = factor(ifelse(!covered, "not",
                         ifelse(Bgy_Code %in% ids, "in_est", "excl")),
                         levels = c("in_est", "excl", "not")))
n_est <- sum(cover$status == "in_est"); n_excl <- sum(cover$status == "excl")
p6b <- pd_base() +
  geom_sf(data = cover %>% filter(status == "excl"), aes(colour = status), size = 0.5) +
  geom_sf(data = cover %>% filter(status == "in_est"), aes(colour = status), size = 0.35) +
  scale_colour_manual(name = "2015 road-survey coverage", drop = FALSE,
    values = c(in_est = "grey15", excl = "#d7191c", not = NA), breaks = c("in_est", "excl"),
    labels = c(in_est = sprintf("In the estimation sample (n = %s)", fmt_n(n_est)),
               excl = sprintf("Surveyed but excluded (n = %s)", fmt_n(n_excl)))) +
  guides(colour = guide_legend(override.aes = list(size = 3))) +
  labs(title = "B. 2015 road-survey coverage") + LEG
p6 <- panel_grid(list(p6a, p6b), ncol = 2)
save_fig(p6, "Fig6_pd_change_and_coverage", 12, 7.5, out_dir = DIR_PD)
notes("Fig6_pd_change_and_coverage",
      sprintf("Figure 6. Overall and covered barangays. (A) Change in estimated poverty incidence, 2015-2018, for the %s barangays with a common-support change, aggregated onto a %d km author-generated lattice and shaded by quintile; negative values (blue) are improvements. (B) The %s barangays covered by the 2015 secondary-road survey: %s enter the estimation sample (dark) and %s are surveyed but excluded (red), 169 for a missing outcome or covariate and 10 as queen-contiguity isolates. The remaining %s barangays of the national frame are not marked.",
              fmt_n(nrow(dp)), CELL_KM, fmt_n(n_est + n_excl), fmt_n(n_est), fmt_n(n_excl), fmt_n(sum(cover$status == "not"))), SRC)

# Figures A1 and A2. LISA cluster maps
lisa <- read_csv(file.path(DIR_DIAG, "lisa_barangay_results.csv"), show_col_types = FALSE) %>%
  mutate(cluster = norm_cluster(cluster))
samp_pts <- pts %>% filter(Bgy_Code %in% ids)
lisa_pd <- function(var, title, stem, figno) {
  d <- samp_pts %>% select(Bgy_Code) %>%
    left_join(lisa %>% filter(variable == var) %>% select(Bgy_Code, cluster), by = "Bgy_Code") %>%
    mutate(cluster = factor(ifelse(is.na(cluster), "Not significant", cluster), levels = names(COL_LISA)))
  cnt <- table(droplevels(d$cluster, exclude = NULL))
  keep <- names(COL_LISA)[names(COL_LISA) != "Outside sample"]
  cn <- table(factor(d$cluster, levels = keep))
  lab <- setNames(sprintf("%s (n = %s)", keep, fmt_n(as.integer(cn))), keep)
  ns  <- d %>% filter(cluster == "Not significant"); sg <- d %>% filter(cluster != "Not significant")
  p <- pd_base() +
    geom_sf(data = ns, aes(colour = cluster), size = 0.3) +
    geom_sf(data = sg, aes(colour = cluster), size = 1.9) +
    scale_colour_manual(name = NULL, values = COL_LISA[keep], labels = lab, drop = FALSE, limits = keep) +
    guides(colour = guide_legend(override.aes = list(size = 3))) + LEG
  save_fig(p, stem, 7, 9, out_dir = DIR_PD)
  notes(stem, sprintf("Figure %s. Local Moran (LISA) cluster map: %s, analytical sample (N = %s). Each mark is one barangay at its representative coordinate; significant units are drawn larger. Analytic local Moran, two-sided, Benjamini-Hochberg FDR < 0.05, under the queen contiguity weights of the main analysis. Colours follow the Anselin convention and counts are given in the legend.",
                      figno, title, fmt_n(nrow(d))), SRC)
}
lisa_pd("dpov_1518_c4aw", "change in poverty rate 2015–2018", "FigA1_pd_lisa_poverty_change", "A1")
lisa_pd("pov2015_c4aw", "poverty rate 2015", "FigA2_pd_lisa_poverty_level", "A2")

# Figure A3. SDM fitted values and residuals
fr <- read_csv(file.path(DIR_DIAG, "sdm_fitted_residuals.csv"), show_col_types = FALSE)
sdm_pts <- samp_pts %>% inner_join(fr %>% select(Bgy_Code, fitted_sdm, residual_sdm), by = "Bgy_Code")
stopifnot(nrow(sdm_pts) == length(ids))
panel_sdm <- function(v, name, title) {
  lim <- as.numeric(quantile(abs(sdm_pts[[v]]), 0.99, na.rm = TRUE))
  pd_base() +
    geom_sf(data = sdm_pts, aes(colour = .data[[v]]), size = 0.6) +
    scale_colour_gradient2(name = name, low = "#2c7bb6", mid = "white", high = "#d7191c", midpoint = 0,
                           limits = c(-lim, lim), oob = scales::squish) +
    labs(title = title) + LEG
}
pA3 <- panel_grid(list(panel_sdm("fitted_sdm", "Fitted change\nin poverty rate", "A. Fitted values"),
                       panel_sdm("residual_sdm", "SDM residual", "B. Residuals")), ncol = 2)
save_fig(pA3, "FigA3_pd_sdm_fitted_residual", 12, 7.5, out_dir = DIR_PD)
notes("FigA3_pd_sdm_fitted_residual",
      sprintf("Figure A3. Preferred spatial Durbin model, analytical sample (N = %s; queen contiguity, row-standardised). (A) Fitted change in poverty rate; (B) model residuals. Each mark is one barangay at its representative coordinate. Diverging scales centred at zero and truncated at the 99th percentile of the absolute value for display. Residual spatial-dependence diagnostics are reported with the model comparison in the main text.",
              fmt_n(nrow(sdm_pts))), SRC)

cat(sprintf("10_pd_basemap_figures.R complete: %d figures -> %s\n",
            length(list.files(DIR_PD, pattern = "[.]png$")), DIR_PD))
