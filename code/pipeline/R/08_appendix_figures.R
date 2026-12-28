# Draw fitted values, residuals and regional slopes. Stage 09 exports the appendix tables.
if (!exists("fmt_p")) source("R/00_setup.R")
source("R/functions_tables.R")

suppressPackageStartupMessages({
  library(sf)
  library(dplyr)
  library(readr)
  library(tibble)
  library(ggplot2)
})

dir.create(DIR_TAB, recursive = TRUE, showWarnings = FALSE)
dir.create(DIR_FIG, recursive = TRUE, showWarnings = FALSE)

rt <- function(f) read_csv(file.path(DIR_TAB, f), show_col_types = FALSE, progress = FALSE)
rd <- function(f) read_csv(file.path(DIR_DIAG, f), show_col_types = FALSE, progress = FALSE)

need <- function(path) {
  if (!file.exists(path)) stop("Missing required file: ", path)
  invisible(path)
}

region_short <- function(x) {
  dplyr::recode(
    x,
    "CORDILLERA ADMINISTRATIVE REGION (CAR)" = "CAR",
    "REGION I (ILOCOS REGION)" = "Region I",
    "REGION II (CAGAYAN VALLEY)" = "Region II",
    "REGION III (CENTRAL LUZON)" = "Region III",
    "REGION IV-A (CALABARZON)" = "Region IV-A",
    "REGION IV-B (MIMAROPA)" = "Region IV-B",
    "REGION V (BICOL REGION)" = "Region V",
    "REGION VI (WESTERN VISAYAS)" = "Region VI",
    "REGION VII (CENTRAL VISAYAS)" = "Region VII",
    "REGION VIII (EASTERN VISAYAS)" = "Region VIII",
    "REGION IX (ZAMBOANGA PENINSULA)" = "Region IX",
    "REGION X (NORTHERN MINDANAO)" = "Region X",
    "REGION XI (DAVAO REGION)" = "Region XI",
    "REGION XII (SOCCSKSARGEN)" = "Region XII",
    "REGION XIII (Caraga)" = "Region XIII",
    "NATIONAL CAPITAL REGION (NCR)" = "NCR",
    "NEGROS ISLAND REGION (NIR)" = "NIR",
    "AUTONOMOUS REGION IN MUSLIM MINDANAO (ARMM)" = "ARMM",
    .default = x
  )
}

# SDM fitted values and residuals
need(file.path(DIR_DIAG, "sdm_fitted_residuals.csv"))
need(F_ANALYSIS)

d <- rd("sdm_fitted_residuals.csv")
bgy <- st_read(F_ANALYSIS, quiet = TRUE)

samp <- bgy |>
  select(Bgy_Code, Reg_Name) |>
  inner_join(
    d |>
      select(Bgy_Code, observed_change, fitted_sdm, residual_sdm),
    by = "Bgy_Code"
  )

stopifnot(nrow(samp) == 3279)

if (is.na(st_crs(samp)$epsg) || st_crs(samp)$epsg != CRS_METRIC) {
  samp <- st_transform(samp, CRS_METRIC)
}

regions <- bgy |>
  select(Reg_Name) |>
  st_make_valid() |>
  group_by(Reg_Name) |>
  summarise(.groups = "drop") |>
  st_make_valid()

if (is.na(st_crs(regions)$epsg) || st_crs(regions)$epsg != CRS_METRIC) {
  regions <- st_transform(regions, CRS_METRIC)
}

xy <- st_coordinates(suppressWarnings(st_point_on_surface(st_geometry(bgy))))
if (is.na(st_crs(bgy)$epsg) || st_crs(bgy)$epsg != CRS_METRIC) {
  bgy_metric <- st_transform(bgy, CRS_METRIC)
  xy <- st_coordinates(suppressWarnings(st_point_on_surface(st_geometry(bgy_metric))))
}

bb <- st_bbox(regions)
bb[c("xmin", "xmax")] <- quantile(xy[, 1], c(0.005, 0.995)) + c(-60000, 60000)
bb[c("ymin", "ymax")] <- quantile(xy[, 2], c(0.005, 0.995)) + c(-40000, 40000)

base_map <- function() {
  ggplot() +
    geom_sf(data = regions, fill = COL_LAND, colour = COL_REGION, linewidth = 0.2) +
    map_extras(bb) +
    map_extent(bb) +
    theme_map()
}

lim_fit <- as.numeric(quantile(abs(samp$fitted_sdm), 0.99, na.rm = TRUE))
lim_res <- as.numeric(quantile(abs(samp$residual_sdm), 0.99, na.rm = TRUE))

p_fit <- base_map() +
  geom_sf(data = samp, aes(fill = fitted_sdm), colour = NA) +
  scale_fill_gradient2(
    name = "Fitted change\nin poverty rate",
    low = "#2c7bb6", mid = "white", high = "#d7191c",
    midpoint = 0, limits = c(-lim_fit, lim_fit), oob = scales::squish
  ) +
  theme(legend.position = "inside", legend.position.inside = c(0.02, 0.55), legend.justification = c(0, 0.5),
        legend.background = element_rect(fill = "white", colour = NA))

p_res <- base_map() +
  geom_sf(data = samp, aes(fill = residual_sdm), colour = NA) +
  scale_fill_gradient2(
    name = "SDM residual",
    low = "#2c7bb6", mid = "white", high = "#d7191c",
    midpoint = 0, limits = c(-lim_res, lim_res), oob = scales::squish
  ) +
  theme(legend.position = "inside", legend.position.inside = c(0.02, 0.55), legend.justification = c(0, 0.5),
        legend.background = element_rect(fill = "white", colour = NA))

fig_notes <- function(stem, txt) writeLines(txt, file.path(DIR_FIG, paste0(stem, "_notes.txt")))
save_fig(p_fit, "FigA3a_sdm_fitted_map", 6.5, 7.5, out_dir = DIR_FIG)
fig_notes("FigA3a_sdm_fitted_map",
  "Figure A3a. Spatial distribution of fitted poverty change from the preferred SDM specification (N = 3,279; queen contiguity, row-standardised). Diverging scale centred at zero, truncated at the 99th percentile of |fitted value| for display. Author-generated (R/sf, ggplot2, ggspatial); administrative boundaries PSA/NAMRIA. Projection UTM 51N (EPSG:32651).")
save_fig(p_res, "FigA3b_sdm_residual_map", 6.5, 7.5, out_dir = DIR_FIG)
fig_notes("FigA3b_sdm_residual_map",
  "Figure A3b. Spatial distribution of SDM residuals (N = 3,279). Residual spatial-dependence diagnostics are reported with the model comparison in the main text. Diverging scale centred at zero, truncated at the 99th percentile of |residual| for display. Author-generated (R/sf, ggplot2, ggspatial); administrative boundaries PSA/NAMRIA. Projection UTM 51N (EPSG:32651).")
pAB <- panel_grid(list(p_fit, p_res), ncol = 2)
save_fig(pAB, "FigA3_sdm_fitted_residual", 12, 7, out_dir = DIR_FIG)
fig_notes("FigA3_sdm_fitted_residual",
  paste("Figure A3. Preferred SDM specification, analytical sample (N = 3,279; queen contiguity, row-standardised).",
        "(A) Fitted poverty change; (B) SDM residuals. Diverging scales centred at zero, truncated at the 99th percentile",
        "of the absolute value for display. Residual spatial-dependence diagnostics are reported with the model comparison",
        "in the main text.", "Author-generated (R/sf, ggplot2, ggspatial); administrative boundaries PSA/NAMRIA. Projection UTM 51N (EPSG:32651)."))

# Regional slope map
if (file.exists(file.path(DIR_TAB, "R2_4_region_slopes.csv"))) {
  reg_plot <- rt("R2_4_region_slopes.csv")

  region_map <- regions |>
    mutate(region = region_short(as.character(Reg_Name))) |>
    left_join(
      reg_plot |>
        mutate(region = region_short(region)) |>
        select(region, estimate, p_FDR),
      by = "region"
    )

  lim_reg <- max(abs(region_map$estimate), na.rm = TRUE)

  p12 <- ggplot() +
    geom_sf(data = region_map, aes(fill = estimate), colour = "white", linewidth = 0.25) +
    scale_fill_gradient2(
      name = "Regional\nln IRI slope",
      low = "#2c7bb6", mid = "white", high = "#d7191c",
      midpoint = 0, limits = c(-lim_reg, lim_reg),
      na.value = "grey92"
    ) +
    map_extras(bb) +
    map_extent(bb) +
    theme_map() +
    theme(legend.position = "inside", legend.position.inside = c(0.02, 0.55), legend.justification = c(0, 0.5),
        legend.background = element_rect(fill = "white", colour = NA))

  save_fig(p12, "FigA4_regional_iri_slopes", 6.5, 7.5, out_dir = DIR_FIG)
  fig_notes("FigA4_regional_iri_slopes",
    "Figure A4. Regional heterogeneity in the ln IRI association (supplementary OLS region-by-ln IRI interaction slopes with HC1 standard errors, not SDM slopes; Appendix Table A2). Grey regions lack sufficient within-region analytical support for a separate slope. Author-generated (R/sf, ggplot2, ggspatial); administrative boundaries PSA/NAMRIA. Projection UTM 51N (EPSG:32651).")
}

# Figure captions
caption_rows <- tribble(
  ~figure, ~caption, ~note,
  "Fig A3",
  "Fig A3. Spatial distribution of fitted values and residuals from the preferred spatial Durbin model (N = 3,279 barangays). (A) In-sample fitted change in poverty rate, 2015–2018. (B) SDM residuals.",
  "Both panels use symmetric diverging scales centred at zero and truncated at the 99th percentile of absolute values for visibility. W = queen contiguity, row-standardised; isolates were removed before estimation.",
  "Fig A4",
  "Fig A4. Supplementary regional heterogeneity in the association between ln IRI and the 2015–2018 change in poverty.",
  "Colours show regional OLS slopes. Grey indicates regions with insufficient data for a separate slope."
)

write_csv(caption_rows, file.path(DIR_FIG, "figure_captions.csv"))

cat("08_appendix_figures.R complete\n")
