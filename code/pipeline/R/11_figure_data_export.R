# Export representative coordinates, mapped values and grid metadata for code/figures/build_maps.R.
source("R/00_setup.R")
suppressPackageStartupMessages({library(sf); library(dplyr); library(readr)})

DIR_FD <- file.path("outputs", "figure_data"); dir.create(DIR_FD, recursive = TRUE, showWarnings = FALSE)

gpkg <- file.path(DIR_PROC, "barangay_analysis.gpkg")
gc <- attr(st_read(gpkg, query = "SELECT * FROM barangay_analysis LIMIT 1", quiet = TRUE), "sf_column")
bgy <- st_read(gpkg, query = sprintf(paste("SELECT Bgy_Code, dpov_1518_c4aw, pov2015_c4aw, iri_lw_2015s,",
                                           "c4aw_cell_2015, %s FROM barangay_analysis"), gc), quiet = TRUE)
if (is.na(st_crs(bgy)$epsg) || st_crs(bgy)$epsg != CRS_METRIC) bgy <- st_transform(bgy, CRS_METRIC)
xy <- st_coordinates(suppressWarnings(st_point_on_surface(st_geometry(bgy))))

ids  <- read_csv(file.path(DIR_DIAG, "analytical_sample_ids.csv"), col_types = cols(Bgy_Code = col_character()))$Bgy_Code
lisa <- read_csv(file.path(DIR_DIAG, "lisa_barangay_results.csv"), col_types = cols(Bgy_Code = col_character()))
fr   <- read_csv(file.path(DIR_DIAG, "sdm_fitted_residuals.csv"), col_types = cols(Bgy_Code = col_character()))

stopifnot(length(ids) == 3279L, !anyNA(ids), !anyDuplicated(ids), !anyDuplicated(fr$Bgy_Code),
          setequal(ids, fr$Bgy_Code), !anyDuplicated(bgy$Bgy_Code), all(ids %in% bgy$Bgy_Code))
out <- st_drop_geometry(bgy) %>%
  mutate(x_utm51n = xy[, 1], y_utm51n = xy[, 2],
         in_estimation_sample = Bgy_Code %in% ids) %>%
  left_join(lisa %>% filter(variable == "dpov_1518_c4aw") %>%
              transmute(Bgy_Code, lisa_change = cluster), by = "Bgy_Code") %>%
  left_join(lisa %>% filter(variable == "pov2015_c4aw") %>%
              transmute(Bgy_Code, lisa_level = cluster), by = "Bgy_Code") %>%
  left_join(fr %>% select(Bgy_Code, fitted_sdm, residual_sdm), by = "Bgy_Code") %>%
  select(Bgy_Code, x_utm51n, y_utm51n, in_estimation_sample,
         dpov_1518_c4aw, pov2015_c4aw, iri_lw_2015s, c4aw_cell_2015,
         lisa_change, lisa_level, fitted_sdm, residual_sdm)
keep <- out$in_estimation_sample
stopifnot(nrow(out) == nrow(bgy), all(complete.cases(out[keep, c("lisa_level", "lisa_change")])),
          max(abs(out$dpov_1518_c4aw[keep] - out$fitted_sdm[keep] - out$residual_sdm[keep])) < 1e-6)
write_csv(out, file.path(DIR_FD, "figure_input_data.csv"))

r15 <- terra::rast(F_POV[["2015"]]); r18 <- terra::rast(F_POV[["2018"]])
grid <- tibble(
  grid = c("2012/2015", "2018"),
  xres_deg = c(terra::xres(r15), terra::xres(r18)),
  yres_deg = c(terra::yres(r15), terra::yres(r18)),
  xmin_deg = c(terra::xmin(r15), terra::xmin(r18)),
  ymin_deg = c(terra::ymin(r15), terra::ymin(r18)))
write_csv(grid, file.path(DIR_FD, "raster_grid_metadata.csv"))

cat(sprintf("figure_input_data.csv: %s rows x %d columns (%.1f MB)\n",
            format(nrow(out), big.mark = ","), ncol(out),
            file.size(file.path(DIR_FD, "figure_input_data.csv")) / 1048576))
cat(sprintf("  estimation sample %s | with poverty change %s | IRI-covered %s | LISA rows %s\n",
            format(sum(out$in_estimation_sample), big.mark = ","),
            format(sum(!is.na(out$dpov_1518_c4aw)), big.mark = ","),
            format(sum(!is.na(out$iri_lw_2015s) & out$iri_lw_2015s > 0), big.mark = ","),
            format(sum(!is.na(out$lisa_change)), big.mark = ",")))
cat("11_figure_data_export.R complete ->", DIR_FD, "\n")
