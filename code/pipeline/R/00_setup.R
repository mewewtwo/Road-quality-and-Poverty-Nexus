# Shared settings for the full pipeline. Run from code/pipeline/.
suppressPackageStartupMessages({
  library(sf)
  library(terra)
  library(spdep)
  library(spatialreg)
  library(dplyr)
  library(readr)
  library(tibble)
  library(ggplot2)
})

# Use planar GEOS operations. Project geometries before measuring distances and areas.
sf::sf_use_s2(FALSE)

# Project directories
DIR_RAW   <- "data/raw"
DIR_INT   <- "data/intermediate"
DIR_PROC  <- "data/processed"
DIR_TAB   <- "outputs/tables"
DIR_FIG   <- "outputs/figures"
DIR_DIAG  <- "outputs/diagnostics"

for (d in c(DIR_INT, DIR_PROC, DIR_TAB, DIR_FIG, DIR_DIAG)) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

# Raw inputs
F_BGY_SHP <- file.path(DIR_RAW, "boundaries/barangay/barangaysallpov.shp")
F_MUN_SHP <- file.path(DIR_RAW, "boundaries/municipality_adm3")

F_ROADS <- c(
  `2015_secondary` = file.path(DIR_RAW, "roads/2015_secondary"),
  `2017_primary`   = file.path(DIR_RAW, "roads/2017_primary"),
  `2019_primary`   = file.path(DIR_RAW, "roads/2019_primary"),
  `2019_secondary` = file.path(DIR_RAW, "roads/2019_secondary")
)

F_POV <- c(
  `2012` = file.path(DIR_RAW, "poverty/PHI_2012_pov_hci_recalibrated.tif"),
  `2015` = file.path(DIR_RAW, "poverty/PHI_2015_pov_hci_recalibrated.tif"),
  `2018` = file.path(DIR_RAW, "poverty/PHI_2018_pov_hci_recalibrated.tif")
)

# Legacy inputs for the original exposure and centroid-based poverty measures.
F_STUDYDATA <- file.path(DIR_RAW, "legacy_qgis/studydata_calc/studydata_calc.shp")
F_ORIG_EXTRACT <- file.path(
  DIR_RAW, "legacy_qgis/extracted_2km_buffers/extracted_barangays_2kmbuffers.shp"
)

F_PSA_0915 <- file.path(
  DIR_RAW, "psa/City and Municipal-level Small Area Poverty Estimates_ 2009, 2012 and 2015_0.xlsx"
)
F_PSA_2018 <- file.path(DIR_RAW, "psa/3-1_2018 SAE tables.xlsx")

# Intermediate inputs
F_GHSL_BGY <- file.path(DIR_INT, "ghsl_built_2010_barangay.rds")
F_RADIUS   <- file.path(DIR_INT, "iri_radius_measures.rds")

F_ANALYSIS <- file.path(DIR_PROC, "barangay_analysis.gpkg")

# The PSA supplement extends population coverage from 23,824 to 42,032 of 42,033 barangays.
F_POP_FULL <- file.path(DIR_RAW, "population/pop2015_full.csv")
read_pop_full <- function() {
  x <- utils::read.csv(F_POP_FULL, colClasses = c(Bgy_Code = "character", pop2015 = "numeric"))
  stopifnot(!anyNA(x$Bgy_Code), !anyDuplicated(x$Bgy_Code), sum(is.finite(x$pop2015)) == 42032L)
  x
}

# Reproducibility and spatial reference systems
SEED       <- 42
CRS_LL     <- 4326    # Geographic coordinates for raster sampling
CRS_METRIC <- 32651   # UTM zone 51N for lengths and distances
# Equal-area grid for C3
CRS_LAEA   <- "+proj=laea +lat_0=12 +lon_0=122 +datum=WGS84 +units=m +no_defs"

# Main specification
OUTCOME     <- "dpov_1518_c4aw"
BASELINE    <- "pov2015_c4aw"
IRI_PRIMARY <- "iri_lw_2015s"
CONTROLS    <- c("pov2015_c4aw", "ln_built_mean", "ln_pop2015")
REGION_FE   <- "Reg_Name"
W_PRIMARY   <- "queen"
MODEL_PREF  <- "SDM"

# Simulation and inference settings
IMPACT_DRAWS <- 1000000L
MORAN_PERM   <- 999
MC_DRAWS     <- 120

# Scenario SDs use the ADB validation RMSEs for the AI model divided by 100.
# ADB (2021), Mapping the Spatial Distribution of Poverty Using Satellite
# Imagery in the Philippines, Table 5.4, p. 41.
# https://www.adb.org/sites/default/files/publication/682851/mapping-poverty-satellite-imagery-philippines.pdf#page=53
# ADB used city and municipal poverty rates in 2012 and 2015 and provincial
# rates in 2018. We use these scales to test sensitivity. Cell-level RMSE is unknown.
NOISE_SD <- c(`2012` = 0.1330, `2015` = 0.1248, `2018` = 0.2264)

# MC_ERR_CORR: correlation between the 2015 and 2018 measurement-error shocks.
# MC_RHO_W is the within-barangay correlation of raster-cell errors.
MC_ERR_CORR <- c(0, 0.5, 0.8)
MC_RHO_W    <- c(1, 0.5, 0)

# Model formulas
FORMULA_MAIN <-
  dpov_1518_c4aw ~ ln_iri + pov2015_c4aw + ln_built_mean + ln_pop2015 + Reg_Name

# Spatial lags are applied to continuous covariates only, not region fixed effects.
DURBIN_SET <- ~ ln_iri + pov2015_c4aw + ln_built_mean + ln_pop2015

# Formatting helpers
fmt_p <- function(p) {
  ifelse(is.na(p), "", ifelse(p < 0.001, "<0.001", sprintf("%.3f", p)))
}

fmt_num <- function(x, d = 3) {
  ifelse(is.na(x), "", formatC(x, format = "f", digits = d))
}

fmt_ci <- function(lo, hi, d = 3) {
  ifelse(is.na(lo), "", sprintf("[%s, %s]", fmt_num(lo, d), fmt_num(hi, d)))
}

fmt_n <- function(n) {
  trimws(format(n, big.mark = ","))
}
