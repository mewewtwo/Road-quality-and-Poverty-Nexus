# Build barangay and municipal inputs from road segments, administrative boundaries and poverty grids.
source("R/00_setup.R")
t0  <- Sys.time()
say <- function(...) cat(format(Sys.time(), "%H:%M:%S"), sprintf(...), "\n")

# 1. DPWH road segments
# Use survey length if it is within a factor of two of the UTM length. Otherwise use the UTM length.
read_iri_layer <- function(dir, year, road_class) {
  shp <- list.files(dir, "\\.shp$", full.names = TRUE)

  x <- sf::st_read(shp, quiet = TRUE) |>
    sf::st_zm() |>
    dplyr::rename_with(tolower)

  nm <- names(x)

  iri <- as.numeric(x$ave_iri)

  len_field <- if (all(c("start_dist", "end_distan") %in% nm)) {
    as.numeric(x$end_distan) - as.numeric(x$start_dist)
  } else if (all(c("start_ance", "end_ance") %in% nm)) {
    as.numeric(x$end_ance) - as.numeric(x$start_ance)
  } else if ("seg_length" %in% nm) {
    as.numeric(x$seg_length)
  } else {
    rep(NA_real_, nrow(x))
  }

  x <- sf::st_transform(x, CRS_METRIC)

  geom_len <- as.numeric(sf::st_length(x))
  ratio <- len_field / geom_len

  use_field <- is.finite(len_field) &
    len_field > 0 &
    is.finite(ratio) &
    ratio >= 0.5 &
    ratio <= 2

  length_m <- ifelse(use_field, len_field, geom_len)

  out <- sf::st_sf(
    year = rep(as.integer(year), nrow(x)),
    road_class = rep(road_class, nrow(x)),
    iri = iri,
    length_km = length_m / 1000,
    src = rep(basename(dir), nrow(x)),
    geometry = sf::st_geometry(x)
  )

  bad_geom <- sf::st_is_empty(out) | !is.finite(geom_len) | geom_len <= 0
  bad_iri <- !is.finite(out$iri) | out$iri <= 0

  say(
    "%s: %d read | field length used %d | dropped %d bad geometry, %d bad IRI",
    basename(dir),
    nrow(out),
    sum(use_field, na.rm = TRUE),
    sum(bad_geom, na.rm = TRUE),
    sum(bad_iri & !bad_geom, na.rm = TRUE)
  )

  out[!bad_geom & !bad_iri, ]
}

segments <- rbind(
  read_iri_layer(F_ROADS[["2015_secondary"]], 2015, "secondary"),
  read_iri_layer(F_ROADS[["2017_primary"]],   2017, "primary"),
  read_iri_layer(F_ROADS[["2019_primary"]],   2019, "primary"),
  read_iri_layer(F_ROADS[["2019_secondary"]], 2019, "secondary")
)

segments$seg_uid <- seq_len(nrow(segments))
rownames(segments) <- NULL
sf::st_agr(segments) <- "constant"
saveRDS(segments, file.path(DIR_INT, "roads_segments.rds"))
say("roads_segments.rds: %d segments", nrow(segments))

# 2. barangay polygons
bgy_raw <- sf::st_read(F_BGY_SHP, quiet = TRUE)
say("barangaysallpov: %d rows, %d with NA Bgy_Code", nrow(bgy_raw), sum(is.na(bgy_raw$Bgy_Code)))
bgy_raw <- bgy_raw[!is.na(bgy_raw$Bgy_Code), ]
bgy_raw <- bgy_raw[!duplicated(bgy_raw$Bgy_Code), ]

# frame geometry: metric CRS, only invalid rings repaired
base <- bgy_raw |>
  dplyr::select(Bgy_Code, Reg_Code, Reg_Name, Mun_Code,
                pov2012_z = X_2012mean, pov2015_z = X_2015mean, pov2018_z = X_2018mean) |>
  dplyr::mutate(dplyr::across(c(pov2012_z, pov2015_z, pov2018_z), \(x) suppressWarnings(as.numeric(x)))) |>
  sf::st_transform(CRS_METRIC)
bad <- !sf::st_is_valid(base); bad[is.na(bad)] <- TRUE
sf::st_geometry(base)[bad] <- sf::st_make_valid(sf::st_geometry(base)[bad])
say("barangay base: %d polygons, %d repaired", nrow(base), sum(bad))

# cutting geometry for the road split: every polygon made valid, empties dropped
bgy_cut <- sf::st_make_valid(sf::st_transform(bgy_raw[, "Bgy_Code"], CRS_METRIC))
bgy_cut <- bgy_cut[!sf::st_is_empty(bgy_cut), ]
sf::st_agr(bgy_cut) <- "constant"

# 3. Segment-barangay intersections and road exposure
# Weight each segment by the length inside the barangay.
starts <- seq(1L, nrow(segments), by = 20000L)
pieces <- vector("list", length(starts))

for (i in seq_along(starts)) {
  idx <- starts[i]:min(starts[i] + 19999L, nrow(segments))

  pc <- suppressWarnings(sf::st_intersection(segments[idx, ], bgy_cut))

  if (any(sf::st_geometry_type(pc) == "GEOMETRYCOLLECTION")) {
    pc <- suppressWarnings(sf::st_collection_extract(pc, "LINESTRING"))
  }

  pc <- pc[!sf::st_is_empty(pc) & sf::st_dimension(pc) == 1L,]

  pc$piece_km <- as.numeric(sf::st_length(pc)) / 1000
  pieces[[i]] <- sf::st_drop_geometry(pc)

  say("split chunk %d/%d: %d pieces", i, length(starts), nrow(pc))
}

pieces <- dplyr::bind_rows(pieces) |>
  dplyr::filter(piece_km > 0, !is.na(Bgy_Code)) |>
  tibble::as_tibble()

say(
  "%d segment x barangay pieces, %.0f road-km",
  nrow(pieces),
  sum(pieces$piece_km)
)

iri_all <- pieces |>
  dplyr::summarise(
    iri_lw_all = weighted.mean(iri, piece_km),
    iri_worst_all = max(iri),
    road_km = sum(piece_km),
    .by = Bgy_Code
  )

# Simple mean across distinct source segments.
iri_simple <- pieces |>
  dplyr::distinct(Bgy_Code, seg_uid, .keep_all = TRUE) |>
  dplyr::summarise(iri_sm_all = mean(iri), n_seg = dplyr::n(), .by = Bgy_Code)

iri_2015s <- pieces |>
  dplyr::filter(year == 2015L, road_class == "secondary") |>
  dplyr::summarise(iri_lw_2015s = weighted.mean(iri, piece_km), .by = Bgy_Code)

iri_1517 <- pieces |>
  dplyr::filter(year %in% c(2015L, 2017L)) |>
  dplyr::summarise(iri_lw_1517 = weighted.mean(iri, piece_km), .by = Bgy_Code)

iri_2017p <- pieces |>
  dplyr::filter(year == 2017L, road_class == "primary") |>
  dplyr::summarise(iri_lw_2017p = weighted.mean(iri, piece_km), .by = Bgy_Code)

iri_2019 <- pieces |>
  dplyr::filter(year == 2019L) |>
  dplyr::summarise(iri_lw_2019 = weighted.mean(iri, piece_km), .by = Bgy_Code)

iri_primary <- pieces |>
  dplyr::filter(road_class == "primary") |>
  dplyr::summarise(iri_lw_primary = weighted.mean(iri, piece_km), .by = Bgy_Code)

iri_secondary <- pieces |>
  dplyr::filter(road_class == "secondary") |>
  dplyr::summarise(iri_lw_secondary = weighted.mean(iri, piece_km), .by = Bgy_Code)

exposure <- iri_all |>
  dplyr::full_join(iri_simple, by = "Bgy_Code") |>
  dplyr::full_join(iri_1517, by = "Bgy_Code") |>
  dplyr::full_join(iri_2015s, by = "Bgy_Code") |>
  dplyr::full_join(iri_2017p, by = "Bgy_Code") |>
  dplyr::full_join(iri_2019, by = "Bgy_Code") |>
  dplyr::full_join(iri_primary, by = "Bgy_Code") |>
  dplyr::full_join(iri_secondary, by = "Bgy_Code")

saveRDS(exposure, file.path(DIR_PROC, "barangay_road_exposure.rds"))

say("barangay_road_exposure.rds: %d barangays with road exposure", nrow(exposure))
# 4. nearest-road distances and 2-km flags
# Polygon-boundary distance to the nearest surveyed segment (0 if a road crosses
# the polygon), under the published CRS (3857) and the metric CRS (32651).
roads_32651 <- sf::st_sf(geometry = sf::st_geometry(segments))
roads_3857  <- sf::st_transform(roads_32651, 3857)
bgy_3857    <- sf::st_transform(bgy_raw[, "Bgy_Code"], 3857)
bgy_32651   <- sf::st_transform(bgy_raw[, "Bgy_Code"], CRS_METRIC)
say("nearest-road distances ...")
ni <- sf::st_nearest_feature(bgy_3857, roads_3857)
dist_3857 <- as.numeric(sf::st_distance(bgy_3857, roads_3857[ni, ], by_element = TRUE))
ni <- sf::st_nearest_feature(bgy_32651, roads_32651)
dist_32651 <- as.numeric(sf::st_distance(bgy_32651, roads_32651[ni, ], by_element = TRUE))
roads_1517 <- roads_3857[segments$year <= 2017, ]
ni <- sf::st_nearest_feature(bgy_3857, roads_1517)
dist_1517 <- as.numeric(sf::st_distance(bgy_3857, roads_1517[ni, ], by_element = TRUE))
orig_codes <- unique(sf::st_read(F_ORIG_EXTRACT, quiet = TRUE)$Bgy_Code)
flags <- tibble(Bgy_Code = bgy_raw$Bgy_Code,
                dist_road_m_3857 = dist_3857, dist_road_m_32651 = dist_32651,
                in2km_3857_all4 = dist_3857 <= 2000, in2km_32651_all4 = dist_32651 <= 2000,
                in2km_3857_1517 = dist_1517 <= 2000,
                in_orig_extraction = bgy_raw$Bgy_Code %in% orig_codes)
say("within 2 km of a surveyed road (3857, all layers): %d barangays", sum(flags$in2km_3857_all4))

# 5. barangay attributes
# Several DBF fields contain numbers stored as text. The legacy X_ntlsum and X_ntlmean
# fields measure 2015 built-up surface despite their night-light labels.
sdc <- sf::st_drop_geometry(sf::st_read(F_STUDYDATA, quiet = TRUE)) |>
  dplyr::select(Bgy_Code, pov2012_p = PHI_2012_p, pov2015_p = PHI_2015_p, pov2018_p = PHI_2018_p,
                ave_iri_pub = ave_iri, ntl_sum_raw = X_ntlsum, ntl_mean_raw = X_ntlmean,
                pop2015 = Pop2015) |>
  dplyr::mutate(dplyr::across(-Bgy_Code, \(x) suppressWarnings(as.numeric(x))))
sdc <- sdc[!is.na(sdc$Bgy_Code), ]
sdc <- sdc[!duplicated(sdc$Bgy_Code), ]
say("studydata_calc: %d barangays, %d matched to the polygon base", nrow(sdc), sum(sdc$Bgy_Code %in% base$Bgy_Code))

ghsl <- readRDS(F_GHSL_BGY)[, c("Bgy_Code", "built_mean_2010", "built_sum_2010")]

frame <- base |>
  dplyr::left_join(sdc, by = "Bgy_Code") |>
  dplyr::left_join(exposure, by = "Bgy_Code") |>
  dplyr::left_join(flags, by = "Bgy_Code") |>
  dplyr::left_join(ghsl, by = "Bgy_Code") |>
  dplyr::mutate(
    dpov_1218     = pov2018_p - pov2012_p,          # negative = poverty fell
    dpov_1518     = pov2018_p - pov2015_p,
    ln_built_mean = log1p(built_mean_2010),
    ln_built_sum  = log1p(built_sum_2010),
    ln_ntl_sum    = log1p(ntl_sum_raw),
    ln_ntl_mean   = log1p(ntl_mean_raw),
    ln_pop2015    = log(pmax(pop2015, 1)),
    ln_iri_lw_all = dplyr::if_else(!is.na(iri_lw_all) & iri_lw_all > 0, log(iri_lw_all), NA_real_))
stopifnot(nrow(frame) == nrow(base))

# archived value-proxy support id: barangays whose three published values agree to 6 dp
px <- interaction(round(frame$pov2012_p, 6), round(frame$pov2015_p, 6), round(frame$pov2018_p, 6), drop = TRUE)
frame$pixel_stack_value_proxy_old <- dplyr::dense_rank(as.integer(px))

# 6. poverty rasters
# C4aw weights intersecting cells by coverage fraction times geodesic cell area.
# Both years use the same polygon. Uncovered polygons retain missing values.
cen_raw  <- suppressWarnings(sf::st_centroid(bgy_raw[, "Bgy_Code"]))    # centroid of the delivered 3857 polygon
pol_raw  <- terra::vect(sf::st_transform(bgy_raw[, "Bgy_Code"], CRS_LL))
pol_base <- terra::vect(sf::st_transform(sf::st_geometry(base), CRS_LL))
rast_meta <- list()

for (y in c("2012", "2015", "2018")) {
  r  <- terra::rast(F_POV[[y]])
  p  <- sf::st_transform(cen_raw, terra::crs(r))
  frame[[paste0("pov", y, "_r_point")]] <- terra::extract(r, terra::vect(p), method = "simple", ID = FALSE)[, 1]
  frame[[paste0("cell_", y)]] <- terra::cellFromXY(r, sf::st_coordinates(p))
  ex <- terra::extract(r, pol_raw, exact = TRUE, ID = TRUE); names(ex) <- c("ID", "val", "frac")
  zn <- ex |> dplyr::filter(is.finite(val)) |> dplyr::group_by(ID) |>
    dplyr::summarise(z = sum(val * frac) / sum(frac), .groups = "drop")
  frame[[paste0("pov", y, "_r_zonal")]] <- zn$z[match(seq_len(nrow(frame)), zn$ID)]

  say("C4aw extraction %s ...", y)
  s <- c(r, terra::cellSize(r, unit = "km")); names(s) <- c("val", "area_km2")
  ex <- terra::extract(s, pol_base, exact = TRUE, cells = TRUE)
  ex <- ex[!is.na(ex$val), ]
  ex$w <- ex$fraction * ex$area_km2
  aw <- ex |> dplyr::group_by(ID) |>
    dplyr::summarise(val = sum(val * w) / sum(w), valid_km2 = sum(w), n_cells = dplyr::n(),
                     cell_top = cell[which.max(w)],
                     cell_set = paste(sort(unique(cell)), collapse = "|"), .groups = "drop")
  m <- match(seq_len(nrow(frame)), aw$ID)
  frame[[paste0("pov", y, "_c4aw")]]     <- aw$val[m]
  frame[[paste0("c4aw_km2_", y)]]        <- aw$valid_km2[m]
  frame[[paste0("c4aw_ncell_", y)]]      <- as.numeric(aw$n_cells[m])
  frame[[paste0("c4aw_cell_", y)]]       <- as.numeric(aw$cell_top[m])
  frame[[paste0("c4aw_cellset_", y)]]    <- aw$cell_set[m]

  e <- as.vector(terra::ext(r))
  rast_meta[[y]] <- tibble(year = y, file = basename(F_POV[[y]]), nrow = terra::nrow(r), ncol = terra::ncol(r),
                           xres = terra::xres(r), yres = terra::yres(r), crs = "EPSG:4326",
                           xmin = e[["xmin"]], xmax = e[["xmax"]], ymin = e[["ymin"]], ymax = e[["ymax"]],
                           n_valid_cells = sum(!is.na(terra::values(r))))
}

frame <- frame |>
  dplyr::mutate(
    # Native raster-cell combinations retained for clustering and the C0 Monte Carlo robustness.
    pixel_stack_1218   = as.integer(interaction(cell_2012, cell_2018, drop = TRUE)),
    pixel_stack_1518   = as.integer(interaction(cell_2015, cell_2018, drop = TRUE)),
    pixel_stack_121518 = as.integer(interaction(cell_2012, cell_2015, cell_2018, drop = TRUE)),
    pov2012_qgis_point = pov2012_p, pov2015_qgis_point = pov2015_p, pov2018_qgis_point = pov2018_p,
    pov2012_qgis_zonal = pov2012_z, pov2015_qgis_zonal = pov2015_z, pov2018_qgis_zonal = pov2018_z,
    dpov_1218_qgis_point = pov2018_qgis_point - pov2012_qgis_point,
    dpov_1518_qgis_point = pov2018_qgis_point - pov2015_qgis_point,
    dpov_1218_qgis_zonal = pov2018_qgis_zonal - pov2012_qgis_zonal,
    dpov_1518_qgis_zonal = pov2018_qgis_zonal - pov2015_qgis_zonal,
    dpov_1218_r_point = pov2018_r_point - pov2012_r_point,
    dpov_1518_r_point = pov2018_r_point - pov2015_r_point,
    dpov_1218_r_zonal = pov2018_r_zonal - pov2012_r_zonal,
    dpov_1518_r_zonal = pov2018_r_zonal - pov2015_r_zonal,
    bgy_area_km2      = as.numeric(sf::st_area(geometry)) / 1e6,
    c4aw_share_2015   = pmin(c4aw_km2_2015 / bgy_area_km2, 1),
    c4aw_share_2018   = pmin(c4aw_km2_2018 / bgy_area_km2, 1),
    c4aw_common_share = pmin(c4aw_share_2015, c4aw_share_2018),
    dpov_1518_c4aw    = pov2018_c4aw - pov2015_c4aw,
    dpov_1218_c4aw    = pov2018_c4aw - pov2012_c4aw)
# Store dominant cell pairs and full cell sets separately. Missing cells have no shared ID.
mk_id <- function(a, b) ifelse(is.na(a) | is.na(b), NA_character_, paste(a, b, sep = "_"))
frame$pixel_stack_1518_c4aw <- mk_id(frame$c4aw_cell_2015, frame$c4aw_cell_2018)
frame$support_exact_c4aw    <- mk_id(frame$c4aw_cellset_2015, frame$c4aw_cellset_2018)
frame$pixel_id <- frame$pixel_stack_1518_c4aw
say("C4aw: %d barangays with pov2015_c4aw, %d with dpov_1518_c4aw",
    sum(!is.na(frame$pov2015_c4aw)), sum(!is.na(frame$dpov_1518_c4aw)))

# 7. common-support ladder C0-C3
# The 2015 and 2018 grids do not nest (0.04292 vs 0.03484 deg, offset origins).
# C0 differences the native grids at the barangay centroid; C1 resamples 2018
# onto the 2015 grid (near / bilinear / average); C2 resamples 2015 onto the
# 2018 grid (downscaling, symmetry check); C3 projects both onto a 5 km
# equal-area LAEA grid. All sampled at the barangay centroid in EPSG:4326.
r15 <- terra::rast(F_POV[["2015"]]); r18 <- terra::rast(F_POV[["2018"]])
g4  <- sf::st_transform(sf::st_geometry(frame), CRS_LL)
cen <- terra::vect(suppressWarnings(sf::st_centroid(g4)))
frame$c0_15 <- terra::extract(r15, cen)[, 2]
frame$c0_18 <- terra::extract(r18, cen)[, 2]
frame$c1_15  <- frame$c0_15
frame$c1n_18 <- terra::extract(terra::resample(r18, r15, method = "near"),     cen)[, 2]
frame$c1b_18 <- terra::extract(terra::resample(r18, r15, method = "bilinear"), cen)[, 2]
frame$c1a_18 <- terra::extract(terra::resample(r18, r15, method = "average"),  cen)[, 2]
frame$c2n_15 <- terra::extract(terra::resample(r15, r18, method = "near"),     cen)[, 2]
frame$c2b_15 <- terra::extract(terra::resample(r15, r18, method = "bilinear"), cen)[, 2]
frame$c2_18  <- frame$c0_18
tmpl <- terra::project(r15, CRS_LAEA, res = 5000, method = "average")
terra::values(tmpl) <- NA
a15  <- terra::project(r15, tmpl, method = "average")
a18  <- terra::project(r18, tmpl, method = "average")
cenL <- terra::vect(sf::st_transform(suppressWarnings(sf::st_centroid(g4)), CRS_LAEA))
frame$c3_15 <- terra::extract(a15, cenL)[, 2]
frame$c3_18 <- terra::extract(a18, cenL)[, 2]
frame <- frame |>
  dplyr::mutate(dpov_C0 = c0_18 - c0_15, dpov_C1a = c1n_18 - c1_15, dpov_C1b = c1b_18 - c1_15,
                dpov_C1c = c1a_18 - c1_15, dpov_C2a = c2_18 - c2n_15, dpov_C2b = c2_18 - c2b_15,
                dpov_C3 = c3_18 - c3_15)
say("ladder: C0 %d, C1c %d, C3 %d barangays with a difference",
    sum(!is.na(frame$dpov_C0)), sum(!is.na(frame$dpov_C1c)), sum(!is.na(frame$dpov_C3)))

# 8. municipal mapping and municipal frame
adm3 <- sf::st_read(list.files(F_MUN_SHP, "\\.shp$", full.names = TRUE), quiet = TRUE) |>
  dplyr::select(ADM3_PCODE, ADM3_EN, ADM2_EN, ADM1_EN) |>
  sf::st_transform(CRS_METRIC) |> sf::st_make_valid()
adm3 <- adm3[!duplicated(adm3$ADM3_PCODE), ]
sf::st_agr(adm3) <- "constant"
# Pad the provincial code to match ADM3. For unmatched codes, use a point inside
# the barangay, then the nearest municipality if the spatial join fails.
cand <- paste0(substr(frame$Bgy_Code, 1, 4), "0", substr(frame$Bgy_Code, 5, 8))
frame$mun_pcode <- ifelse(cand %in% adm3$ADM3_PCODE, cand, NA_character_)
gap  <- which(is.na(frame$mun_pcode))
pts  <- suppressWarnings(sf::st_point_on_surface(sf::st_geometry(bgy_cut)[match(frame$Bgy_Code[gap], bgy_cut$Bgy_Code)]))
hit  <- sf::st_intersects(pts, adm3)
first_hit <- vapply(hit, function(i) if (length(i)) i[[1]] else NA_integer_, integer(1))
if (anyNA(first_hit)) first_hit[is.na(first_hit)] <- sf::st_nearest_feature(pts[is.na(first_hit)], adm3)
frame$mun_pcode[gap] <- adm3$ADM3_PCODE[first_hit]
say("mun_pcode: %d by PSGC code, %d by spatial join", nrow(frame) - length(gap), length(gap))

# population-weighted mean with simple-mean fallback when Pop2015 weights are missing
wmean_pop <- function(x, w) {
  keep <- !is.na(x); if (!any(keep)) return(NA_real_)
  x <- x[keep]; w <- w[keep]
  if (anyNA(w) || sum(w) <= 0) return(mean(x))
  sum(x * w) / sum(w)
}
sum_or_na <- function(x) if (all(is.na(x))) NA_real_ else sum(x, na.rm = TRUE)
modal_chr <- function(x) { x <- x[!is.na(x)]; if (!length(x)) NA_character_ else names(sort(table(x), decreasing = TRUE))[1] }

agg <- sf::st_drop_geometry(frame) |>
  dplyr::group_by(mun_pcode) |>
  dplyr::summarise(
    Reg_Code = modal_chr(Reg_Code), Reg_Name = modal_chr(Reg_Name),
    n_bgy = dplyr::n(), n_bgy_pov = sum(!is.na(dpov_1218)),
    m_dpov_1218 = wmean_pop(dpov_1218, pop2015), m_dpov_1518 = wmean_pop(dpov_1518, pop2015),
    m_pov2012_p = wmean_pop(pov2012_p, pop2015), m_pov2015_p = wmean_pop(pov2015_p, pop2015),
    m_pov2018_p = wmean_pop(pov2018_p, pop2015),
    m_pov2012_z = wmean_pop(pov2012_z, pop2015), m_pov2015_z = wmean_pop(pov2015_z, pop2015),
    m_pov2018_z = wmean_pop(pov2018_z, pop2015),
    ntl_sum = sum_or_na(ntl_sum_raw), built_sum = sum_or_na(built_sum_2010),
    built_mean = mean(built_mean_2010, na.rm = TRUE), m_pop2015 = sum_or_na(pop2015),
    .groups = "drop") |>
  dplyr::rename(dpov_1218 = m_dpov_1218, dpov_1518 = m_dpov_1518,
                pov2012_p = m_pov2012_p, pov2015_p = m_pov2015_p, pov2018_p = m_pov2018_p,
                pov2012_z = m_pov2012_z, pov2015_z = m_pov2015_z, pov2018_z = m_pov2018_z,
                pop2015 = m_pop2015)

# Municipal IRI: aggregate the same segment-barangay pieces to municipalities.
municipal_pieces <- pieces |>
  dplyr::inner_join(
    sf::st_drop_geometry(frame)[, c("Bgy_Code", "mun_pcode")],
    by = "Bgy_Code"
  ) |>
  dplyr::filter(!is.na(mun_pcode))

iri_muni <- municipal_pieces |>
  dplyr::summarise(
    iri_lw_all = weighted.mean(iri, piece_km),
    iri_lw_2015s = weighted.mean(
      iri[year == 2015L & road_class == "secondary"],
      piece_km[year == 2015L & road_class == "secondary"]
    ),
    .by = mun_pcode
  )

frame_municipal <- adm3 |>
  dplyr::left_join(agg, by = c("ADM3_PCODE" = "mun_pcode")) |>
  dplyr::mutate(n_bgy = dplyr::coalesce(n_bgy, 0L), n_bgy_pov = dplyr::coalesce(n_bgy_pov, 0L)) |>
  dplyr::left_join(iri_muni, by = c("ADM3_PCODE" = "mun_pcode")) |>
  dplyr::mutate(ln_built_mean = log1p(built_mean), ln_built_sum = log1p(built_sum),
                ln_ntl_sum = log1p(ntl_sum), ln_pop2015 = log(pmax(pop2015, 1)),
                ln_iri_lw_all = dplyr::if_else(!is.na(iri_lw_all) & iri_lw_all > 0, log(iri_lw_all), NA_real_))
saveRDS(frame_municipal, file.path(DIR_INT, "frame_municipal.rds"))
say("frame_municipal.rds: %d municipalities, %d with a frame barangay", nrow(frame_municipal), sum(frame_municipal$n_bgy > 0))

# 9. Write outputs
sf::st_write(
  frame,
  F_ANALYSIS,
  layer = "barangay_analysis",
  delete_dsn = TRUE,
  quiet = TRUE
)

saveRDS(frame, file.path(DIR_PROC, "barangay_analysis.rds"))

say(
  "barangay_analysis.gpkg: %d barangays, %d variables",
  nrow(frame),
  ncol(frame)
)

# Raster metadata: native grids, their alignment, and the C3 template
meta <- dplyr::bind_rows(rast_meta) |>
  dplyr::mutate(
    res_ratio_to_2015 = xres / xres[year == "2015"],
    origin_offset_x_2015cells =
      ((xmin - xmin[year == "2015"]) / xres[year == "2015"]) %% 1,
    origin_offset_y_2015cells =
      ((ymax - ymax[year == "2015"]) / yres[year == "2015"]) %% 1,
    nests_2015_grid =
      abs(res_ratio_to_2015 - round(res_ratio_to_2015)) < 1e-6 &
      pmin(origin_offset_x_2015cells, 1 - origin_offset_x_2015cells) < 1e-4 &
      pmin(origin_offset_y_2015cells, 1 - origin_offset_y_2015cells) < 1e-4
  )

eL <- as.vector(terra::ext(tmpl))

meta <- dplyr::bind_rows(
  meta,
  tibble::tibble(
    year = "C3_template",
    file = "LAEA 5 km grid (CRS_LAEA)",
    nrow = terra::nrow(tmpl),
    ncol = terra::ncol(tmpl),
    xres = 5000,
    yres = 5000,
    crs = CRS_LAEA,
    xmin = eL[["xmin"]],
    xmax = eL[["xmax"]],
    ymin = eL[["ymin"]],
    ymax = eL[["ymax"]],
    n_valid_cells = sum(!is.na(terra::values(a15)))
  )
)

readr::write_csv(meta, file.path(DIR_PROC, "poverty_construction_metadata.csv"))

say(
  "01_data_construction.R done in %.1f minutes",
  as.numeric(difftime(Sys.time(), t0, units = "mins"))
)
