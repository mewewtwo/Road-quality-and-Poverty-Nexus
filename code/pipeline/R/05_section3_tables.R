# Export data sources, survey summaries, sample composition and spatial weights.
library(sf)
library(dplyr)
library(readr)
library(tibble)
library(spdep)
library(gt)

source("R/00_setup.R")

save_table <- function(x, name, title, note = NULL) {
  write_csv(x, file.path(DIR_TAB, paste0(name, ".csv")), na = "")
  g <- gt(x) |>
    tab_header(title = md(title)) |>
    fmt_number(columns = where(is.numeric), decimals = 3) |>
    opt_table_font(font = "Arial") |>
    tab_options(table.font.size = px(12), heading.title.font.size = px(14), data_row.padding = px(4))
  if (!is.null(note)) for (n in note) g <- g |> tab_source_note(md(n))
  gtsave(g, file.path(DIR_TAB, paste0(name, ".html")))
}

bgy    <- st_read(F_ANALYSIS, quiet = TRUE)
frame  <- st_drop_geometry(bgy)
roads  <- readRDS(file.path(DIR_PROC, "barangay_road_exposure.rds"))
mun    <- readRDS(file.path(DIR_INT, "frame_municipal.rds"))
ids    <- read_csv(file.path(DIR_DIAG, "analytical_sample_ids.csv"), show_col_types = FALSE)$Bgy_Code

# Compute survey statistics on the original segments before splitting them at barangay boundaries.
read_layer <- function(dir, yr, cls) {
  st_read(list.files(dir, "\\.shp$", full.names = TRUE), quiet = TRUE) |>
    st_zm() |>
    rename_with(tolower) |>
    mutate(iri = suppressWarnings(as.numeric(ave_iri))) |>
    st_transform(CRS_METRIC) |>
    filter(!st_is_empty(geometry), is.finite(iri), iri > 0) |>
    mutate(km = as.numeric(st_length(geometry)) / 1000) |>
    st_drop_geometry() |>
    transmute(year = yr, road_class = cls, iri, km)
}
segs <- bind_rows(
  read_layer(F_ROADS[["2015_secondary"]], 2015L, "secondary"),
  read_layer(F_ROADS[["2017_primary"]],   2017L, "primary"),
  read_layer(F_ROADS[["2019_primary"]],   2019L, "primary"),
  read_layer(F_ROADS[["2019_secondary"]], 2019L, "secondary")
)

# Data sources and survey dates
seg_n  <- segs |> count(year, road_class)
seg_km <- segs |> summarise(km = sum(km), .by = c(year, road_class))
n_1519 <- sum(seg_n$n[seg_n$year == 2019]); km_1519 <- sum(seg_km$km[seg_km$year == 2019])
table_sources <- tribble(
  ~`Data source`, ~`Native spatial support / coverage`, ~`Year(s)`,
  "Barangay boundaries (PSA/NAMRIA)", sprintf("%s polygons", fmt_n(nrow(bgy))), "Study frame (April 2016 per study records)",
  "Municipal boundaries (ADM3, PSA/NAMRIA)", sprintf("%s polygons", fmt_n(nrow(mun))), "6 November 2023",
  "DPWH secondary-road IRI", sprintf("%s segments; %s km", fmt_n(seg_n$n[seg_n$year == 2015]), fmt_n(round(seg_km$km[seg_km$year == 2015]))), "2015",
  "DPWH primary-road IRI", sprintf("%s segments; %s km", fmt_n(seg_n$n[seg_n$year == 2017]), fmt_n(round(seg_km$km[seg_km$year == 2017]))), "2017",
  "DPWH primary + secondary IRI", sprintf("%s segments; %s km", fmt_n(n_1519), fmt_n(round(km_1519))), "2019",
  "ADB gridded poverty estimates", "Year-specific raster grids (~4.8 km 2012/2015; ~3.9 km 2018); harmonised to common barangay support", "2012, 2015, 2018",
  "GHS-BUILT-S built-up surface", "100 m raster cells, aggregated to barangays", "2010 epoch",
  "PSA population (POPCEN)", "Barangay counts", "2015"
)
save_table(table_sources, "Table_S3_1_data_sources",
  "**Table. Data sources and temporal alignment**",
  c("Counts come from the study files. The barangay frame and municipal layer have different vintages.",
    "The built-up control uses the 2010 GHSL epoch (pre-dating the exposure and outcome window)."))

# IRI by survey round and road class
table_roads <- segs |>
  summarise(
    Segments = n(), km = sum(km),
    Mean = mean(iri), SD = sd(iri), Min = min(iri),
    P25 = quantile(iri, .25), Median = median(iri), P75 = quantile(iri, .75), Max = max(iri),
    .by = c(year, road_class)
  ) |>
  arrange(year, road_class) |>
  transmute(`Survey / class` = paste(year, road_class),
            Segments = fmt_n(Segments), km = fmt_n(round(km)),
            Mean, SD, Min, P25, Median, P75, Max)
save_table(table_roads, "Table_S3_2_road_surveys",
  "**Table. Segment-level International Roughness Index by survey round**",
  "Segments are standardised to roughly 100 m; IRI in m/km; unweighted per-segment statistics (near-identical to length-weighted values given equal segment lengths).")

# Sample flow
regions_of <- function(d) length(unique(d$Reg_Name))
s_any  <- frame |> semi_join(roads |> filter(road_km > 0), by = "Bgy_Code")
s_2015 <- frame |> filter(!is.na(iri_lw_2015s), iri_lw_2015s > 0)
s_cc   <- s_2015 |> filter(complete.cases(across(all_of(c(OUTCOME, CONTROLS)))))
s_est  <- frame |> filter(Bgy_Code %in% ids)
steps <- list(frame, s_any, s_2015, s_cc, s_est)
table_flow <- tibble(
  Step = 0:4,
  Criterion = c("National barangay universe (PSA/NAMRIA boundary file)",
                "Intersects any DPWH roughness survey (2015, 2017 or 2019)",
                "Intersects the 2015 secondary-road survey",
                "Non-missing outcome and covariates",
                "Drop queen-contiguity isolates required by the weights matrix"),
  Barangays = sapply(steps, nrow),
  Dropped = c(NA, -diff(sapply(steps, nrow))),
  Regions = sapply(steps, regions_of)
)
save_table(table_flow |> mutate(Barangays = fmt_n(Barangays),
                                Dropped = ifelse(is.na(Dropped), "", fmt_n(Dropped))),
  "Table_S3_3_sample_flow", "**Table. Construction of the estimation sample**",
  "Steps 1 and 2 are alternative filters on the universe (step 2 does not require step 1); steps 3 and 4 are sequential within step 2.")

# Sample composition
# Use the PSA-supplemented series for stage totals and the national population denominator.
pop_full <- read_pop_full() |> rename(pop_full = pop2015)
frame <- frame |> left_join(pop_full, by = "Bgy_Code")
pop_nat_total <- sum(pop_full$pop_full, na.rm = TRUE)
# Report baseline IRI only for stages defined by 2015 road coverage.
comp_row <- function(d, label, show_iri = TRUE) {
  m <- function(v) mean(d[[v]], na.rm = TRUE)
  tibble(
    Stage = label, N = nrow(d),
    `Pov 2015` = m("pov2015_c4aw"), `Pov 2018` = m("pov2018_c4aw"),
    `dPov 15-18` = m("dpov_1518_c4aw"),
    `IRI 2015` = if (show_iri) m("iri_lw_2015s") else NA_real_,
    `Built-up 2010` = m("built_mean_2010"),
    `Pop 2015` = m("pop_full"),
    `Area km2` = m("bgy_area_km2"),
    `% nat. pop` = 100 * sum(d$pop_full, na.rm = TRUE) / pop_nat_total
  )
}
s_sens <- frame |>
  filter(!is.na(iri_lw_1517), iri_lw_1517 > 0) |>
  filter(complete.cases(across(all_of(c(OUTCOME, "pov2015_c4aw", "ln_built_mean", "ln_pop2015")))))
s_any  <- frame |> semi_join(roads |> filter(road_km > 0), by = "Bgy_Code")
s_2015 <- frame |> filter(!is.na(iri_lw_2015s), iri_lw_2015s > 0)
s_cc   <- s_2015 |> filter(complete.cases(across(all_of(c(OUTCOME, CONTROLS)))))
s_est  <- frame |> filter(Bgy_Code %in% ids)
table_comp <- bind_rows(
  comp_row(frame, "Universe", show_iri = FALSE),
  comp_row(s_any, "Any survey", show_iri = FALSE),
  comp_row(s_2015, "2015 secondary"),
  comp_row(s_cc, "Complete cases"),
  comp_row(s_est, "Estimation sample"),
  comp_row(s_sens, "Sensitivity (2015+2017), complete cases", show_iri = FALSE)
)
# Each share uses the preceding stage as its denominator. The sensitivity sample uses the national frame.
table_comp <- table_comp |>
  mutate(`% prev. stage` = 100 * `% nat. pop` /
           c(100, `% nat. pop`[seq_len(n() - 2)], `% nat. pop`[1]))
save_table(table_comp |> mutate(N = fmt_n(N)),
  "Table_S3_4_composition", "**Table. Sample composition at each construction stage (means)**",
  c(sprintf("Population combines pipeline values with a PSA-source fill from the full national frame; known for %s of %s barangays (total %s, 99.98%% of the official 2015 census count), so the national-population share uses a near-complete denominator.",
            fmt_n(sum(is.finite(frame$pop_full))), fmt_n(nrow(frame)), fmt_n(round(pop_nat_total))),
    "Poverty measures are the common-support C4aw construction; IRI is the 2015 secondary length-weighted mean, shown only for stages defined by that exposure."))

# Contiguity on the estimation sample
samp <- bgy |> filter(Bgy_Code %in% ids)
nb_q <- poly2nb(samp, queen = TRUE)
pts  <- suppressWarnings(st_point_on_surface(st_geometry(samp)))
nb_k <- knn2nb(knearneigh(pts, k = 5), sym = TRUE)
nb_qa <- nb_q; attr(nb_qa, "region.id") <- as.character(seq_len(nrow(samp)))
nb_ka <- nb_k; attr(nb_ka, "region.id") <- as.character(seq_len(nrow(samp)))
nb_h <- union.nb(nb_qa, nb_ka)
w_col <- function(nb) {
  cd <- card(nb); tb <- table(cd)
  c(`Nonzero links` = fmt_n(sum(cd)),
    `% nonzero` = sprintf("%.3f%%", 100 * sum(cd) / length(cd)^2),
    `Avg links` = sprintf("%.2f", mean(cd)),
    `Components` = fmt_n(n.comp.nb(nb)$nc),
    `Least connected` = sprintf("%s barangays with %s", fmt_n(tb[[1]]), names(tb)[1]),
    `Most connected` = sprintf("%s with %s", fmt_n(tb[[length(tb)]]), names(tb)[length(tb)]))
}
table_w <- tibble(Statistic = names(w_col(nb_q)),
                  Queen = w_col(nb_q), `kNN-5` = w_col(nb_k),
                  `Hybrid (queen U kNN-5)` = w_col(nb_h))
save_table(table_w, "Table_S3_5_contiguity",
  sprintf("**Table. Neighbourhood structure of the candidate weight matrices (N = %s)**", fmt_n(nrow(samp))),
  "All matrices use the estimation sample and row-standardised weights. Queen contiguity is the prespecified matrix.")

# Use the national frame for both exposure definitions, before estimation filters.
stat_row <- function(x, label) {
  x <- x[is.finite(x)]
  tibble(Measure = label, N = fmt_n(length(x)), Mean = mean(x), SD = sd(x),
         P25 = quantile(x, .25), Median = median(x), P75 = quantile(x, .75),
         Minimum = min(x), Maximum = max(x))
}
table_recon <- bind_rows(
  stat_row(frame$bgy_area_km2, "Barangay area (km²)"),
  stat_row(frame$iri_lw_2015s[frame$iri_lw_2015s > 0], "2015 secondary-road IRI (m/km)"),
  stat_row(frame$iri_lw_all[frame$iri_lw_all > 0], "Pooled road IRI (m/km)")
)
save_table(table_recon, "Table_S3_6_reconstructed_descriptives",
  "**Table. Barangay area and road roughness under baseline and pooled survey coverage**",
  "Each IRI is the mean weighted by segment length within the barangay. The pooled measure combines 2015, 2017 and 2019. Counts precede complete-case and spatial exclusions.")

cat("05_section3_tables.R complete\n")
