# Appendix diagnostics for regional slopes (A2), road coverage (A3) and raster support (A4).
source("R/00_setup.R")
suppressPackageStartupMessages({
  library(sf)
  library(dplyr)
  library(readr)
  library(tibble)
  library(lmtest)
  library(sandwich)
})

OUTCOME_BASE <- "dpov_1518_c4aw"
CONTROLS <- c("pov2015_c4aw", "ln_built_mean", "ln_pop2015")
IRI_VAR <- IRI_PRIMARY

message("Loading barangay dataset")
bgy <- st_read(file.path(DIR_PROC, "barangay_analysis.gpkg"), quiet = TRUE)

# Road coverage and selection (A3)
message("Coverage diagnostics")
coverage_data <- bgy |>
  mutate(
    iri_covered = !is.na(.data[[IRI_VAR]]) & .data[[IRI_VAR]] > 0,
    ln_area = log(pmax(bgy_area_km2, 1e-6))
  )

# Use the PSA-supplemented series so the coverage model is not restricted
# to barangays with population in the original analysis frame.
pop_full <- read_pop_full() |>
  rename(pop2015_full = pop2015)

coverage_data <- coverage_data |>
  left_join(pop_full, by = "Bgy_Code") |>
  mutate(pop2015 = pop2015_full, ln_pop2015 = log(pmax(pop2015_full, 1))) |>
  select(-pop2015_full)

stopifnot(nrow(coverage_data) == 42033L, !anyDuplicated(coverage_data$Bgy_Code),
          sum(coverage_data$iri_covered) == 3458L, sum(is.finite(coverage_data$pop2015)) == 42032L)
coverage_summary <- coverage_data |>
  st_drop_geometry() |>
  summarise(
    total_barangays = n(),
    covered = sum(iri_covered),
    uncovered = sum(!iri_covered),
    coverage_rate = mean(iri_covered)
  )

write_csv(coverage_summary, file.path(DIR_TAB, "R2_5_coverage_summary.csv"))

coverage_region <- coverage_data |>
  st_drop_geometry() |>
  group_by(Reg_Name) |>
  summarise(
    barangays = n(),
    covered = sum(iri_covered),
    uncovered = sum(!iri_covered),
    coverage_rate = mean(iri_covered),
    .groups = "drop"
  ) |>
  arrange(desc(coverage_rate), Reg_Name)

write_csv(coverage_region, file.path(DIR_TAB, "R2_5_coverage_by_region.csv"))

# Covered-versus-uncovered comparisons
smd_unweighted <- function(x1, x0) {
  denom <- sqrt((var(x1) + var(x0)) / 2)
  if (!is.finite(denom) || denom == 0) {
    return(NA_real_)
  }
  (mean(x1) - mean(x0)) / denom
}

comparison_vars <- c(
  "pov2015_c4aw",
  "dpov_1518_c4aw",
  "built_mean_2010",
  "pop2015",
  "bgy_area_km2"
)

covered_comparison <- bind_rows(
  lapply(
    comparison_vars,
    function(v) {
      x1 <- coverage_data[[v]][coverage_data$iri_covered]
      x0 <- coverage_data[[v]][!coverage_data$iri_covered]
      x1 <- x1[is.finite(x1)]
      x0 <- x0[is.finite(x0)]
      tt <- t.test(x1, x0)
      tibble(
        variable = v,
        N_covered = length(x1),
        mean_covered = mean(x1),
        N_uncovered = length(x0),
        mean_uncovered = mean(x0),
        difference = mean(x1) - mean(x0),
        CI_low = unname(tt$conf.int[1]),
        CI_high = unname(tt$conf.int[2]),
        p = tt$p.value,
        SMD = smd_unweighted(x1, x0)
      )
    }
  )
)
write_csv(covered_comparison, file.path(DIR_TAB, "R2_5_covered_vs_uncovered.csv"))

# Coverage logit
# Regions with no survey coverage cause complete separation in a model with
# region indicators. Coverage is tabulated by region separately.
selection_df <- coverage_data |>
  st_drop_geometry() |>
  select(Bgy_Code, iri_covered, pov2015_c4aw, ln_built_mean, ln_pop2015, ln_area) |>
  stats::na.omit()

coverage_model <- glm(
  iri_covered ~ pov2015_c4aw + ln_built_mean + ln_pop2015 + ln_area,
  data = selection_df,
  family = binomial(link = "logit")
)

if (!isTRUE(coverage_model$converged)) {
  stop("Coverage logit did not converge.")
}

V_logit <- sandwich::vcovHC(coverage_model, type = "HC1")
ct_logit <- lmtest::coeftest(coverage_model, vcov. = V_logit)

coverage_logit <- tibble(
  term = rownames(ct_logit),
  estimate = ct_logit[, 1],
  se_HC1 = ct_logit[, 2],
  z = ct_logit[, 3],
  p = ct_logit[, 4]
) |>
  mutate(
    CI_low = estimate - 1.96 * se_HC1,
    CI_high = estimate + 1.96 * se_HC1,
    odds_ratio = exp(estimate),
    OR_low = exp(CI_low),
    OR_high = exp(CI_high)
  )

write_csv(coverage_logit, file.path(DIR_TAB, "R2_5_coverage_logit.csv"))

# Inverse-probability weights
selection_df <- selection_df |>
  mutate(
    coverage_probability = fitted(coverage_model),
    ipw = ifelse(iri_covered, 1 / coverage_probability, NA_real_)
  )

covered_ipw <- selection_df |>
  filter(iri_covered, is.finite(ipw))

# Cap weights at the 99th percentile for the trimming diagnostic.
ipw_cap <- quantile(covered_ipw$ipw, 0.99, na.rm = TRUE)

covered_ipw <- covered_ipw |>
  mutate(ipw_trimmed = pmin(ipw, ipw_cap))

ess <- function(w) {
  sum(w)^2 / sum(w^2)
}

ipw_summary <- tibble(
  N_logit = nrow(selection_df),
  N_covered = nrow(covered_ipw),
  probability_min = min(selection_df$coverage_probability),
  probability_median = median(selection_df$coverage_probability),
  probability_max = max(selection_df$coverage_probability),
  weight_min = min(covered_ipw$ipw),
  weight_mean = mean(covered_ipw$ipw),
  weight_median = median(covered_ipw$ipw),
  weight_max = max(covered_ipw$ipw),
  trim_cap_p99 = ipw_cap,
  ESS = ess(covered_ipw$ipw),
  ESS_share = ess(covered_ipw$ipw) / nrow(covered_ipw),
  ESS_trimmed = ess(covered_ipw$ipw_trimmed),
  ESS_trimmed_share = ess(covered_ipw$ipw_trimmed) / nrow(covered_ipw)
)
write_csv(ipw_summary, file.path(DIR_TAB, "R2_5_ipw_diagnostics.csv"))

write_csv(
  covered_ipw |>
    select(Bgy_Code, coverage_probability, ipw, ipw_trimmed),
  file.path(DIR_DIAG, "R2_5_ipw_weights.csv")
)

# Covariate balance before and after IPW
# IPW targets the full eligible frame. Compare weighted covered observations
# with that frame, including both covered and uncovered barangays.
weighted_smd <- function(v, w = NULL) {
  x1 <- covered_ipw[[v]]
  x0 <- selection_df[[v]]
  keep1 <- is.finite(x1)
  keep0 <- is.finite(x0)
  x1 <- x1[keep1]
  x0 <- x0[keep0]
  if (!is.null(w)) {
    w <- w[keep1]
  }
  if (length(x1) < 5 | length(x0) < 5) {
    return(NA_real_)
  }
  if (is.null(w)) {
    m1 <- mean(x1)
    v1 <- var(x1)
  } else {
    m1 <- weighted.mean(x1, w)
    v1 <- sum(w * (x1 - m1)^2) / sum(w)
  }
  m0 <- mean(x0)
  v0 <- var(x0)
  denom <- sqrt((v1 + v0) / 2)
  if (!is.finite(denom) || denom == 0) {
    return(NA_real_)
  }
  (m1 - m0) / denom
}

balance_vars <- c("pov2015_c4aw", "ln_built_mean", "ln_pop2015", "ln_area")

ipw_balance <- bind_rows(
  lapply(
    balance_vars,
    function(v) {
      tibble(
        variable = v,
        SMD_unweighted = weighted_smd(v),
        SMD_IPW = weighted_smd(v, covered_ipw$ipw),
        SMD_IPW_trimmed = weighted_smd(v, covered_ipw$ipw_trimmed)
      )
    }
  )
)
write_csv(ipw_balance, file.path(DIR_TAB, "R2_5_ipw_balance.csv"))

# Extract the three pooled road measures from stage 03.
road_file <- file.path(DIR_TAB, "robustness_road_exposure.csv")

if (file.exists(road_file)) {
  road_sensitivity <- read_csv(road_file, show_col_types = FALSE) |>
    filter(exposure %in% c("iri_lw_all", "iri_sm_all", "iri_worst_all"))
  write_csv(road_sensitivity, file.path(DIR_TAB, "R2_5_aggregation_sensitivity.csv"))
} else {
  warning(
    paste0(
      "R2_5_aggregation_sensitivity.csv not written because ",
      "robustness_road_exposure.csv is missing. Run R/03_robustness.R first."
    )
  )
}

cat("Coverage diagnostics complete\n")

# Regional slopes (A2)
message("Region-specific ln(IRI) slopes")
sample_ids_file <- file.path(DIR_DIAG, "analytical_sample_ids.csv")

if (!file.exists(sample_ids_file)) {
  stop("Run R/02_main_analysis.R first: analytical_sample_ids.csv is missing.")
}

analysis_ids <- read_csv(sample_ids_file, col_types = cols(Bgy_Code = col_character()))$Bgy_Code
stopifnot(!anyDuplicated(bgy$Bgy_Code), all(analysis_ids %in% bgy$Bgy_Code))
regional_dat <- bgy[match(analysis_ids, bgy$Bgy_Code), ]
regional_dat$ln_iri <- log(regional_dat[[IRI_VAR]])
regional_dat$Reg_Name <- droplevels(factor(regional_dat$Reg_Name))
stopifnot(!anyNA(regional_dat$Bgy_Code), !anyDuplicated(regional_dat$Bgy_Code), nrow(regional_dat) == 3279)

# Table A2 uses the stage 02 sample and the shared regional model.
source("../regional.R")
region_tables(st_drop_geometry(regional_dat), DIR_TAB)

# Raster support (A4)
message("Raster support tables")
dat <- bgy |>
  filter(!is.na(.data[[IRI_VAR]]), .data[[IRI_VAR]] > 0)

# Exclude missing IDs from counts. C0 uses centroid pairs, C4aw uses dominant
# cell pairs, and exact support records every intersecting cell in both years.
support_table <- dat |>
  st_drop_geometry() |>
  summarise(
    barangays = n(),
    with_paired_support = sum(!is.na(support_exact_c4aw)),
    without_paired_support = sum(is.na(support_exact_c4aw)),
    centroid_cell_pairs_c0 = n_distinct(pixel_stack_1518, na.rm = TRUE),
    dominant_cell_pairs_c4aw = n_distinct(pixel_stack_1518_c4aw, na.rm = TRUE),
    full_support_units_c4aw = n_distinct(support_exact_c4aw, na.rm = TRUE),
    mean_cells_2015 = mean(c4aw_ncell_2015, na.rm = TRUE),
    n_cells_2015 = sum(!is.na(c4aw_ncell_2015)),
    mean_cells_2018 = mean(c4aw_ncell_2018, na.rm = TRUE),
    n_cells_2018 = sum(!is.na(c4aw_ncell_2018))
  )

write_csv(support_table, file.path(DIR_TAB, "R2_6_raster_support_summary.csv"))

# Municipality validation
if (file.exists(file.path(DIR_INT, "frame_municipal.rds"))) {
  municipal <- readRDS(file.path(DIR_INT, "frame_municipal.rds"))
  write_csv(
    st_drop_geometry(municipal),
    file.path(DIR_TAB, "R2_6_municipality_validation.csv")
  )
}

# Appendix index
appendix_index <- tibble(
  diagnostic = c(
    "Collapsed raster cell pairs",
    "Municipality validation",
    "Monte Carlo measurement error sensitivity"
  ),
  output = c(
    "R2_6_raster_support_summary.csv",
    "R2_6_municipality_validation.csv",
    "03_robustness.R"
  )
)
write_csv(appendix_index, file.path(DIR_TAB, "R2_6_support_appendix_index.csv"))

cat("07_appendix_extensions.R complete\n")
