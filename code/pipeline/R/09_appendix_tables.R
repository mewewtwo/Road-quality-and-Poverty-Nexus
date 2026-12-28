# Format appendix tables A1-A4 from the CSVs produced by stages 03, 03b, 05 and 07.
if (!exists("fmt_p")) source("R/00_setup.R")
source("R/functions_tables.R")
suppressPackageStartupMessages({library(dplyr); library(readr); library(tibble)})

rt <- function(f) read_csv(file.path(DIR_TAB, f), show_col_types = FALSE, progress = FALSE)
region_short <- function(x) {
  vapply(as.character(x), function(s) {
    if (grepl("^CORDILLERA", s)) return("CAR")
    if (grepl("^NATIONAL CAPITAL", s)) return("NCR")
    if (grepl("^AUTONOMOUS REGION IN MUSLIM", s)) return("ARMM")
    if (grepl("^NEGROS ISLAND", s)) return("NIR")
    m <- regmatches(s, regexec("^REGION ([IVX]+(?:-[AB])?)", s))[[1]]
    if (length(m) == 2) m[2] else s
  }, character(1), USE.NAMES = FALSE)
}

# A1. Construction of the analytical sample (composition by stage)
comp <- rt("Table_S3_4_composition.csv")
stopifnot(all(c("Stage", "N", "Pov 2015", "Pov 2018", "dPov 15-18", "IRI 2015",
                "Built-up 2010", "Pop 2015", "Area km2") %in% names(comp)))
tA1 <- comp %>%
  filter(!grepl("^Sensitivity", Stage)) %>%
  transmute(Stage, N = fmt_n(N),
            `Pov 2015` = fmt_num(`Pov 2015`, 3), `Pov 2018` = fmt_num(`Pov 2018`, 3),
            `ΔPov 15–18` = fmt_num(`dPov 15-18`, 3),
            `IRI 2015` = dash_na(fmt_num(`IRI 2015`, 2)),
            `Built-up 2010` = fmt_big(`Built-up 2010`, 0), `Pop 2015` = fmt_big(`Pop 2015`, 0),
            `Area km²` = fmt_num(`Area km2`, 1))
stopifnot(nrow(tA1) == 5, tA1$N[1] == "42,033", tA1$N[5] == "3,279")
write_table(tA1, "TableA1_sample_construction",
  "Table A1. Construction of the analytical sample",
  c("N is the number of barangays at each construction stage; every other column is a mean over the barangays at that stage for which the variable is observed, so variable-specific counts can be smaller: baseline poverty requires valid raster support (95.4% of the national frame) and the two-year change requires it in both years (93.3%).",
    "Poverty is the C4aw construction (both surfaces area-weighted over the same barangay polygon). IRI is the 2015 secondary-road length-weighted mean in m/km, shown only for stages defined by that exposure. Built-up is GHS-BUILT-S 2010 (m² per 100 m cell). Population is the 2015 series completed with a PSA fill (known for 42,032 of 42,033 barangays)."))

# A2. Regional heterogeneity (3 panels)
rs <- rt("R2_4_region_slopes.csv")
el <- rt("R2_4_region_eligibility.csv")
gw <- rt("R2_4_global_wald.csv")
pA2a <- rs %>% left_join(el %>% transmute(region = Reg_Name, N), by = "region") %>%
  transmute(Region = region_short(region), N = fmt_n(N),
            `ln IRI slope` = fmt_num(estimate, 4),
            `95% interval` = fmt_ci(CI_low, CI_high),
            p = fmt_p(p), `FDR-adjusted p` = fmt_p(p_FDR)) %>%
  arrange(Region)
pA2b <- el %>% arrange(desc(eligible), desc(N)) %>%
  transmute(Region = region_short(Reg_Name), `Analytical barangays` = fmt_n(N),
            `Distinct ln IRI values` = fmt_n(unique_ln_iri),
            `SD of ln IRI` = ifelse(is.na(sd_ln_iri), "—", fmt_num(sd_ln_iri, 3)),
            `Separate slope estimable` = ifelse(eligible, "Yes", "No"))
gw_row <- gw[!is.na(gw$F), , drop = FALSE]
stopifnot(nrow(gw_row) == 1)
pA2c <- tibble(Test = "Equality of regional ln IRI slopes (robust Wald)",
               `F` = fmt_num(gw_row$F, 2), df = fmt_n(gw_row$Df),
               `Residual df` = fmt_n(gw_row$Res.Df), p = fmt_p(gw_row$`Pr(>F)`))
write_table(list(`Panel A. Region-specific ln IRI slopes` = pA2a,
                 `Panel B. Estimation eligibility by region` = pA2b,
                 `Panel C. Joint test of equal regional slopes` = pA2c),
  "TableA2_regional_heterogeneity",
  "Table A2. Regional heterogeneity in the association between road roughness and poverty change",
  c("Panel A: region-specific ln IRI slopes from a supplementary OLS region-by-ln IRI interaction specification with the benchmark controls (not a spatial model); HC1 standard errors; FDR adjustment by Benjamini-Hochberg across the estimable slopes.",
    "Panel B: a separate regional slope requires at least 30 analytical observations, five distinct ln IRI values and non-zero within-region variation; regions with no 2015 secondary-road coverage cannot contribute a slope (coverage by region in Table A3, Panel A).",
    "Panel C: robust (HC1) Wald test that all estimable regional slopes are equal.",
    "HC1 standard errors are robust to heteroskedasticity but not to spatial correlation in the residuals, so the regional p-values are exploratory. This is a heterogeneity diagnostic and does not replace the preferred national SDM."))

# A3. Coverage and selection diagnostics (4 panels)
cv_reg <- rt("R2_5_coverage_by_region.csv") %>% arrange(desc(coverage_rate)) %>%
  transmute(Region = region_short(Reg_Name), Barangays = fmt_n(barangays),
            Covered = fmt_n(covered), Uncovered = fmt_n(uncovered),
            `Coverage rate` = fmt_pct(coverage_rate))
cv_cmp <- rt("R2_5_covered_vs_uncovered.csv") %>%
  transmute(Variable = var_label(variable),
            `N covered` = fmt_n(N_covered), `Mean covered` = fmt_num(mean_covered, 3),
            `N uncovered` = fmt_n(N_uncovered), `Mean uncovered` = fmt_num(mean_uncovered, 3),
            Difference = fmt_num(difference, 3), `95% interval` = fmt_ci(CI_low, CI_high),
            p = fmt_p(p), SMD = fmt_num(SMD, 2))
cv_log <- rt("R2_5_coverage_logit.csv") %>%
  transmute(Term = var_label(term), Estimate = fmt_num(estimate, 3),
            `SE (HC1)` = fmt_num(se_HC1, 3), z = fmt_num(z, 2), p = fmt_p(p),
            `Odds ratio` = fmt_num(odds_ratio, 3), `OR 95% interval` = fmt_ci(OR_low, OR_high))
cv_ipw <- rt("R2_5_ipw_balance.csv") %>%
  transmute(Variable = var_label(variable), `SMD unweighted` = fmt_num(SMD_unweighted, 3),
            `SMD IPW` = fmt_num(SMD_IPW, 3), `SMD IPW (capped)` = fmt_num(SMD_IPW_trimmed, 3))
ipwd <- rt("R2_5_ipw_diagnostics.csv")
n_zero <- sum(rt("R2_5_coverage_by_region.csv")$covered == 0)
write_table(list(`Panel A. Coverage by region` = cv_reg,
                 `Panel B. IRI-observed versus non-observed barangays` = cv_cmp,
                 `Panel C. Survey-inclusion logit` = cv_log,
                 `Panel D. Covariate balance under inverse-probability weighting` = cv_ipw),
  "TableA3_coverage_selection",
  "Table A3. Coverage of the 2015 secondary-road IRI survey and selection diagnostics",
  c("Covered = intersecting the 2015 secondary-road IRI survey with a positive length-weighted IRI; it refers to road-survey coverage, not data availability.",
    "Panel B row Ns differ because each variable is compared over all barangays for which it is observed: the poverty level and change require valid raster support (95.4% and 93.3% of the national frame), population is known for 42,032 of 42,033 barangays, and built-up area and barangay area are complete.",
    sprintf("Panel C: logit on %s barangays with complete covariates, HC1 standard errors; region fixed effects are excluded because %d regions have no 2015 secondary-road coverage at all, which would produce complete separation (Panel A).",
            fmt_n(ipwd$N_logit), n_zero),
    sprintf("Panel D compares the covered sample, weighted by 1/p̂, with the full eligible frame, the population those weights reweight towards; the unadjusted covered-versus-uncovered contrast is Panel B. Capped weights use the 99th percentile. SMDs use the square root of the average of the two group variances, recalculated for each weighting scheme. Weights are heavy-tailed (maximum %s; effective sample size %s%% of the covered sample).",
            fmt_num(ipwd$weight_max, 0), fmt_num(100 * ipwd$ESS_share, 0)),
    sprintf("The weights are a balance diagnostic, not an estimator: with %d regions at zero coverage the positivity condition fails, so no reweighting can recover a national estimand, and the principal estimates apply to the covered analytical sample.", n_zero),
    "SMD = standardised mean difference."))

# A4. Raster support validation and measurement sensitivity (5 panels)
sup <- rt("R2_6_raster_support_summary.csv")
stopifnot(all(c("with_paired_support", "dominant_cell_pairs_c4aw", "full_support_units_c4aw") %in% names(sup)))
pA4a <- tibble(
  Statistic = c("Covered barangays",
                "  with complete two-year C4aw support",
                "  without complete two-year support",
                "Distinct dominant (largest-overlap) 2015 x 2018 cell pairs",
                "Distinct full cell-set combinations (all intersecting cells, both years)",
                "Distinct centroid-cell pairs (legacy C0 extraction)",
                "Mean 2015 cells per barangay",
                "Mean 2018 cells per barangay"),
  Value = c(fmt_n(sup$barangays), fmt_n(sup$with_paired_support), fmt_n(sup$without_paired_support),
            fmt_n(sup$dominant_cell_pairs_c4aw), fmt_n(sup$full_support_units_c4aw), fmt_n(sup$centroid_cell_pairs_c0),
            sprintf("%s (N = %s)", fmt_num(sup$mean_cells_2015, 2), fmt_n(sup$n_cells_2015)),
            sprintf("%s (N = %s)", fmt_num(sup$mean_cells_2018, 2), fmt_n(sup$n_cells_2018))))
pv <- rt("psa_validation.csv") %>% filter(construction == "C4aw")
pA4b <- pv %>% transmute(Year = year, Level = level, N = fmt_n(N),
                         Correlation = fmt_num(correlation, 3), RMSE = fmt_num(RMSE, 3),
                         MAE = fmt_num(MAE, 3), Bias = fmt_num(bias, 3),
                         Slope = fmt_num(slope, 2), `R²` = fmt_num(R2, 3),
                         `Sign agreement` = dash_na(fmt_pct(sign_agreement)))
mcs <- rt("generated_outcome_mc.csv")
mci <- rt("generated_outcome_mc_inference.csv")
key <- c("construction", "err_corr", "rho_within")
stopifnot(nrow(mcs) == 2L * length(MC_ERR_CORR) * length(MC_RHO_W), nrow(mcs) == nrow(mci), !anyDuplicated(mcs[key]),
          !anyDuplicated(mci[key]), all(mci$n_replayed_eigen == 3L),
          all(is.finite(mci$se_eigen) & mci$se_eigen > 0))
pA4c <- mcs %>%
  inner_join(mci %>% select(construction, err_corr, rho_within, n_draws, se_eigen, share_sig_eigen),
             by = c(key, "n_draws")) %>%
  arrange(desc(construction == "C4aw"), err_corr, desc(rho_within)) %>%
  transmute(Construction = ifelse(construction == "C0", paste0("Legacy C0, run ", match(rho_within, c(1, 0.5, 0))), construction),
            `Error corr. (2015, 2018)` = fmt_num(err_corr, 1),
            `Within-unit corr.` = ifelse(construction == "C0", "\u2014", fmt_num(rho_within, 1)),
            N = fmt_n(N),
            `Baseline (structural coef.)` = fmt_num(baseline, 4), `Mean estimate` = fmt_num(mean, 4),
            `2.5%–97.5% quantiles` = fmt_ci(q025, q975),
            `Median replay SE` = fmt_num(se_eigen, 4),
            `Share above replay threshold` = fmt_pct(share_sig_eigen),
            `Draws completed` = sprintf("%s of %s", fmt_n(n_draws), fmt_n(MC_DRAWS)))
stopifnot(nrow(pA4c) == nrow(mcs))
pm <- rt("psa_model.csv")
pA4d <- pm %>%
  transmute(Quantity = inference_quantity, `N (panel / estimation)` = sprintf("%s / %s", fmt_n(N_panel), fmt_n(N_estimation)),
            Estimate = fmt_num(estimate, 4), `95% interval` = fmt_ci(CI_low, CI_high, 4), p = fmt_p(p),
            rho = fmt_num(rho, 3), `Residual Moran p` = fmt_p(residual_Moran_p))
support <- rt("robustness_support.csv")
stopifnot(nrow(support) == 3L, setequal(support$support, c("barangay", "pixel_cluster", "municipal_native")),
          all(support$inference_quantity == "LeSage-Pace direct impact"))
pA4e <- support %>%
  transmute(Support = dplyr::recode(support, barangay = "Barangay", pixel_cluster = "Dominant cell pair",
                             municipal_native = "Municipality (ADM3)"),
            N = fmt_n(N), `Direct impact` = fmt_num(estimate, 4),
            `95% interval` = fmt_ci(CI_low, CI_high, 4), p = fmt_p(p))
write_table(list(`Panel A. Raster support reconciliation` = pA4a,
                 `Panel B. Municipality-level validation against official PSA small-area estimates` = pA4b,
                 `Panel C. Monte Carlo measurement-error sensitivity of the structural ln IRI coefficient` = pA4c,
                 `Panel D. Re-estimation with the official PSA municipal outcome (no raster poverty in the outcome)` = pA4d,
                 `Panel E. Direct ln IRI impacts across raster-based spatial units` = pA4e),
  "TableA4_raster_validation",
  "Table A4. Raster support validation and measurement sensitivity",
  c("Panel A: covered barangays of the 2015 secondary-road survey. The 2012/2015 and 2018 poverty grids differ in resolution and origin; the C4aw construction area-weights both surfaces over the same barangay polygon. Cell counts exclude barangays without a support identifier; the centroid-cell pairs are those of the legacy published extraction and are shown for comparison.",
    "Panel B compares area-weighted C4aw municipal aggregates with official PSA estimates. The initial sample requires a 2015 raster value. Annual means use available values in each year. Bias is raster minus PSA. The slope regresses PSA on the raster aggregate. This measures agreement with the official series, not an exact reconstruction of it. Agreement is lower for the 2015\u20132018 change than for either level.",
    sprintf("Panel C examines sensitivity to measurement error. Each legacy C0 observation uses one cell per year. The three runs per correlation repeat that design. For each scenario, %s draws are attempted. The simulations perturb both poverty endpoints with spatially structured shocks drawn at the dominant raster-cell-pair level (unbounded Gaussian shocks with scenario SDs of 0.1248 in 2015 and 0.2264 in 2018), re-difference the outcome, perturb the baseline consistently and refit the SDM. The baseline, mean and quantiles describe the structural ln IRI coefficient. Each scenario uses one common standard error, the median analytic standard error from the first three completed draws refitted by the eigen method. The share approximates the fraction of completed draws whose absolute coefficient exceeds 1.96 times that common standard error. This is a sensitivity diagnostic.", fmt_n(MC_DRAWS)),
    "C0 (legacy) extracts one raster cell per barangay, so the within-unit error correlation does not change its perturbation scale; its three rows per error correlation are independent replicates of the same scenario.",
    "Panel D: the SDM re-estimated at the municipal scale with the official PSA poverty series as outcome and baseline (no raster poverty enters the outcome); municipal controls are aggregated from the completed barangay population series; queen weights are rebuilt on the municipal polygons of road-covered municipalities.",
    "Panel E averages the baseline sample within dominant raster cell pairs or ADM3 municipalities. N counts units with queen neighbors.",
    NOTE_IMPACT, NOTE_W))

cat("09_appendix_tables.R complete: Tables A1-A4 written to", DIR_TAB, "\n")
