# Sensitivity analyses for poverty measurement, spatial weights, road exposure and coverage.
library(sf)
library(dplyr)
library(readr)
library(tibble)
library(spdep)
library(spatialreg)
library(readxl)

source("R/00_setup.R")
source("R/functions_spatial.R")

# Use Matrix for large robustness samples to avoid expensive eigen decomposition.
N_EIGEN_MAX <- 5000
fit_method  <- function(n) if (n <= N_EIGEN_MAX) "eigen" else "Matrix"

# 0. Inputs
bgy <- st_read(file.path(DIR_PROC, "barangay_analysis.gpkg"), quiet = TRUE)
bgy$ln_area <- log(pmax(bgy$bgy_area_km2, 1e-6))
mun    <- readRDS(file.path(DIR_INT, "frame_municipal.rds"))        # ADM3 polygons, key ADM3_PCODE
radius <- if (file.exists(F_RADIUS)) readRDS(F_RADIUS) else NULL
if (is.null(radius)) message("No radius input. Skipping the optional buffer models.")

# Reuse stage 02 sample IDs or rebuild them from the complete cases.
f_ids <- file.path(DIR_DIAG, "analytical_sample_ids.csv")
if (file.exists(f_ids)) {
  ids <- read_csv(f_ids, col_types = cols(Bgy_Code = col_character()))$Bgy_Code
} else {
  s <- bgy[!is.na(bgy[[IRI_PRIMARY]]) & bgy[[IRI_PRIMARY]] > 0, ]
  s <- s[complete.cases(st_drop_geometry(s)[, c(OUTCOME, CONTROLS)]), ]
  ids <- queen_weights(s)$data$Bgy_Code
}
stopifnot(length(ids) == 3279L, !anyNA(ids), !anyDuplicated(ids), !anyDuplicated(bgy$Bgy_Code),
          all(ids %in% bgy$Bgy_Code))
dat <- bgy[match(ids, bgy$Bgy_Code), ]
dat$ln_iri   <- log(dat[[IRI_PRIMARY]])
dat$Reg_Name <- droplevels(factor(dat$Reg_Name))
qw <- queen_weights(dat); stopifnot(nrow(qw$data) == length(ids))
dat <- qw$data; nb_queen <- qw$nb; lw <- qw$listw
N_REC <- nrow(dat)
cat(sprintf("analytical sample N = %d (queen links %d)\n", N_REC, sum(card(nb_queen))))

# 1. Poverty construction
# Pair each outcome with its own 2015 baseline and rebuild queen weights on complete cases.
# AIC values cannot be compared across different outcomes or samples.
F_LADDER <- dpov ~ ln_iri + pov_base + ln_built_mean + ln_pop2015 + Reg_Name
D_LADDER <- ~ ln_iri + pov_base + ln_built_mean + ln_pop2015
ladder_spec <- tribble(
  ~construction_id, ~model, ~outcome,          ~baseline,       ~description,
  "C0_legacy_SAC",  "SAC",  "dpov_1518",       "pov2015_p",     "Earlier centroid specification (SAC) using nearest-neighbour samples of the native 2015 and 2018 grids at EPSG:3857 centroids",
  "C0_legacy_SDM",  "SDM",  "dpov_1518",       "pov2015_p",     "Earlier centroid specification (SDM) using the same native grid samples as the SAC model",
  "C0",             "SDM",  "dpov_C0",         "c0_15",         "Centroid re-extraction in EPSG:4326 from both native grids (no resampling)",
  "C1a",            "SDM",  "dpov_C1a",        "c1_15",         "2018 surface resampled to the 2015 grid, nearest neighbour; baseline = native 2015",
  "C1b",            "SDM",  "dpov_C1b",        "c1_15",         "2018 surface resampled to the 2015 grid, bilinear; baseline = native 2015",
  "C1c",            "SDM",  "dpov_C1c",        "c1_15",         "2018 surface area-averaged onto the 2015 grid; baseline = native 2015",
  "C2a",            "SDM",  "dpov_C2a",        "c2n_15",        "2015 surface resampled to the 2018 grid, nearest neighbour; baseline = 2015 on the 2018 grid",
  "C2b",            "SDM",  "dpov_C2b",        "c2b_15",        "2015 surface resampled to the 2018 grid, bilinear; baseline = 2015 on the 2018 grid",
  "C3",             "SDM",  "dpov_C3",         "c3_15",         "Both surfaces area-averaged onto a neutral 5 km equal-area (LAEA) grid; baseline = 2015 on that grid",
  "C4aw",           "SDM",  "dpov_1518_c4aw",  "pov2015_c4aw",  "Both surfaces area-weighted over the same barangay polygon")

ladder <- list(); fit_c4aw <- NULL; imp_c4aw <- NULL
for (i in seq_len(nrow(ladder_spec))) {
  sp <- ladder_spec[i, ]
  ok <- !is.na(bgy[[IRI_PRIMARY]]) & bgy[[IRI_PRIMARY]] > 0 &
        complete.cases(st_drop_geometry(bgy)[, c(sp$outcome, sp$baseline, "ln_built_mean", "ln_pop2015", "Reg_Name")])
  d <- bgy[ok, ]
  d$dpov <- d[[sp$outcome]]; d$pov_base <- d[[sp$baseline]]
  d$ln_iri <- log(d[[IRI_PRIMARY]]); d$Reg_Name <- droplevels(factor(d$Reg_Name))
  q <- queen_weights(d); d <- q$data; d$Reg_Name <- droplevels(d$Reg_Name)
  if (sp$model == "SAC") {
    fit <- sacsarlm(F_LADDER, data = d, listw = q$listw, method = "eigen", zero.policy = TRUE)
  } else {
    fit <- lagsarlm(F_LADDER, data = d, listw = q$listw, Durbin = D_LADDER,
                                method = fit_method(nrow(d)), zero.policy = TRUE)
  }
  imp <- impacts_tidy(fit, q$listw, R = IMPACT_DRAWS, seed = SEED)
  ladder[[i]] <- bind_cols(sp[, c("construction_id", "description")],
                           road_row(fit, imp, q$listw, nrow(d), sp$model, "queen"),
                           tibble(outcome_series = sp$outcome, baseline_series = sp$baseline,
                                  n_complete_case = sum(ok), isolates_dropped = sum(ok) - nrow(d),
                                  covariance = ifelse(sp$model == "SAC" | nrow(d) <= N_EIGEN_MAX,
                                                      "analytic (eigen)", "numerical Hessian (Matrix)")))
  if (sp$construction_id == "C4aw") { fit_c4aw <- fit; imp_c4aw <- imp; dat_c4aw <- d; lw_c4aw <- q$listw }
  cat(sprintf("  %-14s N = %5d  direct %+.5f [%+.5f, %+.5f] p = %.3f\n", sp$construction_id, nrow(d),
              imp$direct[imp$variable == "ln_iri"], imp$direct_lo[imp$variable == "ln_iri"],
              imp$direct_hi[imp$variable == "ln_iri"], imp$direct_p[imp$variable == "ln_iri"]))
}
ladder <- bind_rows(ladder) |>
  mutate(road_estimate_quantity = inference_quantity,
         AIC_note = "raw AIC; not comparable across rungs (different N and outcome series)")
write_csv(ladder, file.path(DIR_TAB, "robustness_poverty_construction.csv"))
stopifnot(identical(dat_c4aw$Bgy_Code, dat$Bgy_Code))

# 2. Alternative support
# Average the same sample by dominant cell pair or municipality without weighting.
# Build queen weights on the merged pixel polygons or ADM3 boundaries.
modal <- function(x) names(which.max(table(x)))
support <- list()
support$barangay <- bind_cols(tibble(support = "barangay"), road_row(fit_c4aw, imp_c4aw, lw_c4aw, N_REC, "SDM", "queen"),
                              tibble(n_units_in = N_REC, outcome_scale_note = "barangay change in poverty score (record)"))

pix <- dat[!is.na(dat$pixel_stack_1518_c4aw) & dat$pixel_stack_1518_c4aw != "NA_NA", ]
pagg <- st_drop_geometry(pix) |> group_by(pixel_stack_1518_c4aw) |>
  summarise(across(c(ln_iri, dpov_1518_c4aw, pov2015_c4aw, ln_built_mean, ln_pop2015), mean),
            Reg_Name = modal(as.character(Reg_Name)), n_bgy = n(), .groups = "drop")
pgeo <- pix[, "pixel_stack_1518_c4aw"] |> group_by(pixel_stack_1518_c4aw) |> summarise(.groups = "drop")  # st_union per cluster
pix  <- pgeo |> left_join(pagg, by = "pixel_stack_1518_c4aw")
pix$Reg_Name <- factor(pix$Reg_Name)
q <- queen_weights(pix); pix <- q$data; pix$Reg_Name <- droplevels(pix$Reg_Name)
fit <- lagsarlm(FORMULA_MAIN, data = pix, listw = q$listw, Durbin = DURBIN_SET, method = "eigen", zero.policy = TRUE)
imp <- impacts_tidy(fit, q$listw, R = IMPACT_DRAWS, seed = SEED)
support$pixel <- bind_cols(tibble(support = "pixel_cluster"), road_row(fit, imp, q$listw, nrow(pix), "SDM", "queen on union polygons"),
                           tibble(n_units_in = nrow(pagg),
                                  outcome_scale_note = "cluster mean of the barangay change; variance shrinks with aggregation, AIC not comparable"))

# Raster-based municipal outcomes. Section 6 uses official PSA estimates.
magg <- st_drop_geometry(dat) |> filter(!is.na(mun_pcode)) |> group_by(mun_pcode) |>
  summarise(across(c(ln_iri, dpov_1518_c4aw, pov2015_c4aw, ln_built_mean, ln_pop2015), mean),
            Reg_Name = modal(as.character(Reg_Name)), n_bgy = n(), .groups = "drop")
mn <- mun[match(magg$mun_pcode, mun$ADM3_PCODE), "ADM3_PCODE"]
stopifnot(!any(is.na(mn$ADM3_PCODE)))
mn <- bind_cols(mn, magg); mn$Reg_Name <- factor(mn$Reg_Name)
q <- queen_weights(mn); mn <- q$data; mn$Reg_Name <- droplevels(mn$Reg_Name)
fit <- lagsarlm(FORMULA_MAIN, data = mn, listw = q$listw, Durbin = DURBIN_SET, method = "eigen", zero.policy = TRUE)
imp <- impacts_tidy(fit, q$listw, R = IMPACT_DRAWS, seed = SEED)
support$muni <- bind_cols(tibble(support = "municipal_native"), road_row(fit, imp, q$listw, nrow(mn), "SDM", "queen on ADM3 polygons"),
                          tibble(n_units_in = nrow(magg),
                                 outcome_scale_note = "municipal mean of the barangay change (raster-derived); AIC not comparable"))
support <- bind_rows(support)
write_csv(support, file.path(DIR_TAB, "robustness_support.csv"))

# 3. Alternative spatial weights
# Queen is the baseline. Omit the AIC difference when dropping rook isolates changes the sample.
n <- nrow(dat)
nb_knn5  <- knn_nb(dat, 5)
nb_knn10 <- knn_nb(dat, 10)
nb_rook  <- poly2nb(dat, queen = FALSE)
nb_q <- nb_queen; attr(nb_q, "region.id") <- as.character(seq_len(n))     # align ids before the union
nb_k <- nb_knn5;  attr(nb_k, "region.id") <- as.character(seq_len(n))
nb_hybrid <- union.nb(nb_q, nb_k)
W_LIST <- list(queen = nb_queen, knn5 = nb_knn5, hybrid_queen_knn5 = nb_hybrid, rook = nb_rook, knn10 = nb_knn10)
W_ROLE <- c(queen = "prespecified weights matrix", knn5 = "main comparison", hybrid_queen_knn5 = "main comparison",
            rook = "appendix", knn10 = "appendix")

wrows <- list()
for (w in names(W_LIST)) {
  nbw <- W_LIST[[w]]; dw <- dat
  repeat {                                                   # rook may leave isolates: drop iteratively
    iso <- card(nbw) == 0
    if (!any(iso)) break
    nbw <- subset(nbw, !iso); dw <- dw[!iso, ]
  }
  dw$Reg_Name <- droplevels(dw$Reg_Name)
  lww <- nb2listw(nbw, style = "W")
  cd  <- card(nbw)
  ols <- lm(FORMULA_MAIN, data = st_drop_geometry(dw))
  mo  <- moran.test(dw[[OUTCOME]], lww, zero.policy = TRUE, alternative = "two.sided")
  mr  <- lm.morantest(ols, lww, zero.policy = TRUE, alternative = "two.sided")
  fit <- lagsarlm(FORMULA_MAIN, data = dw, listw = lww, Durbin = DURBIN_SET, method = "eigen", zero.policy = TRUE)
  imp <- impacts_tidy(fit, lww, R = IMPACT_DRAWS, seed = SEED)
  set.seed(SEED)
  rmc <- moran.mc(residuals(fit), lww, nsim = MORAN_PERM, zero.policy = TRUE, alternative = "two.sided")
  r   <- imp[imp$variable == "ln_iri", ]
  wrows[[w]] <- tibble(
    W = w, role = W_ROLE[[w]], N = nrow(dw), model = "SDM",
    nonzero_links = sum(cd), pct_nonzero = 100 * sum(cd) / nrow(dw)^2,
    avg_neighbors = mean(cd), min_neighbors = min(cd), max_neighbors = max(cd),
    components = n.comp.nb(nbw)$nc,
    outcome_Moran = unname(mo$estimate[1]), OLS_resid_Moran = unname(mr$estimate[1]),
    SDM_rho = unname(fit$rho), SDM_logLik = as.numeric(logLik(fit)), SDM_AIC = AIC(fit), SDM_BIC = BIC(fit),
    inference_quantity = "LeSage-Pace direct impact",
    lnIRI_direct = r$direct, lnIRI_direct_lo = r$direct_lo, lnIRI_direct_hi = r$direct_hi, lnIRI_direct_p = r$direct_p,
    estimate = r$direct, CI_low = r$direct_lo, CI_high = r$direct_hi, p = r$direct_p,
    lnIRI_total = r$total,
    residual_Moran = unname(rmc$statistic), residual_Moran_p = rmc$p.value)
  cat(sprintf("  %-18s N = %d  AIC %.2f  direct %+.5f [%+.5f, %+.5f] p = %.3f\n", w, nrow(dw), AIC(fit),
              r$direct, r$direct_lo, r$direct_hi, r$direct_p))
}
weights <- bind_rows(wrows) |>
  mutate(delta_AIC_vs_Queen = ifelse(N == N_REC, SDM_AIC - SDM_AIC[W == "queen"], NA_real_), .after = SDM_AIC,
         note = "Queen is the prespecified W; the table documents sensitivity and is not a selection rule. delta_AIC only where N is identical.")
write_csv(weights, file.path(DIR_TAB, "robustness_weights.csv"))

# 4. Alternative road exposure
# Fit each exposure on its complete cases. For wider radii, X and WX are nearly
# collinear, so the radius models report OLS and SAR coefficients.
expo_spec <- tribble(
  ~exposure,          ~survey_vintage,              ~road_class,            ~aggregation,                 ~geographic_rule,
  "iri_lw_2015s",     "2015",                       "secondary",            "length-weighted mean",       "segments intersecting the barangay polygon (record)",
  "iri_lw_1517",      "2015 + 2017",                "secondary + primary",  "length-weighted mean",       "segments intersecting the barangay polygon",
  "iri_lw_2019",      "2019",                       "primary + secondary",  "length-weighted mean",       "segments intersecting the barangay polygon",
  "iri_lw_primary",   "2017 + 2019",                "primary",              "length-weighted mean",       "segments intersecting the barangay polygon",
  "iri_lw_secondary", "2015 + 2019",                "secondary",            "length-weighted mean",       "segments intersecting the barangay polygon",
  "iri_lw_all",       "2015 + 2017 + 2019",         "all",                  "length-weighted mean",       "segments intersecting the barangay polygon",
  "iri_sm_all",       "2015 + 2017 + 2019",         "all",                  "simple mean of segments",    "segments intersecting the barangay polygon",
  "iri_worst_all",    "2015 + 2017 + 2019",         "all",                  "maximum segment IRI",        "segments intersecting the barangay polygon",
  "ave_iri_pub",      "studydata_calc", "unverified", "legacy study-layer field", "separate from the historical Table 3 series")

erows <- list()
for (i in seq_len(nrow(expo_spec))) {
  col <- expo_spec$exposure[i]

  if (col == IRI_PRIMARY) {
    fit <- fit_c4aw
    imp <- imp_c4aw
    d <- dat
    lw_i <- lw_c4aw
    nok <- sum(!is.na(bgy[[col]]) & bgy[[col]] > 0 &
               complete.cases(st_drop_geometry(bgy)[, c(OUTCOME, CONTROLS, "Reg_Name")]))
  } else {
    ok <- !is.na(bgy[[col]]) & bgy[[col]] > 0 &
      complete.cases(st_drop_geometry(bgy)[, c(OUTCOME, CONTROLS, "Reg_Name")])

    d <- bgy[ok, ]
    d$ln_iri <- log(d[[col]])
    d$Reg_Name <- droplevels(factor(d$Reg_Name))
    nok <- sum(ok)

    q <- queen_weights(d)
    d <- q$data
    d$Reg_Name <- droplevels(d$Reg_Name)
    lw_i <- q$listw

    fit <- fit_exposure(d, q)
    imp <- impacts_tidy(fit, lw_i)
  }
  result <- road_row(fit, imp, lw_i, nrow(d), "SDM", "queen")

  erows[[col]] <- bind_cols(
    expo_spec[i, ],
    tibble(same_estimand = TRUE),
    result,
    tibble(
      n_complete_case = nok,
      covariance = ifelse(
        nrow(d) <= N_EIGEN_MAX,
        "analytic (eigen)",
        "analytic Fisher information (sparse, Matrix fit)"
      )
    )
  )

  cat(sprintf(
    "  %-17s N = %5d  %-27s %+.5f [%+.5f, %+.5f] p = %.3f\n",
    col, nrow(d), erows[[col]]$inference_quantity,
    erows[[col]]$estimate, erows[[col]]$CI_low,
    erows[[col]]$CI_high, erows[[col]]$p
  ))
}

# radius measures: OLS and SAR (method "Matrix": N runs to ~22,000)
for (r_m in if (is.null(radius)) numeric() else c(2000, 5000, 10000)) {
  col <- sprintf("iri_lw_r%d", r_m)
  x <- radius[[col]][match(bgy$Bgy_Code, radius$Bgy_Code)]
  ok <- !is.na(x) & x > 0 & complete.cases(st_drop_geometry(bgy)[, c(OUTCOME, CONTROLS, "Reg_Name")])
  d <- bgy[ok, ]; d$ln_iri <- log(x[ok]); d$Reg_Name <- droplevels(factor(d$Reg_Name))
  q <- queen_weights(d); d <- q$data; d$Reg_Name <- droplevels(d$Reg_Name)
  ols <- lm(FORMULA_MAIN, data = st_drop_geometry(d))
  sar <- lagsarlm(FORMULA_MAIN, data = d, listw = q$listw, method = "Matrix", zero.policy = TRUE)
  co <- summary(ols)$coefficients["ln_iri", ]; cs <- summary(sar)$Coef["ln_iri", ]
  meta <- tibble(exposure = sprintf("within_%dkm", r_m / 1000), survey_vintage = "2015 + 2017 + 2019", road_class = "all",
                 aggregation = "length-weighted mean",
                 geographic_rule = sprintf("segments with midpoint within %d km of the barangay representative point", r_m / 1000),
                 same_estimand = FALSE)
  erows[[paste0("ols_", r_m)]] <- bind_cols(meta, tibble(
    N = nrow(d), model = "OLS", W = "none", inference_quantity = "OLS coefficient",
    estimate = co[1], CI_low = co[1] - 1.96 * co[2], CI_high = co[1] + 1.96 * co[2], p = co[4],
    beta_structural = co[1], se_structural = co[2], p_structural = co[4], logLik = as.numeric(logLik(ols)), AIC = AIC(ols),
    n_complete_case = sum(ok), covariance = "OLS"))
  erows[[paste0("sar_", r_m)]] <- bind_cols(meta, tibble(
    N = nrow(d), model = "SAR", W = "queen", inference_quantity = "SAR coefficient",
    estimate = cs[1], CI_low = cs[1] - 1.96 * cs[2], CI_high = cs[1] + 1.96 * cs[2], p = cs[4],
    beta_structural = cs[1], se_structural = cs[2], p_structural = cs[4], rho = unname(sar$rho),
    logLik = as.numeric(logLik(sar)), AIC = AIC(sar), n_complete_case = sum(ok), covariance = "numerical Hessian (Matrix)"))
  cat(sprintf("  within_%dkm N = %d  OLS %+.5f (p %.3f)  SAR %+.5f (p %.3f)\n", r_m / 1000, nrow(d), co[1], co[4], cs[1], cs[4]))
}
exposure <- bind_rows(erows)
export_exposures(exposure, DIR_TAB)

# 5. Generated-outcome Monte Carlo
# Share a shock within each cell pair and use the scenario scales defined in 00_setup.R.
# err_corr links years. rho_within controls the variance reduction from averaging cells.
# Perturb both endpoints, rebuild the baseline and change, then record the structural coefficient.
MC_N <- MC_DRAWS
shrink <- function(ncell, rho) sqrt((1 + (ncell - 1) * rho) / ncell)

# C0_legacy natural sample (same rule as 03.1)
ok <- !is.na(bgy[[IRI_PRIMARY]]) & bgy[[IRI_PRIMARY]] > 0 &
  complete.cases(
    st_drop_geometry(bgy)[, c("dpov_1518", "pov2015_p", "ln_built_mean", "ln_pop2015")]
  )

d0c <- bgy[ok, ]
d0c$ln_iri <- log(d0c[[IRI_PRIMARY]])
d0c$Reg_Name <- droplevels(factor(d0c$Reg_Name))
q0 <- queen_weights(d0c)
d0c <- q0$data
d0c$Reg_Name <- droplevels(d0c$Reg_Name)

# Group legacy shocks by the centroid cells used for the two poverty values.
c0_cell_pair <- ifelse(
  is.na(d0c$cell_2015) | is.na(d0c$cell_2018),
  NA_character_,
  paste(d0c$cell_2015, d0c$cell_2018, sep = "_")
)

MC_ARMS <- list(
  C4aw = list(
    data = dat, listw = lw, p15 = "pov2015_c4aw", p18 = "pov2018_c4aw",
    outcome = "dpov_1518_c4aw", cell = as.character(dat$pixel_stack_1518_c4aw),
    ncell15 = pmax(dat$c4aw_ncell_2015, 1), ncell18 = pmax(dat$c4aw_ncell_2018, 1),
    formula = FORMULA_MAIN, durbin = DURBIN_SET
  ),
  C0 = list(
    data = d0c, listw = q0$listw, p15 = "pov2015_p", p18 = "pov2018_p",
    outcome = "dpov_1518", cell = c0_cell_pair,
    ncell15 = rep(1, nrow(d0c)), ncell18 = rep(1, nrow(d0c)),
    formula = dpov_1518 ~ ln_iri + pov2015_p + ln_built_mean + ln_pop2015 + Reg_Name,
    durbin = ~ ln_iri + pov2015_p + ln_built_mean + ln_pop2015
  )
)

mc_draws <- list(); mc_sum <- list()
for (arm in names(MC_ARMS)) {
  a <- MC_ARMS[[arm]]; d0 <- st_drop_geometry(a$data)
  cell <- a$cell
  solo <- is.na(cell) | cell == "NA_NA"
  cell[solo] <- paste0("solo_", seq_len(sum(solo)))       # barangays without a cell pair get their own shock
  ucell <- unique(cell); cidx <- match(cell, ucell)
  base <- lagsarlm(a$formula, data = d0, listw = a$listw, Durbin = a$durbin, method = "Matrix", zero.policy = TRUE)
  base_cf <- summary(base)$Coef["ln_iri", ]
  cat(sprintf("  %s: N = %d, %d distinct cell pairs, baseline beta %+.5f (se %.5f)\n", arm, nrow(d0), length(ucell), base_cf[1], base_cf[2]))
  set.seed(SEED)
  for (r in MC_ERR_CORR) for (rw in MC_RHO_W) {
    s15 <- NOISE_SD[["2015"]] * shrink(a$ncell15, rw)
    s18 <- NOISE_SD[["2018"]] * shrink(a$ncell18, rw)
    draws <- vector("list", MC_N)
    for (b in seq_len(MC_N)) {
      zc <- rnorm(length(ucell)); z1 <- rnorm(length(ucell)); z2 <- rnorm(length(ucell))
      e15 <- s15 * (sqrt(r) * zc + sqrt(1 - r) * z1)[cidx]
      e18 <- s18 * (sqrt(r) * zc + sqrt(1 - r) * z2)[cidx]
      db <- d0
      db[[a$outcome]] <- (d0[[a$p18]] + e18) - (d0[[a$p15]] + e15)
      db[[a$p15]]     <-  d0[[a$p15]] + e15
      fit <- try(lagsarlm(a$formula, data = db, listw = a$listw, Durbin = a$durbin, method = "Matrix", zero.policy = TRUE),
                 silent = TRUE)
      if (inherits(fit, "try-error")) next
      cf <- summary(fit)$Coef["ln_iri", ]
      draws[[b]] <- tibble(construction = arm, err_corr = r, rho_within = rw, draw = b,
                           coef = unname(cf[1]), se = unname(cf[2]), rho = unname(fit$rho))
    }
    dd <- bind_rows(draws)
    if (nrow(dd) == 0) {
      warning(sprintf("No successful MC fits for %s, err_corr = %.1f, rho_within = %.1f", arm, r, rw))
      next
    }

    dd$p <- 2 * pnorm(-abs(dd$coef / dd$se))
    fin <- is.finite(dd$se) & dd$se > 0
    withinV <- if (any(fin)) mean(dd$se[fin]^2) else NA_real_
    betweenV <- var(dd$coef)
    totalSE <- sqrt(withinV + (1 + 1 / nrow(dd)) * betweenV)
    mc_draws[[paste(arm, r, rw)]] <- dd
    mc_sum[[paste(arm, r, rw)]] <- tibble(
      construction = arm, err_corr = r, rho_within = rw, quantity = "structural ln IRI coefficient",
      N = nrow(d0), model = "SDM", W = "queen", inference_quantity = "structural SDM coefficient",
      baseline = unname(base_cf[1]), mean = mean(dd$coef), sd = sd(dd$coef),
      q025 = unname(quantile(dd$coef, .025)), median = median(dd$coef), q975 = unname(quantile(dd$coef, .975)),
      share_positive = mean(dd$coef > 0), share_p_lt_05_matrix = if (any(fin)) mean(dd$p[fin] < 0.05) else NA_real_, n_finite_se = sum(fin),
      n_draws = nrow(dd), naive_se = unname(base_cf[2]), variance_decomp_se = totalSE, se_inflation = totalSE / unname(base_cf[2]),
      noise_sd_2015 = NOISE_SD[["2015"]], noise_sd_2018 = NOISE_SD[["2018"]])
    cat(sprintf("    err_corr %.1f rho_within %.1f: %d draws, mean %+.5f [%+.5f, %+.5f], share>0 %.2f, SE inflation %.2f\n",
                r, rw, nrow(dd), mean(dd$coef), quantile(dd$coef, .025), quantile(dd$coef, .975), mean(dd$coef > 0), totalSE / base_cf[2]))
  }
}
mc_draws_out <- bind_rows(mc_draws)
mc_sum_out <- bind_rows(mc_sum)
stopifnot(nrow(mc_sum_out) == 2L * length(MC_ERR_CORR) * length(MC_RHO_W),
          all(is.finite(mc_draws_out$coef)), all(mc_sum_out$n_draws >= 3L))

if (nrow(mc_draws_out) > 0) {
  write_csv(
    dplyr::select(mc_draws_out, construction, err_corr, rho_within, draw, coef, se, rho),
    file.path(DIR_DIAG, "generated_outcome_mc_draws.csv")
  )
}
write_csv(mc_sum_out, file.path(DIR_TAB, "generated_outcome_mc.csv"))

# 6. PSA validation and re-estimation
# Compare area-weighted raster estimates with PSA rates, then fit the model using
# PSA baseline and change on the road-covered municipal sample.
rd <- function(f, ...) as.data.frame(read_excel(f, col_names = FALSE, .name_repair = "minimal", ...))
a <- rd(F_PSA_0915)                                 # col 1 PSGC, 5 = 2012 incidence, 6 = 2015 incidence, 9 = 2015 CV (percent)
psa15 <- tibble(psgc = as.character(a[[1]]), inc12 = suppressWarnings(as.numeric(a[[5]])),
                inc15 = suppressWarnings(as.numeric(a[[6]])), cv15 = suppressWarnings(as.numeric(a[[9]])))
psa15 <- psa15[grepl("^[0-9]+$", psa15$psgc) & !is.na(psa15$inc15), ]
psa15$psgc <- sprintf("%06d", as.integer(psa15$psgc))          # Excel dropped leading zeros
psa15 <- psa15 |> mutate(pov12 = inc12 / 100, pov15 = inc15 / 100, se15 = (cv15 / 100) * pov15)
b <- rd(F_PSA_2018, sheet = "no HUC")               # col 1 PSGC, 4 incidence, 5 SE (percent points)
psa18 <- tibble(psgc = as.character(b[[1]]), inc18 = suppressWarnings(as.numeric(b[[4]])), se18r = suppressWarnings(as.numeric(b[[5]])))
psa18 <- psa18[grepl("^[0-9]+$", psa18$psgc) & !is.na(psa18$inc18), ]
psa18$psgc <- sprintf("%06d", as.integer(psa18$psgc))
psa18 <- psa18 |> mutate(pov18 = inc18 / 100, se18 = se18r / 100)
cat(sprintf("  PSA rows: 2015 workbook %d | 2018 no-HUC %d\n", nrow(psa15), nrow(psa18)))

# (a) calibration
fr <- st_drop_geometry(bgy)
fr$mun6 <- substr(gsub("^PH", "", fr$Mun_Code), 1, 6)   # old PSGC city/municipality code = PSA key
ragg <- fr |> filter(!is.na(pov2015_c4aw), !is.na(bgy_area_km2)) |> group_by(mun6) |>
  summarise(C4aw_2012 = weighted.mean(pov2012_c4aw, bgy_area_km2, na.rm = TRUE),
            C4aw_2015 = weighted.mean(pov2015_c4aw, bgy_area_km2, na.rm = TRUE),
            C4aw_2018 = weighted.mean(pov2018_c4aw, bgy_area_km2, na.rm = TRUE),
            C0_2012   = weighted.mean(pov2012_p, bgy_area_km2, na.rm = TRUE),
            C0_2015   = weighted.mean(pov2015_p, bgy_area_km2, na.rm = TRUE),
            C0_2018   = weighted.mean(pov2018_p, bgy_area_km2, na.rm = TRUE), n_bgy = n(), .groups = "drop")
cal <- ragg |> inner_join(psa15[, c("psgc", "pov12", "pov15")], by = c("mun6" = "psgc")) |>   # municipalities in the 2009-2015 workbook
               left_join(psa18[, c("psgc", "pov18")], by = c("mun6" = "psgc"))
pairs <- list(); val <- list()
for (cons in c("C4aw", "C0")) for (yr in c("2012", "2015", "2018", "change_1518")) {
  est <- if (yr == "change_1518") cal[[paste0(cons, "_2018")]] - cal[[paste0(cons, "_2015")]] else cal[[paste0(cons, "_", yr)]]
  off <- if (yr == "change_1518") cal$pov18 - cal$pov15 else cal[[paste0("pov", substr(yr, 3, 4))]]
  ok  <- is.finite(est) & is.finite(off)
  pairs[[paste(cons, yr)]] <- tibble(year = yr, construction = cons, mun_id = cal$mun6[ok], raster = est[ok], official = off[ok])
  o <- off[ok]; e <- est[ok]; f <- lm(o ~ e)
  val[[paste(cons, yr)]] <- tibble(
    year = yr, construction = cons, level = "municipality", N = sum(ok),
    correlation = cor(o, e), RMSE = sqrt(mean((e - o)^2)), MAE = mean(abs(e - o)), bias = mean(e - o),
    slope = unname(coef(f)[2]), intercept = unname(coef(f)[1]), R2 = summary(f)$r.squared,
    sign_agreement = if (yr == "change_1518") mean(sign(o) == sign(e)) else NA_real_,
    note = ifelse(cons == "C4aw", "area-weighted mean of the C4aw barangay series over all barangays of the municipality",
                  "area-weighted mean of the published centroid series (pov*_p) where available"))
}
psa_validation <- bind_rows(val)
write_csv(psa_validation, file.path(DIR_TAB, "psa_validation.csv"))
write_csv(bind_rows(pairs), file.path(DIR_DIAG, "psa_municipal_pairs.csv"))

# (b) re-estimation on official outcomes
# Use stage 01 road pieces because road_km includes other years and classes.
mun_key <- fr |>
  filter(!is.na(mun_pcode), !is.na(mun6)) |>
  count(mun_pcode, mun6, name = "n_bgy") |>
  group_by(mun_pcode) |>
  slice_max(n_bgy, n = 1, with_ties = FALSE) |>
  ungroup()

cov_mun <- st_drop_geometry(mun) |>
  transmute(mun_pcode = ADM3_PCODE, iri = iri_lw_2015s) |>
  filter(!is.na(iri), iri > 0) |>
  inner_join(mun_key, by = "mun_pcode") |>
  select(mun6, iri)

# Use the PSA-supplemented population series. Require all barangay counts so
# partial coverage cannot understate municipal totals or turn missing totals into zeros.
pop_full <- read_pop_full()
names(pop_full)[2] <- "pop_full"
fr <- fr |> left_join(pop_full, by = "Bgy_Code")

all_mun <- fr |>
  group_by(mun6) |>
  summarise(
    built = weighted.mean(built_mean_2010, bgy_area_km2, na.rm = TRUE),
    pop = if (any(is.na(pop_full))) NA_real_ else sum(pop_full),
    Reg_Name = Reg_Name[which.max(bgy_area_km2)],
    .groups = "drop"
  )

mtab <- inner_join(cov_mun, all_mun, by = "mun6") |>
  mutate(
    ln_iri = log(iri),
    ln_built_mean = log1p(built),
    ln_pop2015 = log(pop)   # pop is NA where any barangay population is missing; the row drops at complete.cases
  )
bgy$mun6 <- fr$mun6
mgeo <- bgy[, "mun6"] |> group_by(mun6) |> summarise(.groups = "drop") |> st_make_valid()   # municipality = union of its barangays
M <- mgeo |> inner_join(mtab, by = "mun6") |>
  inner_join(psa15[, c("psgc", "pov15", "se15")], by = c("mun6" = "psgc")) |>
  inner_join(psa18[, c("psgc", "pov18", "se18")], by = c("mun6" = "psgc")) |>
  mutate(dpov_psa = pov18 - pov15)
M <- M[complete.cases(st_drop_geometry(M)[, c("dpov_psa", "ln_iri", "ln_built_mean", "ln_pop2015", "Reg_Name")]), ]
M$Reg_Name <- droplevels(factor(M$Reg_Name)); N_panel <- nrow(M)
q <- queen_weights(M); M <- q$data; M$Reg_Name <- droplevels(M$Reg_Name); lwM <- q$listw
cat(sprintf("  PSA panel %d municipalities -> estimation N = %d after queen isolates\n", N_panel, nrow(M)))
F_PSA <- dpov_psa ~ ln_iri + pov15 + ln_built_mean + ln_pop2015 + Reg_Name
D_PSA <- ~ ln_iri + pov15 + ln_built_mean + ln_pop2015
psa_sdm <- lagsarlm(F_PSA, data = M, listw = lwM, Durbin = D_PSA, method = "eigen", zero.policy = TRUE)
psa_imp <- impacts_tidy(psa_sdm, lwM, R = IMPACT_DRAWS, seed = SEED)
set.seed(SEED)
psa_rmc <- moran.mc(residuals(psa_sdm), lwM, nsim = MORAN_PERM, zero.policy = TRUE, alternative = "two.sided")
ri <- psa_imp[psa_imp$variable == "ln_iri", ]; cf <- summary(psa_sdm)$Coef["ln_iri", ]
psa_common <- tibble(outcome_source = "Official PSA municipal poverty estimates; no raster outcome",
                     N_panel = N_panel, N_estimation = nrow(M), N = nrow(M), model = "SDM",
                     W = "queen on municipal polygons (union of barangays), road-covered municipalities",
                     controls = "pov15 (PSA 2015) + ln_built_mean + ln_pop2015 + Reg_Name")
psa_model <- bind_rows(
  bind_cols(psa_common, tibble(inference_quantity = "LeSage-Pace direct impact",   estimate = ri$direct,   CI_low = ri$direct_lo,   CI_high = ri$direct_hi,   p = ri$direct_p)),
  bind_cols(psa_common, tibble(inference_quantity = "LeSage-Pace indirect impact", estimate = ri$indirect, CI_low = ri$indirect_lo, CI_high = ri$indirect_hi, p = ri$indirect_p)),
  bind_cols(psa_common, tibble(inference_quantity = "LeSage-Pace total impact",    estimate = ri$total,    CI_low = ri$total_lo,    CI_high = ri$total_hi,    p = ri$total_p)),
  bind_cols(psa_common, tibble(inference_quantity = "structural SDM coefficient",  estimate = unname(cf[1]),
                               CI_low = unname(cf[1] - 1.96 * cf[2]), CI_high = unname(cf[1] + 1.96 * cf[2]), p = unname(cf[4]), se = unname(cf[2])))) |>
  mutate(rho = unname(psa_sdm$rho), rho_se = unname(psa_sdm$rho.se), logLik = as.numeric(logLik(psa_sdm)), AIC = AIC(psa_sdm),
         residual_Moran = unname(psa_rmc$statistic), residual_Moran_p = psa_rmc$p.value,
         note = "2018 sheet excludes highly urbanised cities; municipality is the level at which ADB calibrated the 2012/2015 surfaces")
write_csv(psa_model, file.path(DIR_TAB, "psa_model.csv"))
cat(sprintf("  PSA direct %+.5f [%+.5f, %+.5f] p = %.3f\n", ri$direct, ri$direct_lo, ri$direct_hi, ri$direct_p))

# 7. Sample-selection diagnostics
# This diagnostic includes region effects. Stage 07 estimates the Table A3 logit
# without them. The weights assess balance and do not enter the spatial models.
fr$covered <- !is.na(fr$iri_lw_2015s) & fr$iri_lw_2015s > 0
smd <- function(x1, x0, w1 = NULL) {
  m1 <- if (is.null(w1)) mean(x1) else weighted.mean(x1, w1)
  v1 <- if (is.null(w1)) var(x1) else sum(w1 * (x1 - m1)^2) / sum(w1)
  (m1 - mean(x0)) / sqrt((v1 + var(x0)) / 2)
}
sel <- list()
for (v in c("pov2015_c4aw", "dpov_1518_c4aw", "built_mean_2010", "pop2015", "bgy_area_km2")) {
  x1 <- fr[[v]][fr$covered]; x0 <- fr[[v]][!fr$covered]; x1 <- x1[is.finite(x1)]; x0 <- x0[is.finite(x0)]
  tt <- t.test(x1, x0)
  sel[[v]] <- bind_rows(
    tibble(block = "covered_vs_uncovered", statistic = "mean_covered",   variable = v, value = mean(x1), N = length(x1)),
    tibble(block = "covered_vs_uncovered", statistic = "mean_uncovered", variable = v, value = mean(x0), N = length(x0)),
    tibble(block = "covered_vs_uncovered", statistic = "SMD",            variable = v, value = smd(x1, x0), N = length(x1) + length(x0)),
    tibble(block = "covered_vs_uncovered", statistic = "difference",     variable = v, value = mean(x1) - mean(x0), N = length(x1) + length(x0),
           estimate = mean(x1) - mean(x0), CI_low = tt$conf.int[1], CI_high = tt$conf.int[2], p = tt$p.value,
           inference_quantity = "Welch t-test of the mean difference"))
}
ds <- fr[complete.cases(fr[, c("pov2015_c4aw", "ln_built_mean", "ln_pop2015", "ln_area", "Reg_Name")]), ]
ds$surveyed <- as.integer(ds$covered)
logit <- glm(surveyed ~ pov2015_c4aw + ln_built_mean + ln_pop2015 + ln_area + factor(Reg_Name), data = ds, family = binomial())
ds$p_hat <- fitted(logit)
cs <- coef(summary(logit))
rk <- rank(ds$p_hat); n1 <- sum(ds$surveyed == 1); n0 <- sum(ds$surveyed == 0)
auc <- (sum(rk[ds$surveyed == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)      # concordance
ins <- ds[ds$surveyed == 1, ]; ins$ipw <- 1 / ins$p_hat
cap <- unname(quantile(ins$ipw, .99)); ins$ipw_tr <- pmin(ins$ipw, cap)
ess <- function(w) sum(w)^2 / sum(w^2)
sel$logit <- bind_rows(lapply(c("pov2015_c4aw", "ln_built_mean", "ln_pop2015", "ln_area"), function(v)
  tibble(block = "inclusion_logit", statistic = "coefficient", variable = v, value = cs[v, 1], N = nrow(ds),
         model = "logit", inference_quantity = "logit coefficient (log-odds)", estimate = cs[v, 1],
         CI_low = cs[v, 1] - 1.96 * cs[v, 2], CI_high = cs[v, 1] + 1.96 * cs[v, 2], p = cs[v, 4])))
sel$fit <- bind_rows(
  tibble(block = "inclusion_logit", statistic = "AUC_concordance", value = auc, N = nrow(ds), model = "logit"),
  tibble(block = "inclusion_logit", statistic = "n_surveyed", value = n1, N = nrow(ds)),
  tibble(block = "inclusion_logit", statistic = "share_surveyed", value = n1 / nrow(ds), N = nrow(ds)),
  tibble(block = "inclusion_logit", statistic = "p_hat_min", value = min(ds$p_hat), N = nrow(ds)),
  tibble(block = "inclusion_logit", statistic = "p_hat_median", value = median(ds$p_hat), N = nrow(ds)),
  tibble(block = "inclusion_logit", statistic = "p_hat_max", value = max(ds$p_hat), N = nrow(ds)),
  tibble(block = "ipw", statistic = "weight_min",  value = min(ins$ipw),  N = nrow(ins)),
  tibble(block = "ipw", statistic = "weight_mean", value = mean(ins$ipw), N = nrow(ins)),
  tibble(block = "ipw", statistic = "weight_max",  value = max(ins$ipw),  N = nrow(ins)),
  tibble(block = "ipw", statistic = "ESS", value = ess(ins$ipw), N = nrow(ins)),
  tibble(block = "ipw", statistic = "ESS_share", value = ess(ins$ipw) / nrow(ins), N = nrow(ins)),
  tibble(block = "ipw", statistic = "trim_cap_p99", value = cap, N = nrow(ins)),
  tibble(block = "ipw", statistic = "ESS_trimmed_p99", value = ess(ins$ipw_tr), N = nrow(ins)),
  tibble(block = "ipw", statistic = "ESS_trimmed_share", value = ess(ins$ipw_tr) / nrow(ins), N = nrow(ins)))
sel$balance <- bind_rows(lapply(c("pov2015_c4aw", "ln_built_mean", "ln_pop2015", "ln_area"), function(v) {
  x1 <- ins[[v]]; x0 <- ds[[v]][ds$surveyed == 0]
  bind_rows(tibble(block = "ipw_balance", statistic = "SMD_unweighted",  variable = v, value = smd(x1, x0)),
            tibble(block = "ipw_balance", statistic = "SMD_ipw",         variable = v, value = smd(x1, x0, ins$ipw)),
            tibble(block = "ipw_balance", statistic = "SMD_ipw_trimmed", variable = v, value = smd(x1, x0, ins$ipw_tr))) |>
    mutate(N = nrow(ds))
}))
selection <- bind_rows(sel) |>
  mutate(W = NA_character_,
         note = case_when(
           block == "covered_vs_uncovered" ~ "all frame barangays with a finite value; covered = 2015 secondary IRI > 0",
           block == "inclusion_logit" ~ "surveyed ~ pov2015_c4aw + ln_built_mean + ln_pop2015 + ln_area + region FE on frame rows with all covariates",
           block == "ipw" ~ "IPW = 1/p_hat on surveyed barangays; ESS = (sum w)^2 / sum w^2; diagnostics only, no weighted SDM",
           TRUE ~ "standardised mean difference, surveyed vs not (pooled SD); IPW-weighted surveyed mean/variance")) |>
  dplyr::select(block, statistic, variable, value, N, model, W, inference_quantity,
                estimate, CI_low, CI_high, p, note)
write_csv(selection, file.path(DIR_TAB, "sample_selection_diagnostics.csv"))
cat(sprintf("  inclusion logit AUC %.4f | IPW ESS %.0f of %d (trimmed %.0f)\n", auc, ess(ins$ipw), nrow(ins), ess(ins$ipw_tr)))

cat("03_robustness.R complete\n")
