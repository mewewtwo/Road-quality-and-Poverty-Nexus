# Estimate the OLS and spatial models on the same queen-connected sample.
library(sf)
library(dplyr)
library(readr)
library(tibble)
library(spdep)
library(spatialreg)
library(lmtest)

source("R/00_setup.R")
source("R/functions_spatial.R")

# 1. Analytical sample
bgy <- st_read(file.path(DIR_PROC, "barangay_analysis.gpkg"), quiet = TRUE)

s1 <- bgy |>
  filter(!is.na(.data[[IRI_PRIMARY]]), .data[[IRI_PRIMARY]] > 0)

s2 <- s1[complete.cases(st_drop_geometry(s1)[, c(OUTCOME, CONTROLS)]), ]

s2$ln_iri <- log(s2[[IRI_PRIMARY]])
s2$Reg_Name <- droplevels(factor(s2$Reg_Name))

dat <- s2
nb <- poly2nb(dat, queen = TRUE)

repeat {
  isolates <- card(nb) == 0
  if (!any(isolates)) break

  nb <- subset(nb, !isolates)
  dat <- dat[!isolates, ]
}

lw <- nb2listw(nb, style = "W")
dat$Reg_Name <- droplevels(dat$Reg_Name)
n_iso <- nrow(s2) - nrow(dat)

sample_flow <- tibble(
  step = c(
    "All barangays",
    "2015 secondary IRI > 0",
    "Complete on outcome and controls",
    "Queen isolates removed"
  ),
  n = c(nrow(bgy), nrow(s1), nrow(s2), nrow(dat))
) |>
  mutate(dropped = c(NA, -diff(n)), share_of_all = n / nrow(bgy))

write_csv(sample_flow, file.path(DIR_TAB, "sample_flow.csv"))
write_csv(tibble(Bgy_Code = dat$Bgy_Code), file.path(DIR_DIAG, "analytical_sample_ids.csv"))

cat("Final analytical sample:", nrow(dat), "\n")

# 2. Queen spatial weights
weights_primary <- tibble(
  weights = "queen",
  N = nrow(dat),
  nonzero_links = sum(card(nb)),
  avg_neighbours = mean(card(nb)),
  min_neighbours = min(card(nb)),
  max_neighbours = max(card(nb)),
  isolates_dropped = n_iso,
  n_components = n.comp.nb(nb)$nc,
  style = lw$style
)

write_csv(weights_primary, file.path(DIR_DIAG, "weights_primary.csv"))

# 3. Descriptive statistics
df <- st_drop_geometry(dat)

desc_vars <- c(
  "pov2015_c4aw", "pov2018_c4aw", "dpov_1518_c4aw",
  IRI_PRIMARY, "ln_iri", "ln_built_mean", "ln_pop2015"
)

descriptives <- bind_rows(lapply(desc_vars, function(v) {
  x <- df[[v]]

  tibble(
    variable = v,
    N = sum(!is.na(x)),
    mean = mean(x, na.rm = TRUE),
    sd = sd(x, na.rm = TRUE),
    min = min(x, na.rm = TRUE),
    median = median(x, na.rm = TRUE),
    max = max(x, na.rm = TRUE)
  )
}))

write_csv(descriptives, file.path(DIR_TAB, "descriptive_statistics.csv"))

# 4. Global Moran's I and LISA
moran_vars <- c("pov2012_c4aw", "pov2015_c4aw", OUTCOME, "ln_iri")

global_moran <- bind_rows(lapply(moran_vars, function(v) {
  bind_cols(tibble(variable = v), moran_row(df[[v]], lw))
}))

write_csv(global_moran, file.path(DIR_TAB, "global_moran.csv"))

lisa_one <- function(v) {
  x <- df[[v]]
  lm_ <- localmoran(x, lw, zero.policy = TRUE, alternative = "two.sided")

  z <- as.numeric(scale(x))
  lag_z <- lag.listw(lw, z)
  p <- lm_[, "Pr(z != E(Ii))"]
  p_fdr <- p.adjust(p, method = "fdr")

  quadrant <- ifelse(
    z >= 0 & lag_z >= 0, "HH",
    ifelse(z < 0 & lag_z < 0, "LL", ifelse(z >= 0, "HL", "LH"))
  )

  tibble(
    Bgy_Code = dat$Bgy_Code,
    variable = v,
    Ii = lm_[, "Ii"],
    z = lm_[, "Z.Ii"],
    p = p,
    p_fdr = p_fdr,
    cluster = ifelse(p_fdr < 0.05, quadrant, "Not significant")
  )
}

lisa <- bind_rows(lisa_one("pov2015_c4aw"), lisa_one(OUTCOME))

lisa_counts <- lisa |>
  group_by(outcome = variable) |>
  summarise(
    HH = sum(cluster == "HH"),
    LL = sum(cluster == "LL"),
    HL = sum(cluster == "HL"),
    LH = sum(cluster == "LH"),
    not_significant = sum(cluster == "Not significant"),
    .groups = "drop"
  ) |>
  mutate(inference = "analytic local Moran, FDR < 0.05")

write_csv(lisa, file.path(DIR_DIAG, "lisa_barangay_results.csv"))
write_csv(lisa_counts, file.path(DIR_TAB, "lisa_counts.csv"))

# 5. OLS benchmark
ols <- lm(FORMULA_MAIN, data = df)
ols_summary <- summary(ols)
ols_ci <- confint(ols)

ols_results <- tibble(
  term = names(coef(ols)),
  estimate = coef(ols),
  se = ols_summary$coefficients[, "Std. Error"],
  ci_lo = ols_ci[, 1],
  ci_hi = ols_ci[, 2],
  t = ols_summary$coefficients[, "t value"],
  p = ols_summary$coefficients[, "Pr(>|t|)"]
)

f_stat <- ols_summary$fstatistic

ols_fit <- tibble(
  N = nobs(ols),
  r2 = ols_summary$r.squared,
  adj_r2 = ols_summary$adj.r.squared,
  F = f_stat[["value"]],
  df1 = f_stat[["numdf"]],
  df2 = f_stat[["dendf"]],
  logLik = as.numeric(logLik(ols)),
  AIC = AIC(ols),
  BIC = BIC(ols),
  region_fe = "yes (10 dummies, ref. CAR)"
)

write_csv(ols_results, file.path(DIR_TAB, "ols_results.csv"))
write_csv(ols_fit, file.path(DIR_TAB, "ols_fit_statistics.csv"))

write_csv(
  tibble(Bgy_Code = df$Bgy_Code, fitted = fitted(ols), residual = residuals(ols)),
  file.path(DIR_DIAG, "ols_residuals.csv")
)

# 6. OLS diagnostics
mt_ols <- lm.morantest(ols, lw, zero.policy = TRUE, alternative = "two.sided")

rs <- lm.RStests(ols, lw, zero.policy = TRUE, test = "all")

ols_spatial <- bind_rows(
  tibble(
    test = "residual_Moran",
    statistic = unname(mt_ols$estimate[1]),
    expectation = unname(mt_ols$estimate[2]),
    variance = unname(mt_ols$estimate[3]),
    z = as.numeric(mt_ols$statistic),
    df = NA_real_,
    p = as.numeric(mt_ols$p.value)
  ),
  bind_rows(lapply(
    c("RSerr", "RSlag", "adjRSerr", "adjRSlag", "SARMA"),
    function(k) {
      tibble(
        test = k,
        statistic = unname(rs[[k]]$statistic),
        expectation = NA_real_,
        variance = NA_real_,
        z = NA_real_,
        df = unname(rs[[k]]$parameter),
        p = rs[[k]]$p.value
      )
    }
  ))
)

bp <- bptest(ols, studentize = TRUE)

write_csv(ols_spatial, file.path(DIR_TAB, "ols_spatial_diagnostics.csv"))

write_csv(
  tibble(test = "Breusch-Pagan (Koenker)", statistic = unname(bp$statistic),
         df = unname(bp$parameter), p = bp$p.value),
  file.path(DIR_TAB, "ols_conventional_diagnostics.csv")
)

# 7. Spatial models
sar <- lagsarlm(FORMULA_MAIN, data = df, listw = lw, method = "eigen", zero.policy = TRUE)

sem <- errorsarlm(FORMULA_MAIN, data = df, listw = lw, method = "eigen", zero.policy = TRUE)

sdm <- lagsarlm(
  FORMULA_MAIN, data = df, listw = lw, Durbin = DURBIN_SET,
  method = "eigen", zero.policy = TRUE
)

sac <- sacsarlm(FORMULA_MAIN, data = df, listw = lw, method = "eigen", zero.policy = TRUE)

# 8. Model comparison and restriction tests
resid_moran_mc <- function(fit) {
  set.seed(SEED)

  mc <- moran.mc(
    residuals(fit), lw, nsim = MORAN_PERM,
    zero.policy = TRUE, alternative = "two.sided"
  )

  c(I = unname(mc$statistic), p = mc$p.value)
}

fits <- list(OLS = ols, SAR = sar, SEM = sem, SDM = sdm, SAC = sac)

model_comparison <- bind_rows(lapply(names(fits), function(model) {
  fit <- fits[[model]]
  rm <- resid_moran_mc(fit)

  tibble(
    model = model,
    N = length(residuals(fit)),
    logLik = as.numeric(logLik(fit)),
    AIC = AIC(fit),
    BIC = BIC(fit),
    rho = if (is.null(fit$rho)) NA_real_ else fit$rho,
    lambda = if (is.null(fit$lambda)) NA_real_ else fit$lambda,
    residual_Moran = rm[["I"]],
    residual_Moran_p = rm[["p"]]
  )
})) |>
  mutate(delta_AIC = AIC - min(AIC), .after = AIC)

write_csv(model_comparison, file.path(DIR_TAB, "model_comparison.csv"))

write_csv(restriction_test(sdm, sar), file.path(DIR_TAB, "model_restriction_tests.csv"))

# 9. SDM impacts
terms_sdm <- setdiff(names(sdm$coefficients), "(Intercept)")
sdm_impacts <- impacts_tidy(sdm, lw, terms = terms_sdm[!startsWith(terms_sdm, "lag.")])
write_csv(sdm_impacts, file.path(DIR_DIAG, "sdm_impacts_all_terms.csv"))

write_csv(
  sdm_impacts |> filter(variable %in% c("ln_iri", CONTROLS)),
  file.path(DIR_TAB, "sdm_impacts.csv")
)

sdm_summary <- summary(sdm)

sdm_coefs <- bind_rows(
  tibble(
    term = rownames(sdm_summary$Coef),
    estimate = sdm_summary$Coef[, 1],
    se = sdm_summary$Coef[, 2],
    z = sdm_summary$Coef[, 3],
    p = sdm_summary$Coef[, 4]
  ),
  tibble(
    term = "rho",
    estimate = sdm$rho,
    se = sdm$rho.se,
    z = sdm$rho / sdm$rho.se,
    p = 2 * pnorm(-abs(sdm$rho / sdm$rho.se))
  )
)

write_csv(sdm_coefs, file.path(DIR_DIAG, "sdm_structural_coefficients.csv"))
writeLines(capture.output(print(sdm_summary)), file.path(DIR_DIAG, "sdm_summary.txt"))

# Sample and model checks
stopifnot(nrow(dat) == 3279)
stopifnot(n_iso == 10)
stopifnot(nlevels(df$Reg_Name) == 11)
stopifnot(all(sapply(fits, function(x) length(residuals(x))) == nrow(dat)))
stopifnot(sum(grepl("^lag\\.", names(coef(sdm)))) == 4)

cat("02_main_analysis.R complete\n")
