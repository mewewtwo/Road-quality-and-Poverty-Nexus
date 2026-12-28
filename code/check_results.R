# Check the outputs of a full run from the repository root.
# --strict also requires byte-for-byte agreement with the reference tables.
args <- commandArgs(trailingOnly = TRUE)
if (!all(args %in% "--strict")) stop("Use --strict or no arguments.")
strict <- "--strict" %in% args

# Sections can be run independently. Reject interruptions and changes in the
# runner or inputs between sections, even if older CSVs still exist.
for (section in c("core", "weights", "roads", "poverty", "pixel", "municipal", "regional")) {
  inputs <- c("run_models.R", "data/barangay_analysis.csv.gz",
              if (section == "municipal") "data/municipal_models.csv.gz",
              if (section == "regional") "code/regional.R")
  record <- file.path("output/provenance", paste0(section, ".txt"))
  if (!all(file.exists(inputs)) || !file.exists(record) ||
      !identical(readLines(record), c(R.version.string, unname(tools::md5sum(inputs)))))
    stop("Missing, incomplete or stale section. Run run_models.R --", section)
}

sizes <- c(descriptive_statistics = 7, global_moran = 4, lisa_counts = 2,
           model_comparison = 5, model_restriction_tests = 1, municipal_models = 2,
           ols_conventional_diagnostics = 1, ols_fit_statistics = 1, ols_results = 15,
           ols_spatial_diagnostics = 6, pixel_model = 1, robustness_poverty_construction = 10,
           robustness_road_exposure = 9, robustness_weights = 5, sdm_impacts = 4)
extras <- c(R2_4_global_wald = 1, R2_4_region_eligibility = 11, R2_4_region_slopes = 9, table15b = 8)
paths <- c(paste0("publication/", names(extras), ".csv"), paste0("tables/", names(sizes), ".csv"))
sizes <- c(extras, sizes)
files <- file.path("output", paths)
if (!all(file.exists(files))) stop("Missing files: ", paste(files[!file.exists(files)], collapse = ", "))
tables <- setNames(lapply(files, read.csv, check.names = FALSE), names(sizes))
bad <- vapply(tables, nrow, integer(1)) != sizes
if (any(bad)) stop("Unexpected row count in ", paste(names(sizes)[bad], collapse = ", "))

near <- function(x, y, tol = 1e-6) {
  if (!length(y) || length(x) != length(y) || any(!is.finite(c(x,y))) || any(abs(x - y) > tol))
    stop("Check ", deparse(substitute(x)), " against the reference results.")
}
m <- tables$model_comparison
lr <- tables$model_restriction_tests
g <- tables$global_moran
imp <- tables$sdm_impacts
a <- tables$robustness_poverty_construction
w <- tables$robustness_weights
r <- tables$robustness_road_exposure
u <- tables$municipal_models
pixel <- tables$pixel_model
stopifnot(all(m$N == 3279), m$model[which.min(m$AIC)] == "SDM",
          identical(lr$comparison, "SDM vs SAR"), identical(lr$df, 4L),
          "SEM" %in% m$model, is.finite(lr$p), lr$p >= 0, lr$p < 0.001,
          all(g$n_perm == 999), "ave_iri_pub" %in% r$exposure, !anyDuplicated(r$exposure))
near(lr$LR, 517.09638, .001)
near(imp$direct + imp$indirect, imp$total)
base <- imp[imp$variable == "ln_iri", ]
near(base$direct, .004161124, 1e-7)
for (x in list(a[a$construction_id == "C4aw", ], w[w$W == "queen", ],
               r[r$exposure == "iri_lw_2015s", ])) {
  near(c(x$estimate, x$CI_low, x$CI_high, x$p),
       c(base$direct, base$direct_lo, base$direct_hi, base$direct_p))
}
for (x in list(a, r, u, pixel)) {
  stopifnot(all(x$inference_quantity == "LeSage-Pace direct impact"),
            all(x$CI_low < x$CI_high), all(x$p >= 0 & x$p <= 1))
  near(x$estimate + x$indirect, x$total)
  stopifnot(!anyNA(x), all(x$se_structural > 0), all(x$rho_se > 0))
  near(x$p_structural, 2 * pnorm(-abs(x$beta_structural / x$se_structural)))
}
near(r$estimate[r$exposure == "iri_lw_secondary"], -.001371891)
near(c(pixel$estimate, u$estimate[match(c("ADM3", "PSA"), u$support)]),
     c(.005187694, -.008289619, -.002915230))
# Check model identities, sample sizes and diagnostic statistics.
for (x in tables) for (v in x) if (is.numeric(v)) stopifnot(!any(is.infinite(v) | is.nan(v)))
for (k in setdiff(names(tables), c("model_comparison", "ols_spatial_diagnostics",
                                  "robustness_weights", "R2_4_region_eligibility")))
  if (anyNA(tables[[k]])) stop("Missing values in ", k)
stopifnot(lr$p > 0, identical(m$model, c("OLS", "SAR", "SEM", "SDM", "SAC")),
          identical(w$W, c("queen", "knn5", "hybrid_queen_knn5", "rook", "knn10")),
          all(w$N == c(3279, 3279, 3279, 3277, 3279)),
          identical(is.na(w$delta_AIC_vs_Queen), w$W == "rook"),
          !anyNA(w[setdiff(names(w), "delta_AIC_vs_Queen")]),
          all(rowSums(tables$lisa_counts[-1]) == 3279))
for (key in c("rho", "lambda")) {
  active <- if (key == "rho") c("SAR", "SDM", "SAC") else c("SEM", "SAC")
  stopifnot(identical(!is.na(m[[key]]), m$model %in% active),
            identical(!is.na(m[[paste0(key, "_se")]]), m$model %in% active))
}
diag_ols <- tables$ols_spatial_diagnostics
stopifnot(!anyNA(m[c("logLik", "BIC", "residual_Moran", "residual_Moran_p")]),
          !anyNA(diag_ols[c("test", "statistic", "p")]),
          identical(is.na(diag_ols$df), diag_ols$test == "residual_Moran"),
          all(is.finite(unlist(diag_ols[1, c("expectation", "variance", "z")]))),
          all(m$residual_Moran_p >= 0 & m$residual_Moran_p <= 1))
near(m$residual_Moran[1], diag_ols$statistic[1])
near(lr$p / pchisq(lr$LR, lr$df, lower.tail = FALSE), 1)
near(lr$LR, 2 * (m$logLik[m$model == "SDM"] - m$logLik[m$model == "SAR"]))
near(m$delta_AIC, m$AIC - min(m$AIC))
near(w$percent_nonzero, 100 * w$nonzero_links / w$N^2)
d <- read.csv("data/barangay_analysis.csv.gz", colClasses = c(Bgy_Code = "character"))
d <- d[d$main_sample == 1, ]
d$ln_iri <- log(d$iri_lw_2015s)
z <- tables$descriptive_statistics
stopifnot(all(z$N == nrow(d)), !anyDuplicated(z$variable), all(z$variable %in% names(d)))
for (stat in c("mean", "sd", "min", "median", "max"))
  near(z[[stat]], vapply(d[z$variable], get(stat, mode = "function"), numeric(1)), 1e-9)
near(d$dpov_1518_c4aw, d$pov2018_c4aw - d$pov2015_c4aw, 1e-9)
for (v in c("direct", "indirect", "total")) {
  prob <- imp[[paste0(v, "_p")]]
  stopifnot(all(imp[[paste0(v, "_lo")]] < imp[[paste0(v, "_hi")]]), all(prob >= 0 & prob <= 1))
}
tab <- tables$table15b
stopifnot(!anyDuplicated(tab$exposure), setequal(tab$exposure, setdiff(r$exposure, "ave_iri_pub")),
          all(tab$draws == 2000L), all(tab$seed == 42L), all(tab$model == "SDM"),
          all(tab$inference_quantity == "LeSage-Pace direct impact"))
for (field in c("N", "estimate", "CI_low", "CI_high", "p"))
  near(tab[[field]], r[[field]][match(tab$exposure, r$exposure)], 1e-12)
el <- tables$R2_4_region_eligibility
sl <- tables$R2_4_region_slopes
wt <- tables$R2_4_global_wald
stopifnot(sum(el$N) == nrow(d), identical(is.na(el$sd_ln_iri), el$N == 1L),
          setequal(el$Reg_Name[el$eligible], sl$region), !anyDuplicated(sl$region),
          sum(el$N[el$eligible]) == wt$N, wt$N == 3274L, wt$Res.Df == 3253L,
          wt$Df == nrow(sl) - 1L, wt$F > 0, all(sl$se_HC1 > 0))
near(wt$F, 5.157566, 1e-5)
near(el$N, as.numeric(table(factor(d$Reg_Name, levels = el$Reg_Name))))
stopifnot(all(el$eligible == (el$N >= 30 & el$unique_ln_iri >= 5 & is.finite(el$sd_ln_iri) & el$sd_ln_iri > 0)))
near(sl$CI_low, sl$estimate - 1.96 * sl$se_HC1)
near(sl$CI_high, sl$estimate + 1.96 * sl$se_HC1)
near(sl$p_FDR, p.adjust(sl$p, "BH"))
near(sl$p, 2 * pt(-abs(sl$estimate / sl$se_HC1), wt$Res.Df))
near(wt[["Pr(>F)"]], pf(wt$F, wt$Df, wt$Res.Df, lower.tail = FALSE), 1e-12)
message(sprintf("Numerical checks passed. Direct ln(IRI) impact %.8f, simulated p = %.6f.", base$direct, base$direct_p))

# Hash the CSVs in a fixed order across operating systems and locales.
expected <- "04de3ccda97d6c74b496265721affb9194870e14bdfeb31ed435dbc8c35f84ee"
if ("sha256sum" %in% getNamespaceExports("tools")) {
  lines <- sprintf("%s  %s\n", tools::sha256sum(files), paths)
  actual <- tools::sha256sum(bytes = charToRaw(paste0(lines, collapse = "")))
  if (actual == expected) {
    message("All 19 CSVs match the reference files byte for byte.")
  } else {
    msg <- paste("The CSV checksum differs from the reference. Local software versions are in output/session_info.txt.",
                 "Package versions and numerical libraries can affect simulated results.")
    if (strict) stop(msg) else warning(msg)
  }
} else if (strict) {
  stop("Strict comparison requires tools::sha256sum in R 4.5.0 or later.")
} else {
  message("Exact CSV comparison requires R 4.5.0 or later.")
}
