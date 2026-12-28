# Table A2. Supplementary OLS, with a separate intercept and slope in each eligible region.
# HC1 adjusts for heteroskedasticity. Spatial dependence can affect these exploratory tests.
region_tables <- function(d, out) {
  stopifnot(nrow(d) == 3279L, !anyDuplicated(d$Bgy_Code),
            all(complete.cases(d[c("Bgy_Code", "Reg_Name", "ln_iri", "dpov_1518_c4aw",
                                   "pov2015_c4aw", "ln_built_mean", "ln_pop2015")])))
  eligibility <- d |>
    group_by(Reg_Name) |>
    summarise(N = n(), unique_ln_iri = n_distinct(ln_iri), sd_ln_iri = sd(ln_iri),
              eligible = N >= 30 & unique_ln_iri >= 5 & is.finite(sd_ln_iri) & sd_ln_iri > 0,
              .groups = "drop")
  x <- d[d$Reg_Name %in% eligibility$Reg_Name[eligibility$eligible], ]
  x$Reg_Name <- droplevels(factor(x$Reg_Name))
  fit <- lm(dpov_1518_c4aw ~ 0 + Reg_Name + Reg_Name:ln_iri + pov2015_c4aw +
              ln_built_mean + ln_pop2015, data = x, na.action = na.fail)
  b <- coef(fit)
  stopifnot(!anyNA(b), nobs(fit) == 3274L, sum(eligibility$eligible) == 9L)
  V <- sandwich::vcovHC(fit, type = "HC1")
  terms <- grep("^Reg_Name.*:ln_iri$", names(b), value = TRUE)
  stopifnot(length(terms) == sum(eligibility$eligible))
  ct <- lmtest::coeftest(fit, vcov. = V)
  slopes <- tibble(region = sub(":ln_iri$", "", sub("^Reg_Name", "", terms)),
                   estimate = ct[terms, 1], se_HC1 = ct[terms, 2],
                   CI_low = estimate - 1.96 * se_HC1, CI_high = estimate + 1.96 * se_HC1,
                   p = ct[terms, 4], p_FDR = p.adjust(p, method = "BH"), term = terms)
  # Each row compares one slope with the first. Test all eight restrictions jointly.
  k <- length(terms) - 1L
  L <- cbind(-1, diag(k))
  delta <- L %*% b[terms]
  S <- L %*% V[terms, terms] %*% t(L)
  Fstat <- drop(crossprod(delta, solve(S, delta))) / k
  df2 <- df.residual(fit)
  wald <- tibble(N = nobs(fit), Res.Df = df2, Df = k, F = Fstat,
                 "Pr(>F)" = pf(Fstat, k, df2, lower.tail = FALSE))
  stopifnot(is.finite(Fstat), Fstat >= 0, all(is.finite(slopes$p_FDR)))
  write_csv(eligibility, file.path(out, "R2_4_region_eligibility.csv"))
  write_csv(slopes, file.path(out, "R2_4_region_slopes.csv"))
  write_csv(wald, file.path(out, "R2_4_global_wald.csv"))
}
