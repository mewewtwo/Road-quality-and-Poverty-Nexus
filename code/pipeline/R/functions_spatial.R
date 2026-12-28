# Remove isolates before row-standardizing queen weights.
queen_weights <- function(d) {
  nb <- spdep::poly2nb(d, queen = TRUE)
  repeat {
    iso <- spdep::card(nb) == 0
    if (!any(iso)) break
    nb <- subset(nb, !iso); d <- d[!iso, ]
  }
  list(data = d, nb = nb, listw = spdep::nb2listw(nb, style = "W"))
}

# Use representative points in the metric CRS and symmetrize the neighbor graph.
knn_nb <- function(d, k) {
  pts <- suppressWarnings(sf::st_point_on_surface(sf::st_geometry(sf::st_transform(d, CRS_METRIC))))
  spdep::knn2nb(spdep::knearneigh(pts, k = k), sym = TRUE)
}

# Keep global permutations upper-tailed and residual tests two-sided.
moran_row <- function(x, listw, nsim = MORAN_PERM, seed = SEED) {
  mt <- spdep::moran.test(x, listw, zero.policy = TRUE, alternative = "two.sided")
  set.seed(seed)
  mc <- spdep::moran.mc(x, listw, nsim = nsim, zero.policy = TRUE, alternative = "greater")
  tibble(I = unname(mt$estimate[1]), expectation = unname(mt$estimate[2]),
         variance = unname(mt$estimate[3]), z = as.numeric(mt$statistic),
         p_analytic = mt$p.value, p_perm = mc$p.value, n_perm = nsim, permutation_tail = "greater")
}

restriction_test <- function(sdm, sar) {
  # Unlagged region indicators prevent nesting the SEM in this SDM.
  lr <- spatialreg::LR.Sarlm(sdm, sar)
  stopifnot(unname(lr$parameter) == 4L)
  tibble(comparison = "SDM vs SAR", LR = unname(lr$statistic), df = unname(lr$parameter),
         p = pchisq(LR, df, lower.tail = FALSE), restriction = "theta = 0 (no spatially lagged covariates)")
}

# Each impact needs only rho, beta and (in the SDM) theta. Draw their joint
# marginal with a fixed Cholesky order, avoiding platform-dependent eigenvectors.
# The same normal draws are reused across terms for marginal intervals only.
impacts_tidy <- function(fit, listw, R = IMPACT_DRAWS, seed = SEED, terms = "ln_iri") {
  tr <- spatialreg::trW(as(listw, "CsparseMatrix"), m = 30, type = "mult")
  point <- spatialreg::impacts(fit, tr = tr)
  w <- c(1, as.numeric(tr) / length(listw$neighbours))
  V <- fit$resvar
  par <- c(rho = unname(fit$rho), fit$coefficients)
  stopifnot(is.matrix(V), all(is.finite(V)), listw$style == "W",
            all(terms %in% names(par)), !anyDuplicated(terms))
  set.seed(seed, kind = "Mersenne-Twister", normal.kind = "Inversion")
  Z <- matrix(rnorm(3L * R), ncol = 3L)
  interval <- if (fit$type == "sac") fit$interval1 else fit$interval
  if (is.null(interval)) interval <- c(-1, 1)
  # Horner evaluation of the same 30 trace terms as spatialreg::impacts.
  rho <- c(par[["rho"]], par[["rho"]] + sqrt(V["rho", "rho"]) * Z[, 1])
  keep <- rho > interval[1] & rho < interval[2]
  stopifnot(keep[1], sum(keep) > 2L)
  rho <- rho[keep]
  own <- lagged <- multiplier <- 0
  for (j in rev(seq_along(tr))) {
    own <- rho * own + w[j]
    lagged <- rho * lagged + w[j + 1L]
    multiplier <- rho * multiplier + 1
  }
  dplyr::bind_rows(lapply(terms, function(term) {
    lag <- paste0("lag.", term)
    keys <- c("rho", term, if (lag %in% names(par)) lag)
    if (fit$type == "mixed" && !startsWith(term, "Reg_Name") && length(keys) != 3L)
      stop("Missing lagged term for ", term)
    draws <- Z[, seq_along(keys), drop = FALSE] %*% chol(V[keys, keys])
    b <- par[[term]] + c(0, draws[, 2])[keep]
    t <- if (length(keys) == 3L) par[[lag]] + c(0, draws[, 3])[keep] else 0
    direct <- own * b + lagged * t
    total <- multiplier * (b + t)
    indirect <- total - direct
    # Compare point estimates against the package before exporting any intervals.
    i <- match(term, sub(" (dy/dx|[(]F[)])$", "", attr(point, "bnames")))
    expected <- c(point$direct[i], point$indirect[i], point$total[i])
    stopifnot(max(abs(expected - c(direct[1], indirect[1], total[1]))) < 1e-9)
    summarize_effect <- function(x, name) {
      sim <- x[-1]
      ci <- quantile(sim, c(.025, .975), names = FALSE)
      p <- 2 * pnorm(-abs(mean(sim) / sd(sim)))
      stopifnot(all(is.finite(c(ci, p))))
      setNames(c(x[1], ci, p), paste0(name, c("", "_lo", "_hi", "_p")))
    }
    tibble::as_tibble_row(c(summarize_effect(direct, "direct"),
                            summarize_effect(indirect, "indirect"),
                            summarize_effect(total, "total"))) |>
      dplyr::mutate(variable = term, .before = 1)
  }))
}

# Use the same covariance for equation coefficients, rho and impact draws.
road_row <- function(fit, imp, listw, N, model, W) {
  r <- imp[imp$variable == "ln_iri", ]
  beta <- fit$coefficients[["ln_iri"]]
  se <- sqrt(fit$resvar["ln_iri", "ln_iri"])
  rho_se <- sqrt(fit$resvar["rho", "rho"])
  stopifnot(nrow(r) == 1L, is.finite(se), se > 0, is.finite(rho_se), rho_se > 0,
            all(is.finite(c(r$direct, r$direct_lo, r$direct_hi, r$direct_p))))
  set.seed(SEED)
  rmc <- spdep::moran.mc(residuals(fit), listw, nsim = MORAN_PERM, zero.policy = TRUE, alternative = "two.sided")
  tibble(N = N, model = model, W = W, inference_quantity = "LeSage-Pace direct impact",
         estimate = r$direct, CI_low = r$direct_lo, CI_high = r$direct_hi, p = r$direct_p,
         indirect = r$indirect, indirect_lo = r$indirect_lo, indirect_hi = r$indirect_hi, indirect_p = r$indirect_p,
         total = r$total, total_lo = r$total_lo, total_hi = r$total_hi, total_p = r$total_p,
         beta_structural = beta, se_structural = se, p_structural = 2 * pnorm(-abs(beta / se)),
         rho = unname(fit$rho), rho_se = rho_se, logLik = as.numeric(logLik(fit)), AIC = AIC(fit),
         residual_Moran = unname(rmc$statistic), residual_Moran_p = rmc$p.value)
}

# Use analytic Fisher information for the larger road samples. Discard
# the temporary numerical standard errors for these Matrix fits.
fit_exposure <- function(d, q) {
  large <- nrow(d) > N_EIGEN_MAX
  fit <- spatialreg::lagsarlm(FORMULA_MAIN, data = d, listw = q$listw, Durbin = DURBIN_SET,
    method = fit_method(nrow(d)), zero.policy = TRUE, control = list(optimHess = large))
  if (large) {
    fit$resvar <- fisher_cov(fit, q$listw, q$nb)
    fit$rest.se <- sqrt(diag(fit$resvar)[names(fit$coefficients)])
    fit$rho.se <- sqrt(fit$resvar["rho", "rho"])
    fit$ase <- TRUE
  }
  fit
}

# Keep the unmatched legacy field and any radius coefficients out of Table 15.
export_exposures <- function(x, dir) {
  legacy <- x$exposure == "ave_iri_pub"
  main <- x[!legacy & x$model == "SDM", ]
  stopifnot(sum(legacy) == 1L, nrow(main) == 8L, !anyDuplicated(main$exposure),
            all(main$inference_quantity == "LeSage-Pace direct impact"))
  readr::write_csv(main, file.path(dir, "robustness_road_exposure.csv"))
  readr::write_csv(x[legacy, ], file.path(dir, "legacy_study_layer.csv"))
  if (any(x$model != "SDM"))
    readr::write_csv(x[x$model != "SDM", ], file.path(dir, "radius_models.csv"))
}

# Compute Fisher covariance by connected component using sparse Cholesky solves.
# Large Matrix fits can have an indefinite numerical Hessian.
fisher_cov <- function(fit, listw, nb) {
  n <- nrow(fit$X); X <- fit$X; s2 <- fit$s2; r <- fit$rho
  d <- spdep::card(nb); sw <- sqrt(d)
  Wij <- methods::as(methods::as(listw, "CsparseMatrix"), "generalMatrix")
  B <- Matrix::Diagonal(n, sw) %*% Wij %*% Matrix::Diagonal(n, 1 / sw)
  stopifnot(listw$style == "W", all(d > 0), isSymmetric(B, tol = 1e-10))
  B <- Matrix::forceSymmetric(B)
  groups <- unname(split(seq_len(n), spdep::n.comp.nb(nb)$comp.id))
  trG <- trGtG <- trGG <- 0; h <- numeric(n); xb <- drop(X %*% fit$coefficients)
  for (ids in groups) {
    k <- length(ids); b <- B[ids, ids, drop = FALSE]; w <- d[ids]
    cholQ <- Matrix::Cholesky(Matrix::forceSymmetric(Matrix::Diagonal(k) - r * b), LDL = FALSE)
    h[ids] <- drop(as.matrix(Matrix::solve(cholQ, b %*% (sqrt(w) * xb[ids]), system = "A"))) / sqrt(w)
    for (j0 in seq(1, k, by = 48)) {
      j  <- j0:min(k, j0 + 47)
      hh <- as.matrix(Matrix::solve(cholQ, as.matrix(b[, j, drop = FALSE]), system = "A"))
      trG <- trG + sum(hh[cbind(j, seq_along(j))]); hh2 <- hh * hh
      trGG <- trGG + sum(hh2); trGtG <- trGtG + sum(as.numeric(crossprod(1 / w, hh2)) * w[j])
    }
  }
  p <- ncol(X); v <- s2 * (s2 * trGtG + crossprod(h)) + trGG * s2^2
  info <- matrix(0, p + 2, p + 2)
  info[1, 1] <- n / 2; info[1, 2] <- info[2, 1] <- s2 * trG; info[2, 2] <- v
  info[2, -(1:2)] <- info[-(1:2), 2] <- s2 * crossprod(X, h); info[-(1:2), -(1:2)] <- s2 * crossprod(X)
  nm <- sqrt(diag(info)); sc <- info / outer(nm, nm)
  cov <- s2^2 * chol2inv(chol(sc)) / outer(nm, nm)
  dimnames(cov) <- list(c("sigma", "rho", colnames(X)), c("sigma", "rho", colnames(X)))
  cov
}
