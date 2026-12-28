# Tables 5–15 and selected analyses from Tables A2 and A4 use the prepared CSVs in data/.
suppressPackageStartupMessages({
  library(dplyr); library(readr); library(tibble); library(spdep); library(spatialreg); library(lmtest)
})

args_run <- commandArgs(trailingOnly = TRUE)

DATA <- "data"
barangay_file <- file.path(DATA, "barangay_analysis.csv.gz")
municipal_file <- file.path(DATA, "municipal_models.csv.gz")
sections <- c("core", "poverty", "weights", "roads", "pixel", "municipal", "regional")
valid_options <- paste0("--", c(sections, "check"))
unknown <- setdiff(args_run, valid_options)
if (length(unknown)) stop("Unknown option ", paste(unknown, collapse = ", "))
opt <- intersect(args_run, valid_options)
if (length(opt) > 1L) stop("Choose one section or omit the option for all.")
do_check <- identical(opt, "--check")
run <- if (!length(opt)) sections else sub("^--", "", opt)
if (!file.exists(barangay_file))
  stop("Run from the extracted repository root. Missing ", barangay_file)
if ((do_check || "municipal" %in% run) && !file.exists(municipal_file))
  stop("Missing ", municipal_file, ". Download the full repository or select a barangay analysis.")
# Pin the input bytes as well as the number of neighbors. A graph can change
# while preserving every row count and degree.
files <- c("run_models.R", barangay_file)
if (do_check || "municipal" %in% run) files <- c(files, municipal_file)
if (do_check || "regional" %in% run) files <- c(files, "code/regional.R")
if (any(!file.exists(files))) stop("Missing: ", paste(files[!file.exists(files)], collapse = ", "))
if ("sha256sum" %in% getNamespaceExports("tools")) {
  expected <- c("3c3d3d070416906fc23160e948c7a942ae39ec17f68439f9efb71c6fcf09638e",
                "15d183350c64b917d3d65d8342210fdbe5d8507a8904c469fb525c1c324f4df5")
  inputs <- intersect(c(barangay_file, municipal_file), files)
  if (!all(tools::sha256sum(inputs) == expected[seq_along(inputs)]))
    stop("Input checksum mismatch. Use the original compressed model files.")
} else warning("Use R 4.5 or later to verify SHA-256 input checksums.")
OUT <- "output/tables"
PUB <- "output/publication"
records <- file.path("output/provenance", paste0(run, ".txt"))
if (!do_check) {
  dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
  dir.create("output/provenance", recursive = TRUE, showWarnings = FALSE)
  if (any(c("regional", "roads") %in% run)) dir.create(PUB, recursive = TRUE, showWarnings = FALSE)
  # An interrupted fit must leave the combined result set unverified.
  for (record in records) writeLines("Incomplete run", record)
  writeLines(capture.output(sessionInfo()), "output/session_info.txt")
}

# Model and simulation settings
SEED <- 42; IMPACT_DRAWS <- 2000; MORAN_PERM <- 999
OUTCOME <- "dpov_1518_c4aw"; IRI_PRIMARY <- "iri_lw_2015s"
CONTROLS <- c("pov2015_c4aw", "ln_built_mean", "ln_pop2015")
FORMULA_MAIN <- dpov_1518_c4aw ~ ln_iri + pov2015_c4aw + ln_built_mean + ln_pop2015 + Reg_Name
DURBIN_SET <- ~ ln_iri + pov2015_c4aw + ln_built_mean + ln_pop2015
N_EIGEN_MAX <- 5000
fit_method <- function(n) if (n <= N_EIGEN_MAX) "eigen" else "Matrix"

# Read identifiers as text to preserve leading zeros.
rd_exact <- function(f, chr) utils::read.csv(f, colClasses = setNames(rep("character", length(chr)), chr), stringsAsFactors = FALSE)

bgy <- rd_exact(barangay_file, c("Bgy_Code", "Reg_Name", "pixel_group", "adm3_id"))
stopifnot(nrow(bgy) == 10983L, !anyDuplicated(bgy$Bgy_Code), !anyNA(bgy$Bgy_Code),
          !anyNA(bgy$Reg_Name), all(nzchar(trimws(bgy$Reg_Name))),
          all(bgy$main_sample %in% c(0, 1)), sum(bgy$main_sample) == 3279L)
edges <- function(w) {
  x <- bgy[[paste0(w, "_ids")]]
  x[is.na(x)] <- ""
  nb <- strsplit(x, "|", fixed = TRUE)
  e <- data.frame(from = rep(bgy$Bgy_Code, lengths(nb)), to = unlist(nb, use.names = FALSE))
  stopifnot(all(e$to %in% bgy$Bgy_Code), all(e$from != e$to), !anyDuplicated(e))
  e
}
eq <- edges("queen")
er <- edges("rook")

# Keep the sample order when converting neighbor IDs to row indices.
validate_edges <- function(e, codes) {
  stopifnot(!anyNA(codes), !anyDuplicated(codes), !anyNA(e), !anyDuplicated(e),
            all(e$from %in% codes), all(e$to %in% codes), all(e$from != e$to))
  ij <- paste(e$from, e$to, sep = "|")
  if (!all(paste(e$to, e$from, sep = "|") %in% ij)) stop("Nonreciprocal neighbor links")
}
validate_edges(eq, bgy$Bgy_Code)
validate_edges(er, bgy$Bgy_Code)
nb_from_edges <- function(codes, e, type = "queen") {
  e <- e[e$from %in% codes & e$to %in% codes, ]
  i <- match(e$from, codes); j <- match(e$to, codes)
  nb <- split(j, factor(i, levels = seq_along(codes)))
  nb <- lapply(nb, function(v) if (length(v)) sort(unique(as.integer(v))) else 0L)
  names(nb) <- NULL
  structure(nb, class = "nb", region.id = as.character(seq_along(codes)), call = NULL, type = type, sym = TRUE)
}

# Remove isolates before row-standardizing the weights.
weights_from_nb <- function(d, nb) {
  repeat { iso <- card(nb) == 0; if (!any(iso)) break; nb <- subset(nb, !iso); d <- d[!iso, ] }
  list(data = d, nb = nb, listw = nb2listw(nb, style = "W"))
}
queen_weights <- function(d, e = eq) weights_from_nb(d, nb_from_edges(d$Bgy_Code, e))

impacts_tidy <- function(fit, listw, R = IMPACT_DRAWS, seed = SEED) {
  set.seed(seed)
  tr <- trW(as(listw, "CsparseMatrix"), type = "mult")
  im <- impacts(fit, tr = tr, R = R); s <- summary(im, zstats = TRUE, short = TRUE)
  q <- function(m) t(apply(m, 2, quantile, c(.025, .975)))
  qd <- q(im$sres$direct); qi <- q(im$sres$indirect); qt <- q(im$sres$total)
  tibble(variable = gsub(" dy/dx.*$", "", rownames(s$zmat)),
         direct = as.numeric(im$res$direct), direct_lo = qd[, 1], direct_hi = qd[, 2], direct_p = s$pzmat[, 1],
         indirect = as.numeric(im$res$indirect), indirect_lo = qi[, 1], indirect_hi = qi[, 2], indirect_p = s$pzmat[, 2],
         total = as.numeric(im$res$total), total_lo = qt[, 1], total_hi = qt[, 2], total_p = s$pzmat[, 3])
}
road_row <- function(fit, imp, listw, N, model, W) {
  r <- imp[imp$variable == "ln_iri", ]
  stopifnot(nrow(r) == 1L, all(is.finite(unlist(r[setdiff(names(r), "variable")]))),
            r$direct_lo < r$direct_hi, r$direct_p >= 0, r$direct_p <= 1)
  if (N > N_EIGEN_MAX) {
    # Use the same Fisher matrix for equation-level inference and simulated impacts.
    # summary.Sarlm can retain the initial numerical Hessian standard errors.
    beta <- fit$coefficients[["ln_iri"]]
    se <- sqrt(fit$resvar["ln_iri", "ln_iri"])
    rho_se <- sqrt(fit$resvar["rho", "rho"])
    p_beta <- 2 * pnorm(-abs(beta / se))
  } else {
    cf <- summary(fit)$Coef["ln_iri", ]
    beta <- unname(cf[1]); se <- unname(cf[2]); p_beta <- unname(cf[4])
    rho_se <- unname(fit$rho.se)
  }
  stopifnot(all(is.finite(c(beta, se, p_beta, rho_se))), se > 0, rho_se > 0)
  set.seed(SEED); rmc <- moran.mc(residuals(fit), listw, nsim = MORAN_PERM, zero.policy = TRUE, alternative = "two.sided")
  tibble(N = N, model = model, W = W, inference_quantity = "LeSage-Pace direct impact",
         estimate = r$direct, CI_low = r$direct_lo, CI_high = r$direct_hi, p = r$direct_p,
         indirect = r$indirect, indirect_lo = r$indirect_lo, indirect_hi = r$indirect_hi, indirect_p = r$indirect_p,
         total = r$total, total_lo = r$total_lo, total_hi = r$total_hi, total_p = r$total_p,
         beta_structural = beta, se_structural = se, p_structural = p_beta,
         rho = unname(fit$rho), rho_se = rho_se, logLik = as.numeric(logLik(fit)), AIC = AIC(fit),
         residual_Moran = unname(rmc$statistic), residual_Moran_p = rmc$p.value)
}

# Compute Fisher covariance by connected component using sparse Cholesky solves.
# Large Matrix fits can have an indefinite numerical Hessian.
fisher_cov <- function(fit, listw, nb) {
  n <- nrow(fit$X); X <- fit$X; s2 <- fit$s2; r <- fit$rho
  d <- spdep::card(nb); sw <- sqrt(d)
  Wij <- methods::as(methods::as(listw, "CsparseMatrix"), "generalMatrix")
  B <- Matrix::forceSymmetric(Matrix::Diagonal(n, sw) %*% Wij %*% Matrix::Diagonal(n, 1 / sw))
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
say <- function(...) cat(format(Sys.time(), "%H:%M:%S"), sprintf(...), "\n")

# Poverty definitions and road exposures (Tables 13 and 15)
F_LADDER <- dpov ~ ln_iri + pov_base + ln_built_mean + ln_pop2015 + Reg_Name
D_LADDER <- ~ ln_iri + pov_base + ln_built_mean + ln_pop2015
ladder_spec <- tribble(~construction_id, ~model, ~outcome, ~baseline,
  "C0_legacy_SAC", "SAC", "dpov_1518", "pov2015_p", "C0_legacy_SDM", "SDM", "dpov_1518", "pov2015_p",
  "C0", "SDM", "dpov_C0", "c0_15", "C1a", "SDM", "dpov_C1a", "c1_15", "C1b", "SDM", "dpov_C1b", "c1_15",
  "C1c", "SDM", "dpov_C1c", "c1_15", "C2a", "SDM", "dpov_C2a", "c2n_15", "C2b", "SDM", "dpov_C2b", "c2b_15",
  "C3", "SDM", "dpov_C3", "c3_15", "C4aw", "SDM", "dpov_1518_c4aw", "pov2015_c4aw")

roads <- c("iri_lw_2015s", "iri_lw_1517", "iri_lw_2019", "iri_lw_primary", "iri_lw_secondary",
           "iri_lw_all", "iri_sm_all", "iri_worst_all", "ave_iri_pub")
# The combined file includes sensitivity samples. main_sample identifies the baseline.
s2 <- bgy[bgy$main_sample == 1L, ]
stopifnot(all(complete.cases(s2[c(OUTCOME, IRI_PRIMARY, CONTROLS, "Reg_Name")])),
          all(s2[[IRI_PRIMARY]] > 0), nrow(s2) == 3279L)
s2$ln_iri <- log(s2[[IRI_PRIMARY]]); s2$Reg_Name <- droplevels(factor(s2$Reg_Name))
qw <- queen_weights(s2); dat <- qw$data; nb <- qw$nb; lw <- qw$listw
dat$Reg_Name <- droplevels(dat$Reg_Name); n_iso <- nrow(s2) - nrow(dat)

stopifnot(n_iso == 0L, nrow(dat) == 3279L, sum(card(nb)) == 9828L, n.comp.nb(nb)$nc == 77L)
say("analytical sample N = %d (queen links %d)", nrow(dat), sum(card(nb)))
df <- dat
knn_nb <- function(d, k) {
  e <- edges(paste0("knn", k))
  validate_edges(e, d$Bgy_Code)
  nb_from_edges(d$Bgy_Code, e, paste0("symmetric kNN-", k))
}
n <- nrow(dat)
nb_queen <- nb; nb_knn5 <- knn_nb(dat, 5); nb_knn10 <- knn_nb(dat, 10)
nb_rook <- nb_from_edges(dat$Bgy_Code, er, "rook")
nb_q <- nb_queen; attr(nb_q, "region.id") <- as.character(seq_len(n))
nb_k <- nb_knn5; attr(nb_k, "region.id") <- as.character(seq_len(n))
W_LIST <- list(queen = nb_queen, knn5 = nb_knn5, hybrid_queen_knn5 = union.nb(nb_q, nb_k), rook = nb_rook, knn10 = nb_knn10)
attr(W_LIST$hybrid_queen_knn5, "type") <- "queen plus symmetric kNN-5"
wrows <- list()

if (do_check) {
  graph_counts <- t(vapply(W_LIST, function(g) {
    a <- weights_from_nb(dat, g)
    c(N = nrow(a$data), links = sum(card(a$nb)), components = n.comp.nb(a$nb)$nc)
  }, numeric(3)))
  print(graph_counts)
  stopifnot(all(graph_counts[, "N"] == c(3279, 3279, 3279, 3277, 3279)),
            all(graph_counts[, "links"] == c(9828, 19866, 20432, 9232, 39204)),
            all(graph_counts[, "components"] == c(77, 40, 38, 81, 26)))
  count_model <- function(x, y, base) {
    ok <- !is.na(bgy[[x]]) & bgy[[x]] > 0 &
      complete.cases(bgy[c(y, base, "ln_built_mean", "ln_pop2015", "Reg_Name")])
    d <- bgy[ok, ]
    nrow(queen_weights(d)$data)
  }
  n13 <- mapply(function(y, b) count_model(IRI_PRIMARY, y, b), ladder_spec$outcome, ladder_spec$baseline)
  n15 <- vapply(roads, function(x) count_model(x, OUTCOME, "pov2015_c4aw"), integer(1))
  print(setNames(n13, ladder_spec$construction_id))
  print(n15)
  stopifnot(all(n13 == c(2941, 2941, 3032, 3028, 3028, 3156, 3056, 3056, 3422, 3279)),
            all(n15 == c(3279, 3827, 7216, 4458, 6752, 10823, 10823, 10823, 10823)))
}

if ("core" %in% run) {
  desc_vars <- c("pov2015_c4aw", "pov2018_c4aw", "dpov_1518_c4aw", IRI_PRIMARY, "ln_iri", "ln_built_mean", "ln_pop2015")
  write_csv(bind_rows(lapply(desc_vars, function(v) { x <- df[[v]]
    tibble(variable = v, N = sum(!is.na(x)), mean = mean(x, na.rm = TRUE), sd = sd(x, na.rm = TRUE),
           min = min(x, na.rm = TRUE), median = median(x, na.rm = TRUE), max = max(x, na.rm = TRUE)) })),
    file.path(OUT, "descriptive_statistics.csv"))

  write_csv(bind_rows(lapply(c("pov2012_c4aw", "pov2015_c4aw", OUTCOME, "ln_iri"), function(v) {
    x <- df[[v]]; mt <- moran.test(x, lw, zero.policy = TRUE, alternative = "two.sided")
    set.seed(SEED); mc <- moran.mc(x, lw, nsim = MORAN_PERM, zero.policy = TRUE, alternative = "greater")
    tibble(variable = v, I = unname(mt$estimate[1]), expectation = unname(mt$estimate[2]), variance = unname(mt$estimate[3]),
           z = as.numeric(mt$statistic), p_analytic = as.numeric(mt$p.value), p_perm = mc$p.value, n_perm = MORAN_PERM) })),
    file.path(OUT, "global_moran.csv"))

  lisa_counts <- bind_rows(lapply(c(OUTCOME, "pov2015_c4aw"), function(v) {
    x <- df[[v]]; lm_ <- localmoran(x, lw, zero.policy = TRUE, alternative = "two.sided")
    z <- as.numeric(scale(x)); lz <- lag.listw(lw, z); pf <- p.adjust(lm_[, "Pr(z != E(Ii))"], method = "fdr")
    qd <- ifelse(z >= 0 & lz >= 0, "HH", ifelse(z < 0 & lz < 0, "LL", ifelse(z >= 0, "HL", "LH")))
    cl <- ifelse(pf < 0.05, qd, "Not significant")
    tibble(variable = v, HH = sum(cl == "HH"), LL = sum(cl == "LL"), HL = sum(cl == "HL"), LH = sum(cl == "LH"),
           not_significant = sum(cl == "Not significant")) }))
  write_csv(lisa_counts, file.path(OUT, "lisa_counts.csv"))

  ols <- lm(FORMULA_MAIN, data = df); os <- summary(ols); oci <- confint(ols)
  write_csv(tibble(term = names(coef(ols)), estimate = coef(ols), se = os$coefficients[, 2], ci_lo = oci[, 1], ci_hi = oci[, 2],
                   t = os$coefficients[, 3], p = os$coefficients[, 4]), file.path(OUT, "ols_results.csv"))
  write_csv(tibble(N = nobs(ols), r2 = os$r.squared, adj_r2 = os$adj.r.squared, F = os$fstatistic[["value"]],
                   df1 = os$fstatistic[["numdf"]], df2 = os$fstatistic[["dendf"]], logLik = as.numeric(logLik(ols)),
                   AIC = AIC(ols), BIC = BIC(ols)), file.path(OUT, "ols_fit_statistics.csv"))
  mt_ols <- lm.morantest(ols, lw, zero.policy = TRUE, alternative = "two.sided")
  rs <- lm.RStests(ols, lw, zero.policy = TRUE, test = "all")
  write_csv(bind_rows(
    tibble(test = "residual_Moran", statistic = unname(mt_ols$estimate[1]), expectation = unname(mt_ols$estimate[2]),
           variance = unname(mt_ols$estimate[3]), z = as.numeric(mt_ols$statistic), df = NA_real_, p = as.numeric(mt_ols$p.value)),
    bind_rows(lapply(c("RSerr", "RSlag", "adjRSerr", "adjRSlag", "SARMA"), function(k)
      tibble(test = k, statistic = unname(rs[[k]]$statistic), expectation = NA_real_, variance = NA_real_, z = NA_real_,
             df = unname(rs[[k]]$parameter), p = rs[[k]]$p.value)))), file.path(OUT, "ols_spatial_diagnostics.csv"))
  bp <- bptest(ols, studentize = TRUE)
  write_csv(tibble(test = "Breusch-Pagan (Koenker)", statistic = unname(bp$statistic), df = unname(bp$parameter), p = bp$p.value),
            file.path(OUT, "ols_conventional_diagnostics.csv"))

  say("spatial models")
  sar <- lagsarlm(FORMULA_MAIN, data = df, listw = lw, method = "eigen", zero.policy = TRUE)
  sem <- errorsarlm(FORMULA_MAIN, data = df, listw = lw, method = "eigen", zero.policy = TRUE)
  sdm <- lagsarlm(FORMULA_MAIN, data = df, listw = lw, Durbin = DURBIN_SET, method = "eigen", zero.policy = TRUE)
  sac <- sacsarlm(FORMULA_MAIN, data = df, listw = lw, method = "eigen", zero.policy = TRUE)
  fits <- list(OLS = ols, SAR = sar, SEM = sem, SDM = sdm, SAC = sac)
  write_csv(bind_rows(lapply(names(fits), function(m) { f <- fits[[m]]
    set.seed(SEED); mc <- moran.mc(residuals(f), lw, nsim = MORAN_PERM, zero.policy = TRUE, alternative = "two.sided")
    tibble(model = m, N = length(residuals(f)), logLik = as.numeric(logLik(f)), AIC = AIC(f), BIC = BIC(f),
           rho = if (is.null(f$rho)) NA_real_ else f$rho, lambda = if (is.null(f$lambda)) NA_real_ else f$lambda,
           rho_se = if (is.null(f$rho.se)) NA_real_ else f$rho.se,
           lambda_se = if (is.null(f$lambda.se)) NA_real_ else f$lambda.se,
           residual_Moran = unname(mc$statistic), residual_Moran_p = mc$p.value) })) |>
    mutate(delta_AIC = AIC - min(AIC), .after = AIC), file.path(OUT, "model_comparison.csv"))
  # Table 11B. The SDM nests SAR. Unlagged regional effects preclude the SEM restriction.
  lr_sar <- LR.Sarlm(sdm, sar)
  write_csv(tibble(comparison = "SDM vs SAR", LR = as.numeric(lr_sar$statistic),
                   df = as.integer(lr_sar$parameter), p = pchisq(LR, df, lower.tail = FALSE)),
            file.path(OUT, "model_restriction_tests.csv"))
  imp_c4aw <- impacts_tidy(sdm, lw)
  core_impacts <- imp_c4aw |> filter(variable %in% c("ln_iri", CONTROLS))
  stopifnot(nrow(core_impacts) == 4L, setequal(core_impacts$variable, c("ln_iri", CONTROLS)))
  write_csv(core_impacts, file.path(OUT, "sdm_impacts.csv"))
  fit_c4aw <- sdm; lw_c4aw <- lw; N_REC <- nrow(dat)
}

if ("poverty" %in% run) {
  say("Poverty constructions")
  ladder <- list()
  for (i in seq_len(nrow(ladder_spec))) {
    sp <- ladder_spec[i, ]
    ok <- !is.na(bgy[[IRI_PRIMARY]]) & bgy[[IRI_PRIMARY]] > 0 &
          complete.cases(bgy[, c(sp$outcome, sp$baseline, "ln_built_mean", "ln_pop2015", "Reg_Name")])
    d <- bgy[ok, ]; d$dpov <- d[[sp$outcome]]; d$pov_base <- d[[sp$baseline]]
    d$ln_iri <- log(d[[IRI_PRIMARY]]); d$Reg_Name <- droplevels(factor(d$Reg_Name))
    q <- queen_weights(d); d <- q$data; d$Reg_Name <- droplevels(d$Reg_Name)
    fit <- if (sp$model == "SAC") sacsarlm(F_LADDER, data = d, listw = q$listw, method = "eigen", zero.policy = TRUE) else
      lagsarlm(F_LADDER, data = d, listw = q$listw, Durbin = D_LADDER, method = fit_method(nrow(d)), zero.policy = TRUE)
    imp <- impacts_tidy(fit, q$listw)
    ladder[[i]] <- bind_cols(sp[, "construction_id"], road_row(fit, imp, q$listw, nrow(d), sp$model, "queen"))
    say("  %-14s N = %d direct %+.5f p = %.3f", sp$construction_id, nrow(d), ladder[[i]]$estimate, ladder[[i]]$p)
  }
  write_csv(bind_rows(ladder), file.path(OUT, "robustness_poverty_construction.csv"))
}

if ("weights" %in% run) {
  say("Alternative weights")
  for (w in names(W_LIST)) {
    q <- weights_from_nb(dat, W_LIST[[w]]); dw <- q$data; dw$Reg_Name <- droplevels(dw$Reg_Name); lww <- q$listw; cd <- card(q$nb)
    o <- lm(FORMULA_MAIN, data = dw)
    mo <- moran.test(dw[[OUTCOME]], lww, zero.policy = TRUE, alternative = "two.sided")
    mr <- lm.morantest(o, lww, zero.policy = TRUE, alternative = "two.sided")
    fit <- lagsarlm(FORMULA_MAIN, data = dw, listw = lww, Durbin = DURBIN_SET, method = "eigen", zero.policy = TRUE)
    r <- impacts_tidy(fit, lww); r <- r[r$variable == "ln_iri", ]
    wrows[[w]] <- tibble(W = w, N = nrow(dw), nonzero_links = sum(cd), avg_neighbors = mean(cd), min_neighbors = min(cd),
                         max_neighbors = max(cd),
                         n_at_min = sum(cd == min(cd)), n_at_max = sum(cd == max(cd)),
                         percent_nonzero = 100 * sum(cd) / length(cd)^2, components = n.comp.nb(q$nb)$nc, outcome_Moran = unname(mo$estimate[1]),
                         OLS_resid_Moran = unname(mr$estimate[1]), SDM_rho = unname(fit$rho), SDM_AIC = AIC(fit),
                         estimate = r$direct, CI_low = r$direct_lo, CI_high = r$direct_hi, p = r$direct_p)
    say("  %-18s N = %d AIC %.3f direct %+.5f p = %.3f", w, nrow(dw), AIC(fit), r$direct, r$direct_p)
  }
  write_csv(bind_rows(wrows) |> mutate(delta_AIC_vs_Queen = ifelse(N == nrow(dat), SDM_AIC - SDM_AIC[W == "queen"], NA_real_)),
            file.path(OUT, "robustness_weights.csv"))
}

if ("roads" %in% run) {
  say("Road exposures")
  erows <- list()
  for (col in roads) {
    if (col == IRI_PRIMARY && "core" %in% run) {
      erows[[col]] <- bind_cols(tibble(exposure = col), road_row(fit_c4aw, imp_c4aw, lw_c4aw, N_REC, "SDM", "queen"))
      next
    }
    ok <- !is.na(bgy[[col]]) & bgy[[col]] > 0 & complete.cases(bgy[, c(OUTCOME, CONTROLS, "Reg_Name")])
    d <- bgy[ok, ]; d$ln_iri <- log(d[[col]]); d$Reg_Name <- droplevels(factor(d$Reg_Name))
    q <- queen_weights(d); d <- q$data; d$Reg_Name <- droplevels(d$Reg_Name)
    large <- nrow(d) > N_EIGEN_MAX
    fit <- lagsarlm(FORMULA_MAIN, data = d, listw = q$listw, Durbin = DURBIN_SET,
                    method = fit_method(nrow(d)), zero.policy = TRUE, control = list(optimHess = large))
    if (large) {
      fit$resvar <- fisher_cov(fit, q$listw, q$nb)
      stopifnot(all(is.finite(fit$resvar)), !is.null(chol(fit$resvar)))
      fit$rest.se <- sqrt(diag(fit$resvar)[names(fit$coefficients)])
      fit$rho.se <- sqrt(fit$resvar["rho", "rho"])
      fit$ase <- TRUE
    }
    imp <- tryCatch(impacts_tidy(fit, q$listw), error = function(e)
      stop("Direct impact unavailable for ", col, ": ", conditionMessage(e)))
    res <- road_row(fit, imp, q$listw, nrow(d), "SDM", "queen")
    erows[[col]] <- bind_cols(tibble(exposure = col), res)
    say("  %-17s N = %d %s %+.5f p = %.3f", col, nrow(d), res$inference_quantity, res$estimate, res$p)
  }
  exposure_results <- bind_rows(erows)
  stopifnot(nrow(exposure_results) == length(roads), !anyDuplicated(exposure_results$exposure),
            all(is.finite(exposure_results$estimate)))
  # Table 15 follows Panel A order. The diagnostic export also includes ave_iri_pub.
  ids <- c("iri_lw_2015s", "iri_lw_1517", "iri_lw_primary", "iri_lw_secondary",
           "iri_lw_2019", "iri_lw_all", "iri_sm_all", "iri_worst_all")
  tab15 <- exposure_results[match(ids, exposure_results$exposure), ] |>
    select(exposure, N, model, inference_quantity, estimate, CI_low, CI_high, p) |>
    mutate(draws = IMPACT_DRAWS, seed = SEED)
  stopifnot(identical(tab15$exposure, ids), all(tab15$model == "SDM"),
            all(tab15$N == c(3279, 3827, 4458, 6752, 7216, 10823, 10823, 10823)),
            all(tab15$inference_quantity == "LeSage-Pace direct impact"))
  write_csv(tab15, file.path(PUB, "table15b.csv"))
  write_csv(exposure_results, file.path(OUT, "robustness_road_exposure.csv"))
}

# Average the same baseline observations by pixel pair or ADM3 municipality.
aggregate_by <- function(id) {
  x <- dat
  x$Bgy_Code <- id
  x |> filter(!is.na(Bgy_Code), !Bgy_Code %in% c("", "NA_NA")) |>
    group_by(Bgy_Code) |>
    summarise(across(c(ln_iri, dpov_1518_c4aw, pov2015_c4aw, ln_built_mean, ln_pop2015), mean),
              Reg_Name = names(which.max(table(as.character(Reg_Name)))), .groups = "drop") |>
    arrange(Bgy_Code)
}

fit_support <- function(name, d, e, expected, link_count, f = FORMULA_MAIN, durbin_spec = DURBIN_SET) {
  validate_edges(e, d$Bgy_Code)
  d$Reg_Name <- factor(d$Reg_Name)
  q <- queen_weights(d, e)
  q$data$Reg_Name <- droplevels(q$data$Reg_Name)
  stopifnot(nrow(q$data) == expected, sum(card(q$nb)) == link_count)
  if (do_check) {
    say("%s checked: N = %d, directed links = %d", name, expected, link_count)
    return(invisible(NULL))
  }
  fit <- lagsarlm(f, data = q$data, listw = q$listw, Durbin = durbin_spec, method = "eigen", zero.policy = TRUE)
  res <- road_row(fit, impacts_tidy(fit, q$listw), q$listw, nrow(q$data), "SDM", "queen")
  say("%s N = %d direct %+.6f", name, expected, res$estimate)
  bind_cols(tibble(support = name, units_before_isolates = nrow(d)), res)
}

if (do_check || "pixel" %in% run) {
  e <- eq[eq$from %in% dat$Bgy_Code & eq$to %in% dat$Bgy_Code, ]
  group <- dat$pixel_group
  stopifnot(!anyNA(group), length(unique(group)) == 2148L)
  ge <- unique(data.frame(from = group[match(e$from, dat$Bgy_Code)], to = group[match(e$to, dat$Bgy_Code)]))
  ge <- ge[ge$from != ge$to, ]
  out_pixel <- fit_support("Pixel clusters", aggregate_by(group), ge, 2146, 5866)
  if (!do_check) write_csv(out_pixel, file.path(OUT, "pixel_model.csv"))
}

if (do_check || "municipal" %in% run) {
  m <- rd_exact(municipal_file, c("unit", "basis", "neighbors", "Reg_Name"))
  unpack <- function(tab) {
    links <- strsplit(ifelse(is.na(tab$neighbors), "", tab$neighbors), "|", fixed = TRUE)
    data.frame(from = rep(tab$unit, lengths(links)), to = unlist(links, use.names = FALSE))
  }
  a <- subset(m, basis == "ADM3")
  b <- subset(m, basis == "PSA")
  b$Bgy_Code <- b$unit
  agg <- aggregate_by(dat$adm3_id)
  stopifnot(nrow(a) == 413L, nrow(b) == 412L, setequal(a$unit, agg$Bgy_Code),
            !anyDuplicated(a$unit), !anyDuplicated(b$unit), all(nchar(b$unit) == 6L),
            nrow(m) == 825L, !anyNA(b[c("unit", "ln_iri", "ln_built_mean", "ln_pop2015", "pov15", "dpov_psa", "Reg_Name")]))
  out_adm <- fit_support("ADM3", agg, unpack(a), 404, 1340)
  out_psa <- fit_support("PSA", b, unpack(b), 400, 1290,
           dpov_psa ~ ln_iri + pov15 + ln_built_mean + ln_pop2015 + Reg_Name,
           ~ ln_iri + pov15 + ln_built_mean + ln_pop2015)
  if (!do_check) write_csv(bind_rows(out_adm, out_psa), file.path(OUT, "municipal_models.csv"))
}

if ("regional" %in% run) {
  source("code/regional.R")
  region_tables(df, PUB)
}

if (do_check) {
  say("All input checks passed. No models fitted.")
} else {
  for (section in run) {
    used <- c("run_models.R", barangay_file, if (section == "municipal") municipal_file,
              if (section == "regional") "code/regional.R")
    writeLines(c(R.version.string, unname(tools::md5sum(used))),
               file.path("output/provenance", paste0(section, ".txt")))
  }
  say("Finished. Results in output/")
}
