# Replay selected stage 03 draws with the eigen method because the numerical
# Hessian can give unstable standard errors. Use the median replayed standard
# error within each scenario to calculate the share of draws with |z| > 1.96.
source("R/00_setup.R")
source("R/functions_spatial.R")
suppressPackageStartupMessages({library(sf); library(dplyr); library(readr); library(spdep); library(spatialreg)})

N_REPLAY <- 3   # replayed eigen fits per scenario

bgy <- st_read(file.path(DIR_PROC, "barangay_analysis.gpkg"), quiet = TRUE)
ids <- read_csv(file.path(DIR_DIAG, "analytical_sample_ids.csv"), col_types = cols(Bgy_Code = col_character()))$Bgy_Code
draws <- read_csv(file.path(DIR_DIAG, "generated_outcome_mc_draws.csv"), show_col_types = FALSE)

# Rebuild both stage 03 samples in the original order.
stopifnot(length(ids) == 3279L, !anyNA(ids), !anyDuplicated(ids), !anyDuplicated(bgy$Bgy_Code),
          all(ids %in% bgy$Bgy_Code))
dat <- bgy[match(ids, bgy$Bgy_Code), ]
dat$ln_iri <- log(dat[[IRI_PRIMARY]]); dat$Reg_Name <- droplevels(factor(dat$Reg_Name))
qw <- queen_weights(dat); dat <- qw$data; lw <- qw$listw

ok <- !is.na(bgy[[IRI_PRIMARY]]) & bgy[[IRI_PRIMARY]] > 0 &
  complete.cases(st_drop_geometry(bgy)[, c("dpov_1518", "pov2015_p", "ln_built_mean", "ln_pop2015")])
d0c <- bgy[ok, ]
d0c$ln_iri <- log(d0c[[IRI_PRIMARY]]); d0c$Reg_Name <- droplevels(factor(d0c$Reg_Name))
q0 <- queen_weights(d0c); d0c <- q0$data; d0c$Reg_Name <- droplevels(d0c$Reg_Name)
c0_cell_pair <- ifelse(is.na(d0c$cell_2015) | is.na(d0c$cell_2018), NA_character_,
                       paste(d0c$cell_2015, d0c$cell_2018, sep = "_"))

MC_ARMS <- list(
  C4aw = list(data = dat, listw = lw, p15 = "pov2015_c4aw", p18 = "pov2018_c4aw",
              outcome = "dpov_1518_c4aw", cell = as.character(dat$pixel_stack_1518_c4aw),
              ncell15 = pmax(dat$c4aw_ncell_2015, 1), ncell18 = pmax(dat$c4aw_ncell_2018, 1),
              formula = FORMULA_MAIN, durbin = DURBIN_SET),
  C0 = list(data = d0c, listw = q0$listw, p15 = "pov2015_p", p18 = "pov2018_p",
            outcome = "dpov_1518", cell = c0_cell_pair,
            ncell15 = rep(1, nrow(d0c)), ncell18 = rep(1, nrow(d0c)),
            formula = dpov_1518 ~ ln_iri + pov2015_p + ln_built_mean + ln_pop2015 + Reg_Name,
            durbin = ~ ln_iri + pov2015_p + ln_built_mean + ln_pop2015))
shrink <- function(ncell, rho) sqrt((1 + (ncell - 1) * rho) / ncell)

rows <- list(); t0 <- Sys.time()
for (arm in names(MC_ARMS)) {
  a <- MC_ARMS[[arm]]; d0 <- st_drop_geometry(a$data)
  cell <- a$cell
  solo <- is.na(cell) | cell == "NA_NA"
  cell[solo] <- paste0("solo_", seq_len(sum(solo)))
  ucell <- unique(cell); cidx <- match(cell, ucell)
  eig <- eigenw(a$listw)
  set.seed(SEED)                                   # same seed and RNG order as 03
  for (r in MC_ERR_CORR) for (rw in MC_RHO_W) {
    s15 <- NOISE_SD[["2015"]] * shrink(a$ncell15, rw)
    s18 <- NOISE_SD[["2018"]] * shrink(a$ncell18, rw)
    stored <- draws %>% filter(construction == arm, err_corr == r, rho_within == rw)
    stopifnot(nrow(stored) >= N_REPLAY, all(is.finite(stored$coef)),
              !anyDuplicated(stored$draw), all(stored$draw %in% seq_len(MC_DRAWS)))
    valid <- is.finite(stored$se) & stored$se > 0
    targets <- head(sort(stored$draw), N_REPLAY)
    se_e <- c(); chk <- c()
    for (b in seq_len(MC_DRAWS)) {
      zc <- rnorm(length(ucell)); z1 <- rnorm(length(ucell)); z2 <- rnorm(length(ucell))
      if (!b %in% targets) next
      e15 <- s15 * (sqrt(r) * zc + sqrt(1 - r) * z1)[cidx]
      e18 <- s18 * (sqrt(r) * zc + sqrt(1 - r) * z2)[cidx]
      db <- d0
      db[[a$outcome]] <- (d0[[a$p18]] + e18) - (d0[[a$p15]] + e15)
      db[[a$p15]]     <-  d0[[a$p15]] + e15
      fit <- lagsarlm(a$formula, data = db, listw = a$listw, Durbin = a$durbin, method = "eigen",
                      zero.policy = TRUE, control = list(pre_eig = eig))
      cf <- summary(fit)$Coef["ln_iri", ]
      se_e <- c(se_e, unname(cf[2]))
      chk  <- c(chk, abs(unname(cf[1]) - stored$coef[stored$draw == b]))
    }
    stopifnot(length(se_e) == N_REPLAY, all(is.finite(se_e)), all(se_e > 0), max(chk) < 1e-6)   # replay reproduces the stored 03 coefficients
    se_s <- median(se_e)
    rows[[length(rows) + 1]] <- tibble(
      construction = arm, err_corr = r, rho_within = rw,
      n_draws = nrow(stored), n_finite_se_matrix = sum(valid),
      share_p_lt_05_matrix = if (any(valid)) mean(2 * pnorm(-abs(stored$coef[valid] / stored$se[valid])) < 0.05) else NA_real_,
      n_replayed_eigen = length(se_e), se_eigen = se_s, se_eigen_min = min(se_e), se_eigen_max = max(se_e),
      share_sig_eigen = mean(abs(stored$coef / se_s) > qnorm(0.975)),
      max_replay_diff = max(chk))
    cat(sprintf("  %s r=%.1f rw=%.1f: SE_eigen %.5f [%.5f, %.5f] | sig share %.3f (Matrix-SE share %.3f on %d finite) | %.0f min elapsed\n",
                arm, r, rw, se_s, min(se_e), max(se_e), tail(rows, 1)[[1]]$share_sig_eigen,
                tail(rows, 1)[[1]]$share_p_lt_05_matrix, tail(rows, 1)[[1]]$n_finite_se_matrix,
                as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  }
}
out <- bind_rows(rows)
stopifnot(sum(out$n_draws) == nrow(draws))
write_csv(out, file.path(DIR_TAB, "generated_outcome_mc_inference.csv"))
cat("03b_mc_inference.R complete\n")
