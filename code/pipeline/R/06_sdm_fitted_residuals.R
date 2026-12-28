# Save SDM fitted values and residuals in outputs/diagnostics/ for stages 08, 10 and 11.
source("R/00_setup.R")
# Rebuild the stage 02 fit if the analytical sample is absent.
if (!exists("dat") || !exists("sdm") || !inherits(dat, "sf") || nrow(dat) != 3279L) {
  message("Loading analytical dataset...")
  bgy <- st_read(file.path(DIR_PROC, "barangay_analysis.gpkg"), quiet = TRUE)
  s1 <- bgy |>
    filter(!is.na(.data[[IRI_PRIMARY]]), .data[[IRI_PRIMARY]] > 0)
  dat <- s1[complete.cases(st_drop_geometry(s1)[, c(OUTCOME, CONTROLS)]), ]
  dat$ln_iri <- log(dat[[IRI_PRIMARY]])
  dat$Reg_Name <- droplevels(factor(dat$Reg_Name))
  nb <- poly2nb(dat, queen = TRUE)
  isolates <- card(nb) == 0
  if (any(isolates)) {
    nb <- subset(nb, !isolates)
    dat <- dat[!isolates, ]
  }
  lw <- nb2listw(nb, style = "W")
  df <- st_drop_geometry(dat)
  sdm <- lagsarlm(
    FORMULA_MAIN,
    data = df,
    listw = lw,
    Durbin = DURBIN_SET,
    method = "eigen",
    zero.policy = TRUE
  )
}

message("Creating SDM residual and fitted maps")

# Fitted values and residuals follow the post-isolate sample order.
stopifnot(nrow(dat) == 3279L, !anyDuplicated(dat$Bgy_Code),
          isTRUE(all.equal(as.numeric(sdm$y), as.numeric(dat[[OUTCOME]]))))
id_file <- file.path(DIR_DIAG, "analytical_sample_ids.csv")
if (file.exists(id_file)) {
  ids <- read_csv(id_file, col_types = cols(Bgy_Code = col_character()))$Bgy_Code
  stopifnot(identical(as.character(dat$Bgy_Code), ids))
}
sdm_diag <- dat |>
  mutate(fitted_sdm = as.numeric(fitted(sdm)), residual_sdm = as.numeric(residuals(sdm)),
         observed_change = .data[[OUTCOME]])
stopifnot(all(is.finite(sdm_diag$fitted_sdm)), all(is.finite(sdm_diag$residual_sdm)),
          max(abs(sdm_diag$fitted_sdm + sdm_diag$residual_sdm - sdm_diag$observed_change)) < 1e-9)
write_csv(st_drop_geometry(sdm_diag), file.path(DIR_DIAG, "sdm_fitted_residuals.csv"))

p_resid <- ggplot(sdm_diag) +
  geom_sf(aes(fill = residual_sdm), linewidth = 0) +
  scale_fill_viridis_c(option = "C") +
  labs(title = "SDM residuals", fill = "Residual") +
  theme_minimal()
ggsave(
  file.path(DIR_FIG, "figure_sdm_residual_map.png"),
  p_resid,
  width = 8,
  height = 8,
  dpi = 300
)

p_fit <- ggplot(sdm_diag) +
  geom_sf(aes(fill = fitted_sdm), linewidth = 0) +
  scale_fill_viridis_c(option = "C") +
  labs(title = "SDM fitted poverty change", fill = "Predicted change") +
  theme_minimal()
ggsave(
  file.path(DIR_FIG, "figure_sdm_fitted_map.png"),
  p_fit,
  width = 8,
  height = 8,
  dpi = 300
)

cat("06_sdm_fitted_residuals.R complete\n")
