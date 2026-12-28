# Run Rscript run_all.R from code/pipeline/ with the full study inputs in data/.
t_all <- Sys.time(); stage_times <- list()
run_stage <- function(f) {
  cat(sprintf("\n==== %s  (%s) ====\n", f, format(Sys.time(), "%Y-%m-%d %H:%M:%S")))
  t0 <- Sys.time(); source(f, echo = FALSE)
  stage_times[[f]] <<- round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1)
  cat(sprintf("---- %s done in %.1f min\n", f, stage_times[[f]]))
}

run_stage("R/00_setup.R")
run_stage("R/01_data_construction.R")
run_stage("R/02_main_analysis.R")
run_stage("R/03_robustness.R")
run_stage("R/03b_mc_inference.R")
run_stage("R/05_section3_tables.R")
run_stage("R/06_sdm_fitted_residuals.R")
run_stage("R/07_appendix_extensions.R")
run_stage("R/08_appendix_figures.R")
run_stage("R/09_appendix_tables.R")
run_stage("R/10_pd_basemap_figures.R")
run_stage("R/11_figure_data_export.R")

writeLines(capture.output(sessionInfo()), "outputs/diagnostics/session_info.txt")
manifest <- data.frame(stage = names(stage_times), minutes = unlist(stage_times),
                       finished = format(Sys.time()), R = R.version.string)
write.csv(manifest, "outputs/diagnostics/run_manifest.csv", row.names = FALSE)
# Validate the files produced by stages 02, 03 and 06.
read_result <- function(f) read.csv(file.path("outputs", "tables", paste0(f, ".csv")))
models <- read_result("model_comparison")
roads <- read_result("robustness_road_exposure")
lr <- read_result("model_restriction_tests")
mapped <- read.csv("outputs/diagnostics/sdm_fitted_residuals.csv", colClasses = c(Bgy_Code = "character"))
ids <- read.csv("outputs/diagnostics/analytical_sample_ids.csv", colClasses = "character")
stopifnot(nrow(models) == 5L, all(models$N == 3279L),
          identical(lr$comparison, "SDM vs SAR"), nrow(roads) == 8L,
          all(roads$inference_quantity == "LeSage-Pace direct impact"),
          nrow(mapped) == 3279L, identical(ids$Bgy_Code, mapped$Bgy_Code))
cat(sprintf("\nPipeline complete in %.1f min. See outputs/ for results.\n",
            as.numeric(difftime(Sys.time(), t_all, units = "mins"))))
