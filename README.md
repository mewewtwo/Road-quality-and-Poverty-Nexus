# Do Better Roads Reduce Poverty: Evidence from a Developing Country Context

This repository provides R code and [two prepared datasets](data/) for Tables 5–15 and the regional and spatial-unit analyses in Tables A2 and A4.

Across 3,279 Philippine barangays, the main spatial Durbin model found no statistically significant direct association between 2015 secondary-road roughness and the 2015–2018 change in poverty incidence (average direct impact of ln(IRI) = 0.0042, 95% interval −0.0041 to 0.0120, p = 0.317).

## Running the models

[`run_models.R`](run_models.R) runs the manuscript analysis with 2,000 impact draws and seed 42. The reference run used [R](https://cran.r-project.org/) 4.5.0. Simulated intervals and p-values can vary with package versions and numerical libraries.

The full analysis took about 2 hours and 14 minutes in RStudio on Windows with R 4.6.0. Runtime varies by system.

Extract the [repository ZIP](https://github.com/mewewtwo/Road-quality-and-Poverty-Nexus/archive/refs/heads/main.zip) and use its top-level folder as the working directory. The scripts read the compressed CSVs directly.

### Required R packages

```r
install.packages(c("dplyr", "readr", "tibble", "spdep", "spatialreg", "Matrix", "lmtest", "sandwich"))
```

### RStudio (fresh session)

```r
source("run_models.R")
source("code/check_results.R")
```

### Command line

```sh
Rscript --vanilla run_models.R
Rscript --vanilla code/check_results.R
```

For Tables 7–12 alone, `Rscript --vanilla run_models.R --core` fits the main models. The results check requires the full run.

## Results

| Folder | Contents |
|---|---|
| `output/tables/` | 15 CSVs, including `sdm_impacts.csv` for the main estimates and `model_comparison.csv` for model comparisons |
| `output/publication/` | `table15b.csv` for eight direct impacts and three `R2_4_*.csv` files for Table A2 |

The [data dictionary](DATA_DICTIONARY.md) defines the variables and lists [commands and outputs by table](DATA_DICTIONARY.md#commands-and-outputs). National summaries, selection diagnostics, full raster validation, measurement-error simulations and maps require [additional inputs](code/pipeline/INPUTS.md).

## Citation and reuse

The authors’ original R code and both derived datasets, [barangay_analysis.csv.gz](data/barangay_analysis.csv.gz) and [municipal_models.csv.gz](data/municipal_models.csv.gz), are licensed under [Creative Commons Attribution 4.0 International (CC BY 4.0)](LICENSE).

When reusing the [code or data](CITATION.cff), credit the authors, link to the [license](https://creativecommons.org/licenses/by/4.0/) and indicate any changes. See the [source guide](code/pipeline/INPUTS.md#data-access-and-reuse) for provider credits and terms for the original files.
