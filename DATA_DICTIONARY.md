# Data dictionary

## Barangays

[barangay_analysis.csv.gz](data/barangay_analysis.csv.gz) covers 10,983 barangays across the study samples. `main_sample == 1` selects the 3,279 barangays in the main model. Blank fields may be unused or unavailable. National coverage requires the [original study inputs](code/pipeline/INPUTS.md).

| Field | Definition |
|---|---|
| `Bgy_Code`, `Reg_Name` | Barangay identifier (text) and region for fixed effects |
| `pov2012_c4aw`, `pov2015_c4aw`, `pov2018_c4aw` | Area-weighted poverty proportions from Asian Development Bank grids |
| `dpov_1518_c4aw` | 2018 poverty proportion minus the 2015 proportion |
| `iri_lw_2015s` | Length-weighted International Roughness Index (IRI, m/km) for 2015 secondary roads. Models use ln(IRI). |
| Other `iri_lw_*` fields | Length-weighted IRI by survey year or road class |
| `iri_sm_all`, `iri_worst_all` | Mean and maximum segment IRI across surveys |
| `ln_built_mean`, `ln_pop2015` | ln(1 + mean 2010 built-up surface) and ln(max(2015 population, 1)) |
| `queen_ids`, `rook_ids`, `knn5_ids`, `knn10_ids` | Neighbor IDs separated by a vertical bar. Only queen links cover all samples. |
| `pixel_group`, `adm3_id` | Dominant raster cell pair and municipality |

## Municipalities

[municipal_models.csv.gz](data/municipal_models.csv.gz) identifies each row by `basis` and `unit`. Identifiers retain leading zeros. `neighbors` lists queen neighbors within each basis, separated by a vertical bar.

- **ADM3** uses barangay averages and the most common region in each municipality. Of 413 units, 404 have neighbors.
- **PSA** uses official 2015 poverty (`pov15`), poverty change (`dpov_psa`), `ln_iri`, `ln_built_mean`, `ln_pop2015` and `Reg_Name`. Of 412 units, 400 have neighbors.

## Commands and outputs

`Rscript --vanilla run_models.R` runs all seven sections. A single option selects one section or checks the inputs.

| Option | Tables | Main output |
|---|---|---|
| `--check` | Sample and neighbor checks | Console |
| `--weights` | 5, 6, 14 | `robustness_weights.csv` |
| `--core` | 7–12 | `model_comparison.csv`, `sdm_impacts.csv` |
| `--poverty` | 13 | `robustness_poverty_construction.csv` |
| `--roads` | 15 | `robustness_road_exposure.csv`, `table15b.csv` |
| `--regional` | A2 | `R2_4_*.csv` |
| `--pixel` | A4, cell pairs | `pixel_model.csv` |
| `--municipal` | A4, municipalities | `municipal_models.csv` |

After a full run, `Rscript --vanilla code/check_results.R` checks key estimates. With R 4.5 or later, `--strict` also requires all 19 CSVs to match the reference exactly.
