# Data availability and figure inputs

The [Road Quality and Poverty Nexus repository](https://github.com/mewewtwo/Road-quality-and-Poverty-Nexus) provides the authors’ R scripts, [data dictionary](../../DATA_DICTIONARY.md) and [two derived datasets](../../data/). These reproduce the model results for Tables 5–15, the regional analysis in Table A2 and the spatial aggregation and municipal models in Table A4.

The repository contains the derived analytical datasets. Original source files remain subject to their respective providers’ access and redistribution terms.

## Data access and reuse

The authors release their original R code and both derived datasets, [barangay_analysis.csv.gz](../../data/barangay_analysis.csv.gz) and [municipal_models.csv.gz](../../data/municipal_models.csv.gz), under [CC BY 4.0](../../LICENSE). The third-party source files listed below remain subject to their providers’ access and redistribution terms.

- **Boundaries.** The authors assembled the 42,033-barangay study frame from Philippine Statistics Authority (PSA) and National Mapping and Resource Information Authority (NAMRIA) boundaries. Direct enquiries about official boundaries to [NAMRIA](https://www.namria.gov.ph/). The separate municipal analysis uses the 6 November 2023 PSA/NAMRIA administrative boundaries from [OCHA’s Humanitarian Data Exchange](https://data.humdata.org/dataset/cod-ab-phl). Check the vintage before substituting a newer release.
- **Road roughness.** The International Roughness Index (IRI) surveys come from the Philippine Department of Public Works and Highways (DPWH). The authors intersected road segments with barangays and calculated road-length-weighted means and alternative summaries. Eligible researchers can request the four survey layers listed below from DPWH through [Philippine eFOI](https://www.foi.gov.ph/). The [FAQ](https://www.foi.gov.ph/faqs/) specifies Filipino citizenship and proof of identification. Check the [reuse conditions](https://www.foi.gov.ph/terms-of-service/) and any terms attached to the files.
- **Gridded poverty.** The authors aggregated Asian Development Bank (ADB) poverty estimates to barangays and calculated changes between years. Request the recalibrated Philippine poverty headcount grids for 2012, 2015 and 2018 through [ADB Access to Information](https://www.adb.org/who-we-are/access-information). The [ADB methods report](https://www.adb.org/publications/mapping-poverty-satellite-imagery-philippines) describes the approach. The report and the underlying raster files are separate resources.
- **Official statistics.** The authors converted [PSA municipal poverty estimates](https://psa.gov.ph/statistics/poverty-sae/stat-tables) from percentages to proportions and calculated 2018 minus 2015. Population controls use log-transformed counts from the [2015 Census of Population](https://psa.gov.ph/content/highlights-philippine-population-2015-census-population). See the [PSA terms of use](https://psa.gov.ph/terms-of-use).
- **Built-up surface.** The authors summarized the 2010 layer of [GHS-BUILT-S R2022A](https://doi.org/10.2905/D07D81B4-7680-4D28-B896-583745C27085) by barangay. Source credit goes to Martino Pesaresi and Panagiotis Politis (2022), European Commission, Joint Research Centre, [Global Human Settlement Layer](https://human-settlement.emergency.copernicus.eu/).

DPWH and ADB decide requests under their respective policies. A request route does not guarantee access to the exact historical files or permission to redistribute them. The authors’ compiled frame, population compilation, built-up summaries and QGIS extracts are study-specific files.

### Figure 1

The national spending chart uses [Department of Budget and Management disbursement reports](https://www.dbm.gov.ph/index.php/reports/ng-disbursement-performance), [PSA national accounts for GDP](https://psa.gov.ph/statistics/national-accounts) and [Philippine Development Plan 2023–2028 infrastructure targets](https://depdev.gov.ph/wp-content/uploads/2023/01/Chapter-12-PDP-2023-2028-RM.pdf). The model scripts do not generate this chart.

## Source files for rebuilding the sample

Paths are relative to `code/pipeline/`. [00_setup.R](R/00_setup.R) lists the filenames. Shapefiles require their companion files.

| Input | Source and required files |
|---|---|
| Boundaries | The study frame at `data/raw/boundaries/barangay/barangaysallpov.shp` and the municipal layer in `data/raw/boundaries/municipality_adm3/`. |
| Roads | DPWH road segments with `ave_iri`. One line shapefile per folder under `data/raw/roads/` for `2015_secondary`, `2017_primary`, `2019_primary` and `2019_secondary`. |
| Poverty grids | ADB recalibrated Philippine headcount grids for 2012, 2015 and 2018 at `data/raw/poverty/PHI_YEAR_pov_hci_recalibrated.tif`, with the four-digit year replacing `YEAR`. |
| Municipal poverty and population | Two [PSA poverty workbooks](https://psa.gov.ph/statistics/poverty-sae/stat-tables) in `data/raw/psa/` and the 2015 Census compilation at `data/raw/population/pop2015_full.csv` with text `Bgy_Code` and numeric `pop2015`. |
| Built-up surface | Barangay summaries of the 2010 [GHS-BUILT-S R2022A](https://jeodpp.jrc.ec.europa.eu/ftp/jrc-opendata/GHSL/GHS_BUILT_S_GLOBE_R2022A/) 100 m Mollweide grid in `data/intermediate/ghsl_built_2010_barangay.rds` with `Bgy_Code`, `built_mean_2010` and `built_sum_2010`. |
| QGIS extracts | `studydata_calc/studydata_calc.shp` and `extracted_2km_buffers/extracted_barangays_2kmbuffers.shp` under `data/raw/legacy_qgis/`. The optional radius check also uses `data/intermediate/iri_radius_measures.rds`. |

## Pipeline

From `code/pipeline/`, `Rscript --vanilla run_all.R` writes to `outputs/`. This pipeline uses one million impact draws. Its intervals and p-values can differ from the manuscript run with 2,000 draws.

Additional R packages include sf, terra, ggplot2, readxl, tidyr, gt, ggspatial, gridExtra, cowplot, scales, rnaturalearth, rnaturalearthdata, knitr and ragg.

<details>
<summary>Map inputs for Figures 2–6 and A1–A3</summary>

The [Natural Earth outlines](https://www.naturalearthdata.com/about/terms-of-use/) are in the public domain.

[build_maps.R](../figures/build_maps.R) reads these files from `code/figures/inputs/` relative to the repository root.

- `figure_input_data.csv` and `raster_grid_metadata.csv` from stage 11 in `outputs/figure_data/`.
- `natural_earth_philippines_10m.gpkg` from the Philippines feature in [Natural Earth countries](https://naturalearth.s3.amazonaws.com/10m_cultural/ne_10m_admin_0_countries.zip).
- `natural_earth_phl_regions_10m.gpkg` from [Natural Earth states and provinces](https://naturalearth.s3.amazonaws.com/10m_cultural/ne_10m_admin_1_states_provinces.zip), filtered to `adm0_a3 = PHL` (118 features) and dissolved by `region_cod` (17 regions). Both layers use WGS 84.

From the repository root, `Rscript --vanilla code/figures/build_maps.R` renders the maps with ragg and Arial. The `--preview` option uses Cairo. Figure 3 shows coverage without survey lines. Thiessen cells illustrate locations. Estimation uses the original polygons.

</details>
