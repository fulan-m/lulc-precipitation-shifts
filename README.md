<div align='center'>

# Structural Equation Modeling of Land Use / Land Cover Effects on Precipitation

</div>

<div align='justify'>

R scripts for the Structural Equation Models (SEM) used in the paper **"Rapid Land-Cover Change Influences Regional Precipitation Shifts in Three Western São Paulo Regions, Brazil"** on land use and land cover (LULC) change and precipitation trends in the administrative regions of Araçatuba, Presidente Prudente and São José do Rio Preto, São Paulo, Brazil.

Two scripts implement SEM (`lavaan`) testing how macro and fine land-use classes trends (Sen's slope) relate to precipitation trends (Sen's slope) across 15, 20, 25, and 30 km buffers at the annual scale, as well as a complementary seasonal script, across four climatic periods.

## Contents

- [Files](#files)
- [Requirements](#requirements)
- [Input data](#input-data)
- [Annual script](#annual-script)
- [Seasonal script](#seasonal-script)
- [Outputs](#outputs)
- [Running the scripts](#running-the-scripts)
- [Methodological notes](#methodological-notes)
- [Citation](#citation)
- [License](#license)

## Files

| File | Description |
|---|---|
| `StructuralEquationModel.R` | Annual SEM (1985–2022). MACRO and FINE models. Runs the four buffers. |
| `StructuralEquationModel-Seasonal.R` | Seasonal SEM. Same architecture, with the response computed for four periods (dry, wet, wet-to-dry, dry-to-wet). Runs the four buffers. |

## Requirements

R ≥ 4.2 and the following packages:

```r
install.packages(c(
  "sf", "dplyr", "tidyr", "ggplot2",
  "lavaan", "openxlsx", "modifiedmk",
  "spdep", "car", "jsonlite", "trend"
))
```

## Input data

Set `base_dir` at the top of each script. Expected structure:

```
data/
├── daee-stations/
│   ├── daee-stations.shp
│   └── daee-stations.json
├── SPAguasCHIRPSCorrectedWithBias/   # monthly series *_CHIRPSMonthly.csv
├── mapbiomas-station-buffer-lulc/
│   ├── DAEE_MAPBIOMAS_USOS_15KM.csv
│   ├── DAEE_MAPBIOMAS_USOS_20KM.csv
│   ├── DAEE_MAPBIOMAS_USOS_25KM.csv
│   └── DAEE_MAPBIOMAS_USOS_30KM.csv
└── stability-metrics/
    ├── stability_15km.csv
    ├── stability_20km.csv
    ├── stability_25km.csv
    └── stability_30km.csv
```

- Land-use CSVs (`;`): columns `st_numerat`, `record_year`, `class`, `area`.
- Stability CSVs: columns `st_code`, `macro_class`, `mean_changes`.

## Annual script

`StructuralEquationModel.R` runs, per buffer (15, 20, 25, 30 km):

1. Data preparation: aggregates monthly precipitation to annual; translates MapBiomas codes; groups fine classes into six impact macroclasses (Natural, Temporary Crops, Perennial Crops, Pasture, Non Vegetated Areas, Water); computes Sen's slope (`modifiedmk::mkttest`) per land use and for rainfall; generates automatic abbreviations (`ff_slp`, `w_slp`, `nvai_slp`, etc.); merges stability metrics.
2. MACRO model: `slope_rain ~ ni + nvai + pi + pci + tci + wi`, with covariances among predictors.
3. FINE model: `slope_rain ~ ff + w + nvai + pi + pci + sc + s + otc + wi`.
4. Diagnostics: fit indices; R² and adjusted R²; VIF; Moran's I of residuals (k = 5) and sensitivity to k (4, 5, 6, 8); `mkttest` vs `trend::sens.slope` comparison; slope uncertainty.
5. Stability × trend correlations: three families (`mc_*`, `cv_*`, `det_*`) against every `_slp`; Pearson, Spearman, and R² in a single workbook.
6. Post-processing (after all buffers): FDR and Bonferroni corrections on structural paths; pairwise Wald tests across buffers; physical overlap between neighbouring buffers.

## Seasonal script

`StructuralEquationModel-Seasonal.R` follows the same logic with four seasonal responses:

| Period | Months | Hydrological year |
|---|---|---|
| `dry` | Apr–Sep | same year |
| `wet` | Oct–Mar | previous calendar year (cut in March) |
| `wet_to_dry` | Mar–May | same year |
| `dry_to_wet` | Aug–Oct | same year |

Differences from the annual script:

- Response is `slope_rain_<period>` (e.g., `slope_rain_dry`).
- Multiple-testing corrections per family (BH, BY, Bonferroni) within each period and aggregated across the four periods.
- `compare_significance()` and `compare_significance_aggregated()` produce "raw → corrected" tables (gained/lost significance).
- Explicit minimum-n guards before SEM fitting; `tryCatch` only in the FINE fit.

## Outputs

Annual script — per buffer (`results/StructuralEquationModel/Buffer_XXkm/`):

```
01_Prepared_Data/       wide base, abbreviations
02_Macro_Model/         coefficients, covariances, fit, VIF, Moran (k-sens)
03_Fine_Model/          same, FINE model
04_Slope_Sensitivity/   mkttest vs trend, uncertainty, summary
05_Correlations/        stability × _slp
06_General_Summary/     ARCHITECTURES_*.txt, GENERAL_SUMMARY_*.txt
```

Global outputs:

- `SEM_results_all_buffers.rds` — consolidated object (buffers + post-processing).
- `Test_family_MACRO_corrected.xlsx`
- `Test_family_FINE_corrected.xlsx`
- `Wald_MACRO_all_classes.xlsx`
- `Wald_FINE_all_classes.xlsx`
- `Buffer_overlap_neighbours.xlsx`

Seasonal script — per buffer (`results/StructuralEquationModel-Seasonal/Buffer_XXkm/`):

```
00_General/             all-periods summary, T1_Macro_24, T2_Fine_36
dry/  wet/  wet_to_dry/  dry_to_wet/
    01_Prepared_Data/
    02_Macro_Model/     includes Coef_Macro_raw_pvalue and p_raw_vs_corrected
    03_Fine_Model/      same + paths_*.rds
    06_General_Summary/
```

Global outputs:

- `SEM_seasonal_results_all_buffers.rds` — consolidated object (buffers × periods + post-processing).
- `Test_family_MACRO_corrected.xlsx` — sheets `Aggregated`, `By_period`, `By_buffer`.
- `Test_family_FINE_corrected.xlsx` — same.
- `Wald_MACRO_all_classes.xlsx` — sheets `Between_buffers_within_period`, `Between_periods_within_buffer`.
- `Wald_FINE_all_classes.xlsx` — same.
- `Buffer_overlap_neighbours.xlsx`.

Summary of the main results produced:

| Category | File | Content |
|---|---|---|
| Architecture | `ARCHITECTURES_*.txt` | MACRO/FINE formulas actually used |
| Coefficients | `02_Coef_Macro*.xlsx`, `03_Coef_Fine*.xlsx` | Standardized estimates, SE, z, p |
| Fit | `02_Fit_Indices_*.xlsx`, `03_Fit_Indices_*.xlsx` | CFI, TLI, RMSEA, SRMR, AIC, BIC, χ² |
| R² | `02_Summary_Macro_vs_Fine*.xlsx` | R² and adjusted R² |
| Multicollinearity | `02_VIF_*.xlsx`, `03_VIF_*.xlsx` | VIF per predictor |
| Spatial autocorrelation | `*_Moran_sensitivity_k_*.xlsx` | Moran's I for k ∈ {4, 5, 6, 8} |
| Slope sensitivity | `04_mkttest_vs_sens_slope_*.xlsx` | `mkttest` vs `trend::sens.slope` |
| Slope uncertainty | `04_Macroclass_slp_uncertainty_*.xlsx` | SE, 95% CI, p, n |
| Correlations | `05_Stability_vs_slope_*.xlsx` | Pearson, Spearman, R² |
| Multiple-testing | `Test_family_*_corrected.xlsx` | Raw p, FDR-BH, FDR-BY, Bonferroni |
| Wald tests | `Wald_*_all_classes.xlsx` | Pairwise comparison across buffers/periods |
| Buffer overlap | `Buffer_overlap_neighbours.xlsx` | Shared area between neighbouring buffers |
| General summary | `GENERAL_SUMMARY_*.txt`, `SUMMARY_*.txt` | R², R²adj, Moran's I, count of significant paths |

## Running the scripts

1. Set `base_dir` at the top of the script.
2. Check the input CSVs against the [Input data](#input-data) section.
3. Run:

```r
source("StructuralEquationModel.R")
# or
source("StructuralEquationModel-Seasonal.R")
```

Both scripts run the four buffers automatically. The seasonal script also runs the four periods per buffer and is substantially slower (≥ 16 GB RAM recommended).

## Methodological notes

- Manual standardization (`standardize_columns`) instead of `std.lv = TRUE`, keeping coefficients comparable across buffers and periods.
- Covariances among predictors always included (`~~`).
- `filter_na = FALSE` by default (missing days treated as zero in the monthly sum).
- "Water" class excluded from stability metrics.
- `mkttest` as the primary Sen's slope estimator; `trend::sens.slope` used only as a cross-check.
- Moran's I computed via `lm()` on the same SEM variables, with sensitivity to `k` always reported. Not entered into the model.
- PCNM/MEM and variance partitioning deliberately excluded.
- Multiple-testing corrections applied only to structural paths (`lhs == "slope_rain"`), not to covariances.

## Citation

If you use these scripts, cite the article and the repository DOI:

```bibtex
@software{lulc_precipitation_shifts_sem,
  title  = {Structural Equation Models for LULC–precipitation shifts},
  author = {<Authors>},
  year   = {2025},
  doi    = {<DOI>},
  url    = {<Repository URL>}
}
```

## License

To be defined. Suggestion: MIT for code and CC-BY-4.0 for data.

</div>