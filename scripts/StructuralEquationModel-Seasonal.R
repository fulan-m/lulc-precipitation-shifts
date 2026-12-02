# ================================================================
# SEM — MACRO + FINE MODELS — SEASONAL VERSION
# (multiple-testing corrections: per family and aggregated by model)
# Runs the 4 seasonal periods for a single buffer; the same file is
# meant to be sourced once per buffer (15, 20, 25, 30 km).
# ================================================================

library(sf); library(dplyr); library(tidyr); library(ggplot2)
library(lavaan); library(openxlsx); library(modifiedmk)
library(spdep); library(car); library(jsonlite)
suppressPackageStartupMessages(library(trend))

# ---------------- Paths ----------------
base_dir      <- "C:/Users/Mateus/OneDrive/Projetos/002_AraPresSao/lulc-precipitation-shifts"
stations_shp  <- file.path(base_dir, "data/daee-stations/daee-stations.shp")
stations_json <- file.path(base_dir, "data/daee-stations/daee-stations.json")
monthly_dir   <- file.path(base_dir, "data/SPAguasCHIRPSCorrectedWithBias")

buffer_config <- list(
  "15km" = list(landuse   = file.path(base_dir, "data/mapbiomas-station-buffer-lulc/DAEE_MAPBIOMAS_USOS_15KM.csv"),
                stability = file.path(base_dir, "data/stability-metrics/stability_15km.csv")),
  "20km" = list(landuse   = file.path(base_dir, "data/mapbiomas-station-buffer-lulc/DAEE_MAPBIOMAS_USOS_20KM.csv"),
                stability = file.path(base_dir, "data/stability-metrics/stability_20km.csv")),
  "25km" = list(landuse   = file.path(base_dir, "data/mapbiomas-station-buffer-lulc/DAEE_MAPBIOMAS_USOS_25KM.csv"),
                stability = file.path(base_dir, "data/stability-metrics/stability_25km.csv")),
  "30km" = list(landuse   = file.path(base_dir, "data/mapbiomas-station-buffer-lulc/DAEE_MAPBIOMAS_USOS_30KM.csv"),
                stability = file.path(base_dir, "data/stability-metrics/stability_30km.csv"))
)

year_start <- 1985
year_end   <- 2022
filter_na  <- FALSE
sep_landuse <- ';'

results_root <- file.path(base_dir, "results/StructuralEquationModel-Seasonal")

# ---------------- Seasonal period dictionary ----------------
seasonal_periods <- list(
  dry = list(
    label      = "Dry season (Apr-Sep)",
    months     = c(4, 5, 6, 7, 8, 9),
    cross_year = FALSE,
    cut_month  = NA_integer_
  ),
  wet = list(
    label      = "Wet season (Oct-Mar)",
    months     = c(10, 11, 12, 1, 2, 3),
    cross_year = TRUE,
    cut_month  = 3L
  ),
  wet_to_dry = list(
    label      = "Wet-to-dry transition (Mar-May)",
    months     = c(3, 4, 5),
    cross_year = FALSE,
    cut_month  = NA_integer_
  ),
  dry_to_wet = list(
    label      = "Dry-to-wet transition (Aug-Oct)",
    months     = c(8, 9, 10),
    cross_year = FALSE,
    cut_month  = NA_integer_
  )
)

# ---------------- Manual model specifications ----------------
model_macro_manual <- '
slope_rain ~ ni_slp + nvai_slp + pi_slp + pci_slp + tci_slp + wi_slp
ni_slp ~~ nvai_slp + pi_slp + pci_slp + tci_slp + wi_slp
nvai_slp ~~ pi_slp + pci_slp + tci_slp + wi_slp
pi_slp ~~ pci_slp + tci_slp + wi_slp
pci_slp ~~ tci_slp + wi_slp
tci_slp ~~ wi_slp
'

model_fine_manual <- '
slope_rain ~ ff_slp + w_slp + nvai_slp + pi_slp + pci_slp + sc_slp + s_slp + otc_slp + wi_slp
ff_slp ~~ w_slp + nvai_slp + pi_slp + pci_slp + sc_slp + s_slp + otc_slp + wi_slp
w_slp ~~ nvai_slp + pi_slp + pci_slp + sc_slp + s_slp + otc_slp + wi_slp
nvai_slp ~~ pi_slp + pci_slp + sc_slp + s_slp + otc_slp + wi_slp
pi_slp ~~ pci_slp + sc_slp + s_slp + otc_slp + wi_slp
pci_slp ~~ sc_slp + s_slp + otc_slp + wi_slp
sc_slp ~~ s_slp + otc_slp + wi_slp
s_slp ~~ otc_slp + wi_slp
otc_slp ~~ wi_slp
'

# ================================================================
# Helper functions
# ================================================================
normalize_manual <- function(x) if (length(x) == 1 && is.na(x)) NULL else x

covariance_lines <- function(vars) {
  if (length(vars) < 2) return(character(0))
  vapply(seq_len(length(vars) - 1), function(i) {
    paste0(vars[i], " ~~ ", paste(vars[(i + 1):length(vars)], collapse = " + "))
  }, character(1))
}

build_sem_formula <- function(response, predictors, cov_lines = character(0)) {
  paste(c(paste0(response, " ~ ", paste(predictors, collapse = " + ")), cov_lines),
        collapse = "\n")
}

resolve_architecture <- function(name, manual, auto_builder) {
  manual <- normalize_manual(manual)
  if (is.null(manual)) { formula <- auto_builder(); origin <- "auto" }
  else                 { formula <- manual;         origin <- "manual" }
  response_line <- strsplit(formula, "\n")[[1]][1]
  cat(sprintf("\n[MODEL %s] architecture: %s\n  %s\n", name, toupper(origin), response_line))
  list(formula = formula, origin = origin, response_line = response_line)
}

count_response_predictors <- function(fit, response = "slope_rain") {
  pe <- parameterEstimates(fit)
  length(unique(pe$rhs[pe$op == "~" & pe$lhs == response]))
}

extract_paths_raw <- function(fit) {
  parameterEstimates(fit, standardized = TRUE) %>%
    dplyr::filter(op == "~") %>%
    dplyr::select(lhs, rhs, est, se, z, pvalue, std.all) %>%
    dplyr::mutate(stars = symnum(pvalue, corr = FALSE, na = FALSE,
                                 cutpoints = c(0, 0.001, 0.01, 0.05, 1),
                                 symbols = c("***", "**", "*", " ")))
}

# Structural paths with per-family p-value corrections
# (family = structural paths of the model x period)
extract_paths_corrected <- function(fit, response = "slope_rain") {
  pe <- parameterEstimates(fit, standardized = TRUE)
  fam <- which(pe$op == "~" & pe$lhs == response)

  pe$p_fdr_bh <- NA_real_
  pe$p_fdr_by <- NA_real_
  pe$p_bonf   <- NA_real_

  if (length(fam) > 0) {
    p_fam <- pe$pvalue[fam]
    pe$p_fdr_bh[fam] <- p.adjust(p_fam, method = "BH")
    pe$p_fdr_by[fam] <- p.adjust(p_fam, method = "BY")
    pe$p_bonf[fam]   <- p.adjust(p_fam, method = "bonferroni")
  }

  pe %>%
    dplyr::filter(op == "~") %>%
    dplyr::select(lhs, rhs, est, se, z, pvalue,
                  p_fdr_bh, p_fdr_by, p_bonf, std.all) %>%
    dplyr::mutate(
      stars        = symnum(pvalue,   corr = FALSE, na = FALSE,
                            cutpoints = c(0, .001, .01, .05, 1),
                            symbols   = c("***", "**", "*", " ")),
      stars_fdr_bh = symnum(p_fdr_bh, corr = FALSE, na = FALSE,
                            cutpoints = c(0, .001, .01, .05, 1),
                            symbols   = c("***", "**", "*", " ")),
      stars_fdr_by = symnum(p_fdr_by, corr = FALSE, na = FALSE,
                            cutpoints = c(0, .001, .01, .05, 1),
                            symbols   = c("***", "**", "*", " ")),
      stars_bonf   = symnum(p_bonf,   corr = FALSE, na = FALSE,
                            cutpoints = c(0, .001, .01, .05, 1),
                            symbols   = c("***", "**", "*", " "))
    )
}

# Per-family comparison: which paths change significance?
compare_significance <- function(paths_df, model_label) {
  if (is.null(paths_df) || nrow(paths_df) == 0) return(NULL)
  if (!all(c("pvalue","p_fdr_bh","p_fdr_by","p_bonf") %in% colnames(paths_df)))
    return(NULL)

  sig <- function(p) !is.na(p) & p < 0.05
  df <- paths_df %>%
    dplyr::transmute(
      model  = model_label, lhs, rhs,
      p_raw = pvalue, p_fdr_bh, p_fdr_by, p_bonf,
      sig_raw   = sig(pvalue),
      sig_fdr_bh = sig(p_fdr_bh),
      sig_fdr_by = sig(p_fdr_by),
      sig_bonf   = sig(p_bonf))

  changed <- df %>%
    dplyr::filter(sig_raw != sig_fdr_bh | sig_raw != sig_fdr_by | sig_raw != sig_bonf)
  if (nrow(changed) == 0) return(NULL)

  changed %>%
    dplyr::mutate(
      change_FDR_BH = ifelse(sig_raw & !sig_fdr_bh, "lost",
                      ifelse(!sig_raw & sig_fdr_bh, "gained", "")),
      change_FDR_BY = ifelse(sig_raw & !sig_fdr_by, "lost",
                      ifelse(!sig_raw & sig_fdr_by, "gained", "")),
      change_bonf   = ifelse(sig_raw & !sig_bonf,   "lost",
                      ifelse(!sig_raw & sig_bonf,   "gained", "")))
}

# Aggregated family: concatenate p-values across periods of one model
compare_significance_aggregated <- function(path_list, model_label, period_labels) {
  if (is.null(path_list) || length(path_list) == 0) return(NULL)
  ok <- vapply(path_list, function(df) !is.null(df) && nrow(df) > 0, logical(1))
  path_list <- path_list[ok]; period_labels <- period_labels[ok]
  if (length(path_list) == 0) return(NULL)

  stacked <- dplyr::bind_rows(lapply(seq_along(path_list), function(i) {
    path_list[[i]] %>%
      dplyr::transmute(period = period_labels[i], lhs, rhs, p_raw = pvalue)
  }))

  p_all <- stacked$p_raw
  stacked$p_fdr_bh_agg <- p.adjust(p_all, method = "BH")
  stacked$p_fdr_by_agg <- p.adjust(p_all, method = "BY")
  stacked$p_bonf_agg   <- p.adjust(p_all, method = "bonferroni")

  sig <- function(p) !is.na(p) & p < 0.05
  stacked %>%
    dplyr::mutate(
      model            = model_label,
      n_tests_family   = length(p_all),
      sig_raw          = sig(p_raw),
      sig_fdr_bh_agg   = sig(p_fdr_bh_agg),
      sig_fdr_by_agg   = sig(p_fdr_by_agg),
      sig_bonf_agg     = sig(p_bonf_agg),
      change_FDR_BH_agg = ifelse(sig_raw & !sig_fdr_bh_agg, "lost",
                          ifelse(!sig_raw & sig_fdr_bh_agg, "gained", "")),
      change_FDR_BY_agg = ifelse(sig_raw & !sig_fdr_by_agg, "lost",
                          ifelse(!sig_raw & sig_fdr_by_agg, "gained", "")),
      change_bonf_agg   = ifelse(sig_raw & !sig_bonf_agg,   "lost",
                          ifelse(!sig_raw & sig_bonf_agg,   "gained", ""))) %>%
    dplyr::select(model, period, lhs, rhs, p_raw,
                  p_fdr_bh_agg, p_fdr_by_agg, p_bonf_agg,
                  n_tests_family, sig_raw,
                  sig_fdr_bh_agg, sig_fdr_by_agg, sig_bonf_agg,
                  change_FDR_BH_agg, change_FDR_BY_agg, change_bonf_agg)
}

extract_covariances_std <- function(fit) {
  parameterEstimates(fit, standardized = TRUE) %>%
    dplyr::filter(op == "~~", lhs != rhs) %>%
    dplyr::select(lhs, rhs, est, se, z, pvalue, std.all) %>%
    dplyr::mutate(stars = symnum(pvalue, corr = FALSE, na = FALSE,
                                 cutpoints = c(0, 0.001, 0.01, 0.05, 1),
                                 symbols = c("***", "**", "*", " ")))
}

extract_fit_indices <- function(fit, label) {
  fm <- fitMeasures(fit, c("chisq","df","pvalue","cfi","tli",
                           "rmsea","srmr","aic","bic","npar"))
  data.frame(model = label, chisq = fm[["chisq"]], df = fm[["df"]],
             pvalue = fm[["pvalue"]], cfi = fm[["cfi"]], tli = fm[["tli"]],
             rmsea = fm[["rmsea"]], srmr = fm[["srmr"]],
             aic = fm[["aic"]], bic = fm[["bic"]], npar = fm[["npar"]],
             note = ifelse(fm[["df"]] == 0,
                           "Saturated model (df=0): CFI/TLI=1, RMSEA=0 by construction",""))
}

extract_r2 <- function(fit, label) {
  r2 <- inspect(fit, "r2")
  data.frame(model = label, variable = names(r2), r2 = as.numeric(r2))
}

adjusted_r2 <- function(r2, n, p) 1 - (1 - r2) * (n - 1) / (n - p - 1)

standardize_columns <- function(df, cols) {
  cols  <- intersect(cols, colnames(df))
  attrs <- lapply(cols, function(v) {
    m <- mean(df[[v]], na.rm = TRUE); s <- sd(df[[v]], na.rm = TRUE)
    if (!is.finite(s) || s == 0) s <- 1
    list(var = v, mean = m, sd = s)
  })
  names(attrs) <- cols
  for (v in cols) df[[v]] <- (df[[v]] - attrs[[v]]$mean) / attrs[[v]]$sd
  attr(df, "standardization") <- attrs
  df
}

vif_from_lm <- function(data, predictors, response = "slope_rain", label) {
  m <- lm(reformulate(predictors, response = response), data = data)
  v <- car::vif(m)
  data.frame(variable = names(v), VIF = as.numeric(v), model = label)
}

moran_sensitivity_k <- function(residuals, coords, ks = c(4,5,6,8), label) {
  do.call(rbind, lapply(ks, function(k) {
    lw <- nb2listw(knn2nb(knearneigh(coords, k = k)), style = "W")
    mt <- moran.test(residuals, lw)
    data.frame(model = label, k = k,
               moran_I = unname(mt$estimate["Moran I statistic"]),
               expect  = unname(mt$estimate["Expectation"]),
               variance= unname(mt$estimate["Variance"]),
               p_value = mt$p.value)
  }))
}

read_stability <- function(csv_path) {
  read.csv(csv_path) %>%
    dplyr::filter(macro_class != "Water") %>%
    dplyr::select(st_code, macro_class, mean_changes) %>%
    tidyr::pivot_wider(id_cols = st_code, names_from = macro_class,
                       values_from = mean_changes, names_prefix = "mc_") %>%
    { colnames(.) <- gsub(" ", "_", colnames(.)); . }
}

# ---------------- Monthly precipitation tables ----------------
build_monthly_precip_table <- function(monthly_dir, year_start, year_end,
                                       filter_na, station_json) {
  files <- list.files(monthly_dir, pattern = "_CHIRPSMonthly\\.csv$",
                      full.names = TRUE, recursive = TRUE)
  names <- sub("_CHIRPSMonthly\\.csv$", "", basename(files))
  stations <- sort(unique(as.character(jsonlite::fromJSON(station_json)$station_list)))

  find_file <- function(code) {
    i <- which(names == code)
    if (length(i)) files[i[1]] else NA_character_
  }

  process_station <- function(code) {
    path <- find_file(code)
    if (is.na(path)) return(NULL)
    m <- read.csv(path)
    m <- m %>% mutate(
      date  = suppressWarnings(as.Date(DATE)),
      year  = as.integer(format(date, "%Y")),
      month = as.integer(format(date, "%m")),
      rain  = suppressWarnings(as.numeric(PRECIPITATION)),
      miss  = ifelse(is.na(NA), 0L, as.integer(NA))
    )
    if (filter_na) m <- m %>% mutate(rain = ifelse(miss > 0, NA_real_, rain))

    m %>%
      filter(year >= year_start, year <= year_end) %>%
      group_by(YEAR = year) %>%
      summarise(VALUES = sum(rain, na.rm = TRUE),
                MISSING_DAYS = sum(miss, na.rm = TRUE),
                .groups = "drop") %>%
      mutate(ST_CODE = code, .before = 1)
  }

  bind_rows(lapply(stations, process_station))
}

# Seasonal precipitation table for one period
build_seasonal_precip_table <- function(monthly_dir, year_start, year_end,
                                        period, filter_na, station_json) {
  files <- list.files(monthly_dir, pattern = "_CHIRPSMonthly\\.csv$",
                      full.names = TRUE, recursive = TRUE)
  names <- sub("_CHIRPSMonthly\\.csv$", "", basename(files))
  stations <- sort(unique(as.character(jsonlite::fromJSON(station_json)$station_list)))
  stations <- stations[stations %in% names]

  months      <- period$months
  cross_year  <- isTRUE(period$cross_year)
  cut_month   <- period$cut_month
  n_expected  <- length(months)

  find_file <- function(code) {
    i <- which(names == code)
    if (length(i)) files[i[1]] else NA_character_
  }

  process_station <- function(code) {
    path <- find_file(code)
    if (is.na(path)) return(NULL)
    m <- read.csv(path)
    m <- m %>% mutate(
      date  = suppressWarnings(as.Date(DATE)),
      year  = as.integer(format(date, "%Y")),
      month = as.integer(format(date, "%m")),
      rain  = suppressWarnings(as.numeric(PRECIPITATION)),
      miss  = ifelse(is.na(NA), 0L, as.integer(NA))
    )
    if (filter_na) m <- m %>% mutate(rain = ifelse(miss > 0, NA_real_, rain))
    m <- m %>% filter(month %in% months)

    if (!cross_year) {
      m %>%
        filter(year >= year_start, year <= year_end) %>%
        group_by(SEASON_YEAR = year) %>%
        summarise(VALUES         = sum(rain, na.rm = TRUE),
                  MISSING_MONTHS = sum(miss, na.rm = TRUE),
                  N_MONTHS_OBS   = dplyr::n_distinct(month[!is.na(rain)]),
                  .groups = "drop") %>%
        mutate(ST_CODE = code, N_MONTHS_EXPECTED = n_expected, .before = 1)
    } else {
      m %>%
        mutate(SEASON_YEAR = if_else(month <= cut_month, year - 1L, year)) %>%
        filter(SEASON_YEAR >= year_start, SEASON_YEAR <= (year_end - 1L)) %>%
        group_by(SEASON_YEAR) %>%
        summarise(VALUES         = sum(rain, na.rm = TRUE),
                  MISSING_MONTHS = sum(miss, na.rm = TRUE),
                  N_MONTHS_OBS   = dplyr::n_distinct(month[!is.na(rain)]),
                  .groups = "drop") %>%
        mutate(ST_CODE = code, N_MONTHS_EXPECTED = n_expected, .before = 1)
    }
  }

  bind_rows(lapply(stations, process_station))
}

# ---------------- Main pipeline per (buffer, period) ----------------
run_period_pipeline <- function(buffer_label, period_name, slope_column,
                                landuse_csv, stability_csv, sep) {

  cat("\n\n##################################################################\n")
  cat("### PERIOD:", period_name, " | buffer:", buffer_label,
      " | response column:", slope_column, "\n")
  cat("##################################################################\n")

  buffer_root <- file.path(results_root, paste0("Buffer_", buffer_label))
  period_dir  <- file.path(buffer_root, period_name)
  dirs <- list(
    data    = file.path(period_dir, "01_Prepared_Data"),
    macro   = file.path(period_dir, "02_Macro_Model"),
    fine    = file.path(period_dir, "03_Fine_Model"),
    summary = file.path(period_dir, "06_General_Summary"))
  for (d in dirs) dir.create(d, recursive = TRUE, showWarnings = FALSE)

  save_xlsx <- function(df, dir, name, sheet = "Sheet1") {
    wb <- createWorkbook(); addWorksheet(wb, sheet); writeData(wb, sheet, df)
    saveWorkbook(wb, file.path(dir, paste0(name, "_", buffer_label, "_", period_name, ".xlsx")),
                 overwrite = TRUE)
  }

  # ---------- Data preparation (land use) ----------
  precip_table <- build_monthly_precip_table(monthly_dir, year_start, year_end,
                                             filter_na, stations_json)

  landuse_raw <- read.csv(landuse_csv, sep = sep)
  stations    <- as.data.frame(st_read(stations_shp))[, c("ST_NUMERAT","ST_CODE")]

  joined <- merge(stations, landuse_raw, by.x = "ST_NUMERAT", by.y = "st_numerat", all.x = TRUE)

  class_dict <- c(
    "1"="Forest","3"="Forest Formation","4"="Savanna Formation","5"="Mangrove",
    "6"="Floodable Forest (beta)","9"="Forest Plantation","10"="Non Forest Natural Formation",
    "11"="Wetland","12"="Grassland","13"="Other non Forest Formations","14"="Farming",
    "15"="Pasture","18"="Agriculture","19"="Temporary Crop","20"="Sugar cane","21"="Mosaic of Uses",
    "22"="Non vegetated area","23"="Beach, Dune and Sand Spot","24"="Urban Area",
    "25"="Other non Vegetated Areas","26"="Water","27"="Not Observed","29"="Rocky Outcrop",
    "30"="Mining","31"="Aquaculture","32"="Hypersaline Tidal Flat","33"="River, Lake and Ocean",
    "35"="Palm Oil (beta)","36"="Perennial Crop","39"="Soybean","40"="Rice",
    "41"="Other Temporary Crops","46"="Coffee","47"="Citrus","48"="Other Perennial Crops",
    "49"="Wooded Sandbank Vegetation","50"="Herbaceous Sandbank Vegetation","62"="Cotton (beta)")
  joined$classTranslated <- class_dict[as.character(joined$class)]

  table_final <- merge(joined, precip_table,
                       by.x = c("ST_CODE","record_year"), by.y = c("ST_CODE","YEAR")) %>%
    rename(mb_area = area, st_code = ST_CODE,
           precipitation = VALUES, mb_class = classTranslated) %>%
    filter(record_year >= year_start & record_year <= year_end)

  aggregate_impact <- function(df, classes, label) {
    df %>% filter(mb_class %in% classes) %>%
      group_by(st_code, record_year) %>%
      summarise(mb_area = sum(mb_area, na.rm = TRUE), .groups = "drop") %>%
      mutate(mb_class = label)
  }
  table_final <- bind_rows(
    aggregate_impact(table_final, c("Forest Formation","Forest Plantation","Wetland","Savanna Formation"), "Natural Impact"),
    aggregate_impact(table_final, c("Soybean","Sugar cane","Other Temporary Crops"), "Temporary Crops Impact"),
    aggregate_impact(table_final, c("Coffee","Other Perennial Crops"), "Perennial Crops Impact"),
    aggregate_impact(table_final, "Pasture", "Pasture Impact"),
    aggregate_impact(table_final, c("Urban Area","Mining","Other non Vegetated Areas"), "Non Vegetated Areas Impact"),
    aggregate_impact(table_final, c("River, Lake and Ocean","Aquaculture"), "Water Impact"),
    table_final)

  # ---------- Sen's slope per use (guards preserved) ----------
  sen_slope_use <- function(data) {
    ny <- max(data$record_year) - min(data$record_year) + 1
    # mkttest needs >=3 points; return NA otherwise
    if (nrow(data) < 3) {
      return(data.frame(st_code = unique(data$st_code), mb_class = unique(data$mb_class),
                        slope_use = NA_real_, num_years_use = ny))
    }
    data.frame(st_code = unique(data$st_code), mb_class = unique(data$mb_class),
               slope_use = mkttest(data$mb_area)[["Sen's slope"]],  # Sen's slope by position
               num_years_use = ny)
  }
  use_trends <- table_final %>% group_by(st_code, mb_class) %>% do(sen_slope_use(.))

  # ---------- Seasonal rain Sen's slope per period ----------
  sen_slope_season <- function(data, period_name) {
    ny <- max(data$SEASON_YEAR) - min(data$SEASON_YEAR) + 1
    if (nrow(data) < 3) {
      return(data.frame(st_code = unique(data$ST_CODE), period = period_name,
                        slope_rain = NA_real_, num_years_rain = ny))
    }
    data.frame(st_code = unique(data$ST_CODE), period = period_name,
               slope_rain = mkttest(data$VALUES)[["Sen's slope"]],
               num_years_rain = ny)
  }
  seasonal_rain_trends <- lapply(names(seasonal_periods), function(nm) {
    df <- build_seasonal_precip_table(monthly_dir, year_start, year_end,
                                      seasonal_periods[[nm]], filter_na, stations_json)
    if (is.null(df) || nrow(df) == 0) return(NULL)
    df %>%
      filter(!is.na(VALUES)) %>%
      group_by(ST_CODE) %>%
      group_modify(~ sen_slope_season(cbind(.x, ST_CODE = .y$ST_CODE), nm)) %>%
      ungroup() %>%
      select(st_code, period, slope_rain, num_years_rain)
  }) %>% setNames(names(seasonal_periods))

  rain_slope_wide <- Reduce(function(a, b) full_join(a, b, by = "st_code"),
    lapply(names(seasonal_rain_trends), function(nm) {
      seasonal_rain_trends[[nm]] %>%
        select(st_code, slope_rain) %>%
        rename(!!paste0("slope_rain_", nm) := slope_rain)
    }))

  # ---------- Abbreviations and wide land-use table ----------
  # Remove parentheses before abbreviating (avoids "c(_slp" from "Cotton (beta)")
  make_abbrev <- function(class_name, existing) {
    clean <- gsub("[()]", "", class_name)
    w  <- strsplit(clean, " ")[[1]]
    sc <- tolower(paste0(substr(w, 1, 1), collapse = ""))
    s  <- 1; uc <- sc
    while (uc %in% existing) { uc <- paste0(sc, letters[s]); s <- s + 1 }
    uc
  }
  existing <- c()
  class_abbrev <- setNames(
    lapply(unique(use_trends$mb_class), function(cn) {
      a <- make_abbrev(cn, existing); existing <<- c(existing, a); a
    }), unique(use_trends$mb_class))

  use_trends_wide <- use_trends %>%
    pivot_wider(id_cols = st_code, names_from = mb_class,
                values_from = slope_use, values_fill = list(slope_use = 0))
  colnames(use_trends_wide) <- vapply(colnames(use_trends_wide), function(col)
    ifelse(col %in% names(class_abbrev), paste0(class_abbrev[[col]], "_slp"), col),
    character(1))

  abbrev_table <- data.frame(mb_class = names(class_abbrev),
                             abbrev   = unlist(class_abbrev), row.names = NULL)

  wide_base <- use_trends_wide %>%
    merge(read_stability(stability_csv), by = "st_code", all.x = TRUE) %>%
    merge(rain_slope_wide, by = "st_code", all.x = TRUE)

  all_slp <- grep("_slp$", colnames(wide_base), value = TRUE)
  macro_predictors <- c("ni_slp","nvai_slp","pi_slp","pci_slp","tci_slp","wi_slp")
  fine_predictors_all <- setdiff(all_slp, macro_predictors)

  save_xlsx(wide_base,    dirs$data, "01_Base_use_rain_all_slp")
  save_xlsx(abbrev_table, dirs$data, "01_Class_abbreviations")

  # Response column for this period
  base_period <- wide_base %>%
    select(st_code, all_of(all_slp), all_of(slope_column)) %>%
    rename(slope_rain = all_of(slope_column))

  # ---------- MACRO model ----------
  macro_arch <- resolve_architecture("MACRO", model_macro_manual, function() {
    build_sem_formula("slope_rain", macro_predictors,
                      covariance_lines(macro_predictors))
  })
  mod_macro <- macro_arch$formula

  macro_data <- base_period %>%
    filter(if_all(all_of(c("slope_rain", macro_predictors)), ~ !is.na(.x))) %>%
    select(st_code, slope_rain, all_of(macro_predictors))
  cat("Complete stations for MACRO (", period_name, "):", nrow(macro_data), "\n")

  # sem() needs n > predictors; explicit guard, not a tryCatch
  if (nrow(macro_data) < (length(macro_predictors) + 3)) {
    cat("[WARN] n too small for MACRO in", period_name, "- skipping fit.\n")
    return(invisible(NULL))
  }

  macro_data_std <- standardize_columns(macro_data, c("slope_rain", macro_predictors))
  macro_fit <- sem(mod_macro, data = macro_data_std)
  macro_paths_raw <- extract_paths_raw(macro_fit)
  macro_paths     <- extract_paths_corrected(macro_fit, response = "slope_rain")
  macro_paths$buffer <- buffer_label
  macro_paths$period <- period_name
  macro_paths_raw$buffer <- buffer_label
  macro_paths_raw$period <- period_name

  saveRDS(macro_paths,
          file.path(dirs$macro, paste0("paths_macro_", buffer_label, "_", period_name, ".rds")))

  macro_covs    <- extract_covariances_std(macro_fit)
  macro_fit_ind <- extract_fit_indices(macro_fit, paste0("Macro) ", period_name))
  macro_r2_df   <- extract_r2(macro_fit, paste0("Macro) ", period_name))

  n_macro    <- nrow(macro_data)
  r2_macro   <- unname(inspect(macro_fit, "r2")["slope_rain"])
  p_macro    <- count_response_predictors(macro_fit)
  r2aj_macro <- adjusted_r2(r2_macro, n_macro, p_macro)
  macro_vif  <- vif_from_lm(macro_data, macro_predictors, label = paste0("Macro) ", period_name))

  coords_df <- (function() {
    stations_utm <- st_transform(st_read(stations_shp), 31982)
    data.frame(st_code = stations_utm$ST_CODE,
               x = st_coordinates(stations_utm)[,1],
               y = st_coordinates(stations_utm)[,2])
  })()
  stopifnot(!anyDuplicated(coords_df$st_code))

  macro_data_coords <- merge(macro_data, coords_df, by = "st_code")
  coords_macro <- as.matrix(macro_data_coords[, c("x","y")])
  macro_lm <- lm(reformulate(macro_predictors, response = "slope_rain"),
                 data = macro_data_coords)
  macro_res <- residuals(macro_lm)
  lw_macro <- nb2listw(knn2nb(knearneigh(coords_macro, k = 5)), style = "W")
  moran_macro <- moran.test(macro_res, lw_macro)
  moran_macro_sens <- moran_sensitivity_k(macro_res, coords_macro,
                                          label = paste0("Macro) ", period_name))

  # ---------- FINE model ----------
  fine_data_base <- base_period %>%
    filter(if_all(all_of(c("slope_rain", macro_predictors)), ~ !is.na(.x))) %>%
    select(st_code, slope_rain, all_of(all_slp))

  fine_predictors_auto <- c(macro_predictors, fine_predictors_all)
  fine_arch <- resolve_architecture("FINE", model_fine_manual, function() {
    build_sem_formula("slope_rain", fine_predictors_auto,
                      covariance_lines(macro_predictors))
  })
  mod_fine <- fine_arch$formula

  fine_predictors_used <- if (fine_arch$origin == "manual") {
    tokens <- unique(unlist(strsplit(mod_fine, "[^A-Za-z0-9_\\.]+")))
    intersect(tokens, all_slp)
  } else fine_predictors_auto
  cat("[FINE - ", period_name, "] predictors used: ",
      paste(fine_predictors_used, collapse = ", "), "\n")

  fine_data <- fine_data_base %>%
    filter(if_all(all_of(c("slope_rain", fine_predictors_used)), ~ !is.na(.x)))
  n_fine <- nrow(fine_data)

  if (n_fine < (length(fine_predictors_used) + 3)) {
    cat("[WARN] n too small for FINE in", period_name, "- skipping fit.\n")
    return(invisible(NULL))
  }
  cat("[FINE - ", period_name, "] n (listwise):", n_fine, "\n")

  fine_data_std <- standardize_columns(fine_data, c("slope_rain", fine_predictors_used))
  fine_fit <- tryCatch(sem(mod_fine, data = fine_data_std),
                       error = function(e) {
                         cat("ERROR sem() FINE:", conditionMessage(e), "\n"); NULL })
  if (is.null(fine_fit)) return(invisible(NULL))

  fine_paths_raw <- extract_paths_raw(fine_fit)
  fine_paths     <- extract_paths_corrected(fine_fit, response = "slope_rain")
  fine_paths$buffer <- buffer_label
  fine_paths$period <- period_name
  fine_paths_raw$buffer <- buffer_label
  fine_paths_raw$period <- period_name

  saveRDS(fine_paths,
          file.path(dirs$fine, paste0("paths_fine_", buffer_label, "_", period_name, ".rds")))

  fine_covs  <- extract_covariances_std(fine_fit)
  fine_fit_ind <- extract_fit_indices(fine_fit, paste0("Fine) ", period_name))
  fine_r2_df   <- extract_r2(fine_fit, paste0("Fine) ", period_name))

  r2_fine    <- unname(inspect(fine_fit, "r2")["slope_rain"])
  p_fine     <- count_response_predictors(fine_fit)
  n_fine_eff <- as.integer(fitMeasures(fine_fit, "ntotal"))
  r2aj_fine  <- adjusted_r2(r2_fine, n_fine_eff, p_fine)
  cat(sprintf("[FINE - %s] R2 = %.4f | R2adj = %.4f | p = %d | n = %d\n",
              period_name, r2_fine, r2aj_fine, p_fine, n_fine_eff))
  fine_vif <- vif_from_lm(fine_data, fine_predictors_used,
                          label = paste0("Fine) ", period_name))

  fine_data_coords <- merge(fine_data, coords_df, by = "st_code")
  coords_fine <- as.matrix(fine_data_coords[, c("x","y")])
  fine_lm <- lm(reformulate(fine_predictors_used, response = "slope_rain"),
                data = fine_data_coords)
  fine_res <- residuals(fine_lm)
  lw_fine <- nb2listw(knn2nb(knearneigh(coords_fine, k = 5)), style = "W")
  moran_fine <- moran.test(fine_res, lw_fine)
  moran_fine_sens <- moran_sensitivity_k(fine_res, coords_fine,
                                         label = paste0("Fine) ", period_name))

  # ---------- Comparative summary ----------
  model_summary <- data.frame(
    model              = c(paste0("Macro) ", period_name), paste0("Fine) ", period_name)),
    architecture_origin= c(macro_arch$origin, fine_arch$origin),
    architecture_line  = c(macro_arch$response_line, fine_arch$response_line),
    R2                 = c(r2_macro, r2_fine),
    R2_adj             = c(r2aj_macro, r2aj_fine),
    p                  = c(p_macro, p_fine),
    n                  = c(n_macro, n_fine),
    moran_I            = c(unname(moran_macro$estimate["Observed Moran I"]),
                           unname(moran_fine$estimate["Moran I statistic"])),
    moran_p            = c(moran_macro$p.value, moran_fine$p.value))

  # ---------- Export ----------
  save_xlsx(model_summary,     dirs$macro, "02_Summary_Macro_vs_Fine")
  save_xlsx(macro_paths,       dirs$macro, "02_Coef_Macro")
  save_xlsx(macro_paths_raw,   dirs$macro, "02_Coef_Macro_raw_pvalue")
  cmp_macro <- compare_significance(macro_paths, paste0("Macro) ", period_name))
  if (!is.null(cmp_macro)) save_xlsx(cmp_macro, dirs$macro, "02_p_raw_vs_corrected_Macro")
  save_xlsx(macro_covs,        dirs$macro, "02_Covariances_Macro")
  save_xlsx(macro_fit_ind,     dirs$macro, "02_Fit_Indices_Macro")
  save_xlsx(macro_vif,         dirs$macro, "02_VIF_Macro")
  save_xlsx(moran_macro_sens,  dirs$macro, "02_Moran_sensitivity_k_Macro")

  save_xlsx(fine_paths,        dirs$fine, "03_Coef_Fine")
  save_xlsx(fine_paths_raw,    dirs$fine, "03_Coef_Fine_raw_pvalue")
  cmp_fine <- compare_significance(fine_paths, paste0("Fine) ", period_name))
  if (!is.null(cmp_fine)) save_xlsx(cmp_fine, dirs$fine, "03_p_raw_vs_corrected_Fine")
  save_xlsx(fine_covs,         dirs$fine, "03_Covariances_Fine")
  save_xlsx(fine_fit_ind,      dirs$fine, "03_Fit_Indices_Fine")
  save_xlsx(fine_vif,          dirs$fine, "03_VIF_Fine")
  save_xlsx(moran_fine_sens,   dirs$fine, "03_Moran_sensitivity_k_Fine")

  fmt <- function(x, d = 4) formatC(x, format = "f", digits = d)
  writeLines(c(
    "==================================================================",
    paste0("SUMMARY — PERIOD: ", period_name, " | Buffer: ", buffer_label),
    paste0("Land-use CSV : ", basename(landuse_csv)),
    paste0("Stability CSV: ", basename(stability_csv)),
    "==================================================================", "",
    paste0("n Macro = ", n_macro, " | n Fine = ", n_fine), "",
    "==================== ARCHITECTURES ====================",
    paste0("Macro) ", macro_arch$origin, "  ->  ", macro_arch$response_line),
    paste0("Fine)  ", fine_arch$origin,  "  ->  ", fine_arch$response_line), "",
    "==================== R2 / R2 adjusted ====================",
    paste0("Macro) R2 = ", fmt(r2_macro), "   R2adj = ", fmt(r2aj_macro)),
    paste0("Fine)  R2 = ", fmt(r2_fine),  "   R2adj = ", fmt(r2aj_fine)), "",
    "==================== MORAN's I (k=5) ====================",
    paste0("Macro) I = ", fmt(unname(moran_macro$estimate["Observed Moran I"])),
           "   p = ", fmt(moran_macro$p.value)),
    paste0("Fine)  I = ", fmt(unname(moran_fine$estimate["Moran I statistic"])),
           "   p = ", fmt(moran_fine$p.value)),
    "==================== MULTIPLE TESTING (alpha=0.05) ====================",
    paste0("Macro) raw = ", sum(macro_paths$pvalue   < .05, na.rm = TRUE),
           " | FDR-BH = ", sum(macro_paths$p_fdr_bh < .05, na.rm = TRUE),
           " | FDR-BY = ", sum(macro_paths$p_fdr_by < .05, na.rm = TRUE),
           " | Bonferroni = ", sum(macro_paths$p_bonf < .05, na.rm = TRUE),
           "  (of ", nrow(macro_paths), " paths)"),
    paste0("Fine)  raw = ", sum(fine_paths$pvalue   < .05, na.rm = TRUE),
           " | FDR-BH = ", sum(fine_paths$p_fdr_bh < .05, na.rm = TRUE),
           " | FDR-BY = ", sum(fine_paths$p_fdr_by < .05, na.rm = TRUE),
           " | Bonferroni = ", sum(fine_paths$p_bonf < .05, na.rm = TRUE),
           "  (of ", nrow(fine_paths), " paths)"),
    "=================================================================="
  ), file.path(dirs$summary, paste0("SUMMARY_", period_name, "_", buffer_label, ".txt")))

  list(
    period         = period_name,
    buffer         = buffer_label,
    base           = wide_base,
    abbreviations  = abbrev_table,
    macro = list(paths = macro_paths, paths_raw = macro_paths_raw,
                 covariances = macro_covs, fit = macro_fit_ind, r2 = macro_r2_df,
                 vif = macro_vif, moran = moran_macro,
                 moran_sensitivity = moran_macro_sens,
                 architecture = macro_arch),
    fine  = list(paths = fine_paths, paths_raw = fine_paths_raw,
                 covariances = fine_covs, fit = fine_fit_ind, r2 = fine_r2_df,
                 vif = fine_vif, moran = moran_fine,
                 moran_sensitivity = moran_fine_sens,
                 architecture = fine_arch),
    model_summary = model_summary
  )
}

# ================================================================
# Run the pipeline for all four periods for a given buffer
# ================================================================
run_buffer_pipeline <- function(buffer_label, landuse_csv, stability_csv, sep = ';') {
  cat("\n=== BUFFER:", buffer_label, "===\n")

  # Build seasonal rain-slope wide table once per buffer (it does not
  # depend on land use) so all 4 periods share the same base.
  # The per-period pipeline rebuilds it internally; we just need the
  # column names. We still call each period to keep the code simple.
  period_results <- lapply(names(seasonal_periods), function(nm) {
    slope_column <- paste0("slope_rain_", nm)
    run_period_pipeline(buffer_label, nm, slope_column,
                        landuse_csv, stability_csv, sep)
  })
  names(period_results) <- names(seasonal_periods)

  # ---------- General exports for this buffer ----------
  buffer_root <- file.path(results_root, paste0("Buffer_", buffer_label))
  general_dir <- file.path(buffer_root, "00_General")
  dir.create(general_dir, recursive = TRUE, showWarnings = FALSE)

  save_xlsx_general <- function(df, name, sheet = "Sheet1") {
    wb <- createWorkbook(); addWorksheet(wb, sheet); writeData(wb, sheet, df)
    saveWorkbook(wb, file.path(general_dir, paste0(name, "_", buffer_label, ".xlsx")),
                 overwrite = TRUE)
  }

  model_summary_all <- bind_rows(lapply(period_results, function(x) {
    if (is.null(x)) NULL else x$model_summary
  }))
  save_xlsx_general(model_summary_all, "00_Model_Summary_All_Periods")

  # Aggregated families (across the 4 periods) -- T1 Macro and T2 Fine
  macro_paths_per_period <- lapply(period_results, function(x) {
    if (is.null(x)) NULL else x$macro$paths
  })
  fine_paths_per_period <- lapply(period_results, function(x) {
    if (is.null(x)) NULL else x$fine$paths
  })

  T1_macro <- compare_significance_aggregated(
    macro_paths_per_period, "Macro (4 periods aggregated)",
    names(macro_paths_per_period))
  T2_fine <- compare_significance_aggregated(
    fine_paths_per_period, "Fine (4 periods aggregated)",
    names(fine_paths_per_period))

  if (!is.null(T1_macro)) save_xlsx_general(T1_macro, "00_T1_Macro_24")
  if (!is.null(T2_fine))  save_xlsx_general(T2_fine,  "00_T2_Fine_36")

  # ---------- Consolidated .rds for this buffer ----------
  buffer_results <- list(
    buffer            = buffer_label,
    periods           = period_results,
    model_summary_all = model_summary_all,
    test_family_macro_agg = T1_macro,
    test_family_fine_agg  = T2_fine
  )
  saveRDS(buffer_results,
          file.path(buffer_root, paste0("SEM_seasonal_results_", buffer_label, ".rds")))
  cat("=== Done buffer:", buffer_label, "| RDS:",
      file.path(buffer_root, paste0("SEM_seasonal_results_", buffer_label, ".rds")), "===\n")

  buffer_results
}

# ================================================================
# Run all four buffers and consolidate
# ================================================================
results_all_buffers <- list()
for (buf in names(buffer_config)) {
  results_all_buffers[[buf]] <- run_buffer_pipeline(
    buffer_label  = buf,
    landuse_csv   = buffer_config[[buf]]$landuse,
    stability_csv = buffer_config[[buf]]$stability,
    sep           = sep_landuse
  )
}

saveRDS(results_all_buffers,
        file.path(results_root, "SEM_seasonal_results_all_buffers.rds"))
cat("\n=== All buffers finished. Consolidated file:\n  ",
    file.path(results_root, "SEM_seasonal_results_all_buffers.rds"), "\n")

# ================================================================
# POST-PROCESSING (same logic as before, but reading from the .rds)
# - families of tests: aggregated, per period, per buffer
# - Wald tests: across buffers (within period) and across periods (within buffer)
# - buffer overlap
# ================================================================

# Flatten paths from all buffers/periods
all_paths_macro <- dplyr::bind_rows(lapply(results_all_buffers, function(b) {
  dplyr::bind_rows(lapply(b$periods, function(p) if (is.null(p)) NULL else p$macro$paths))
}))
all_paths_fine <- dplyr::bind_rows(lapply(results_all_buffers, function(b) {
  dplyr::bind_rows(lapply(b$periods, function(p) if (is.null(p)) NULL else p$fine$paths))
}))

# Generic family-correction function
correct_family <- function(df, group_by = NULL) {
  df <- df %>% dplyr::filter(lhs == "slope_rain")
  if (nrow(df) == 0) return(df)

  apply_correction <- function(d) {
    d %>% dplyr::mutate(
      p_fdr_bh = p.adjust(pvalue, method = "BH"),
      p_fdr_by = p.adjust(pvalue, method = "BY"),
      p_bonf   = p.adjust(pvalue, method = "bonferroni"),
      n_tests_family = dplyr::n())
  }

  if (is.null(group_by)) {
    apply_correction(df)
  } else {
    df %>% dplyr::group_by(dplyr::across(dplyr::all_of(group_by))) %>%
      dplyr::group_modify(~ apply_correction(.x)) %>%
      dplyr::ungroup()
  }
}

# Families: aggregated, per period, per buffer
family_macro_agg   <- correct_family(all_paths_macro, NULL)
family_macro_period<- correct_family(all_paths_macro, "period")
family_macro_buffer<- correct_family(all_paths_macro, "buffer")

family_fine_agg    <- correct_family(all_paths_fine, NULL)
family_fine_period <- correct_family(all_paths_fine, "period")
family_fine_buffer <- correct_family(all_paths_fine, "buffer")

write.xlsx(list(
  Aggregated = family_macro_agg,
  By_period  = family_macro_period,
  By_buffer  = family_macro_buffer
), file.path(results_root, "Test_family_MACRO_corrected.xlsx"))

write.xlsx(list(
  Aggregated = family_fine_agg,
  By_period  = family_fine_period,
  By_buffer  = family_fine_buffer
), file.path(results_root, "Test_family_FINE_corrected.xlsx"))

cat("\n--- MACRO (aggregated): significant paths ---\n")
print(family_macro_agg %>% summarise(
  sig_raw = sum(pvalue < 0.05), sig_fdr_bh = sum(p_fdr_bh < 0.05),
  sig_fdr_by = sum(p_fdr_by < 0.05), sig_bonf = sum(p_bonf < 0.05)))

cat("\n--- FINE (aggregated): significant paths ---\n")
print(family_fine_agg %>% summarise(
  sig_raw = sum(pvalue < 0.05), sig_fdr_bh = sum(p_fdr_bh < 0.05),
  sig_fdr_by = sum(p_fdr_by < 0.05), sig_bonf = sum(p_bonf < 0.05)))

# ---------- Wald tests ----------
wald_pairwise <- function(df, group_col) {
  groups <- unique(df[[group_col]])
  if (length(groups) < 2) return(NULL)
  pairs <- combn(groups, 2, simplify = FALSE)
  do.call(rbind, lapply(pairs, function(p) {
    l1 <- df %>% dplyr::filter(.data[[group_col]] == p[1])
    l2 <- df %>% dplyr::filter(.data[[group_col]] == p[2])
    if (nrow(l1) == 0 || nrow(l2) == 0) return(NULL)
    z  <- (l1$est - l2$est) / sqrt(l1$se^2 + l2$se^2)
    data.frame(group_1 = p[1], group_2 = p[2],
               est_1 = l1$est, est_2 = l2$est, z = z,
               p_value = 2 * pnorm(-abs(z)))
  }))
}

wald_between_groups <- function(df, fixed_col, group_col, fixed_label) {
  d0 <- df %>% dplyr::filter(lhs == "slope_rain")
  vars  <- unique(d0$rhs)
  fixos <- unique(d0[[fixed_col]])

  res <- lapply(fixos, function(fx) {
    lapply(vars, function(v) {
      d <- d0 %>% dplyr::filter(rhs == v, .data[[fixed_col]] == fx) %>%
        dplyr::select(dplyr::all_of(group_col), est, se, pvalue)
      r <- wald_pairwise(d, group_col)
      if (!is.null(r)) { r$variable <- v; r[[fixed_label]] <- fx }
      r
    }) %>% dplyr::bind_rows()
  }) %>% dplyr::bind_rows()
  res
}

wald_macro_buffers <- wald_between_groups(all_paths_macro, "period", "buffer", "period")
wald_macro_periods <- wald_between_groups(all_paths_macro, "buffer", "period", "buffer")
write.xlsx(list(
  Between_buffers_within_period = wald_macro_buffers,
  Between_periods_within_buffer = wald_macro_periods
), file.path(results_root, "Wald_MACRO_all_classes.xlsx"))

wald_fine_buffers <- wald_between_groups(all_paths_fine, "period", "buffer", "period")
wald_fine_periods <- wald_between_groups(all_paths_fine, "buffer", "period", "buffer")
write.xlsx(list(
  Between_buffers_within_period = wald_fine_buffers,
  Between_periods_within_buffer = wald_fine_periods
), file.path(results_root, "Wald_FINE_all_classes.xlsx"))

# ---------- Buffer overlap ----------
stations_utm <- st_transform(st_read(stations_shp), 31982)

buffer_overlap <- function(small_radius, large_radius, stations) {
  b_small <- st_buffer(stations, small_radius)
  b_large <- st_buffer(stations, large_radius)
  prop <- vapply(seq_len(nrow(b_large)), function(i) {
    idx <- st_intersects(b_large[i, ], b_small)[[1]]
    neighbours <- setdiff(idx, i)
    if (length(neighbours) == 0) return(0)
    union_nb <- st_union(st_geometry(b_small[neighbours, ]))
    as.numeric(st_area(st_intersection(union_nb, b_large[i, ]))) /
      as.numeric(st_area(b_large[i, ]))
  }, numeric(1))
  data.frame(st_code = stations$ST_CODE,
             small_radius = small_radius, large_radius = large_radius,
             overlap_prop = prop)
}

overlap_table <- bind_rows(
  buffer_overlap(20000, 30000, stations_utm),
  buffer_overlap(15000, 20000, stations_utm),
  buffer_overlap(12500, 20000, stations_utm))

write.xlsx(overlap_table, file.path(results_root, "Buffer_overlap_neighbours.xlsx"))

cat("\n--- Median overlap by radius pair ---\n")
print(overlap_table %>% group_by(small_radius, large_radius) %>%
        summarise(median_overlap = median(overlap_prop), .groups = "drop"))

# ---------- Attach post-processing back into the consolidated .rds ----------
results_all_buffers$post_processing <- list(
  test_family_macro = list(aggregated = family_macro_agg,
                           by_period  = family_macro_period,
                           by_buffer  = family_macro_buffer),
  test_family_fine  = list(aggregated = family_fine_agg,
                           by_period  = family_fine_period,
                           by_buffer  = family_fine_buffer),
  wald_macro = list(between_buffers = wald_macro_buffers,
                    between_periods = wald_macro_periods),
  wald_fine  = list(between_buffers = wald_fine_buffers,
                    between_periods = wald_fine_periods),
  buffer_overlap = overlap_table
)

saveRDS(results_all_buffers,
        file.path(results_root, "SEM_seasonal_results_all_buffers.rds"))

cat("\n=== Post-processing tables written to:", results_root, "===\n")
cat("=== Final consolidated file updated:\n  ",
    file.path(results_root, "SEM_seasonal_results_all_buffers.rds"), "\n")