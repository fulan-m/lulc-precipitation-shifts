# ================================================================
# SEM — MACRO + FINE MODEL (no PCNM; Moran's I as diagnostic only)
#
# MACRO: slope_rain ~ macroclasses _slp (ni, nvai, pi, pci, tci, wi)
# FINE : slope_rain ~ macroclasses + selected fine-class _slp
# No PCNM/MEM, no variance partitioning.
# Runs all four buffers (15, 20, 25, 30 km) in a loop and saves a
# consolidated .rds at the end.
# ================================================================

library(sf); library(dplyr); library(tidyr); library(ggplot2)
library(lavaan); library(openxlsx); library(modifiedmk)
library(spdep); library(car); library(jsonlite)
suppressPackageStartupMessages(library(trend))

# ---------------- Paths ----------------
base_dir <- "C:/Users/Mateus/OneDrive/Projetos/002_AraPresSao/lulc-precipitation-shifts"

stations_shp   <- file.path(base_dir, "data/daee-stations/daee-stations.shp")
stations_json  <- file.path(base_dir, "data/daee-stations/daee-stations.json")
monthly_dir    <- file.path(base_dir, "data/SPAguasCHIRPSCorrectedWithBias")
results_root   <- file.path(base_dir, "results/StructuralEquationModel")

buffer_config <- list(
  "15km" = list(landuse = file.path(base_dir, "data/mapbiomas-station-buffer-lulc/DAEE_MAPBIOMAS_USOS_15KM.csv"),
                stability = file.path(base_dir, "data/stability-metrics/stability_15km.csv")),
  "20km" = list(landuse = file.path(base_dir, "data/mapbiomas-station-buffer-lulc/DAEE_MAPBIOMAS_USOS_20KM.csv"),
                stability = file.path(base_dir, "data/stability-metrics/stability_20km.csv")),
  "25km" = list(landuse = file.path(base_dir, "data/mapbiomas-station-buffer-lulc/DAEE_MAPBIOMAS_USOS_25KM.csv"),
                stability = file.path(base_dir, "data/stability-metrics/stability_25km.csv")),
  "30km" = list(landuse = file.path(base_dir, "data/mapbiomas-station-buffer-lulc/DAEE_MAPBIOMAS_USOS_30KM.csv"),
                stability = file.path(base_dir, "data/stability-metrics/stability_30km.csv"))
)

year_start <- 1985
year_end   <- 2022
filter_na  <- FALSE

# ---------------- Manual model specifications ----------------
# NULL = auto (all available _slp columns)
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

# ---------------- Helper functions ----------------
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

extract_paths_std <- function(fit) {
  parameterEstimates(fit, standardized = TRUE) %>%
    dplyr::filter(op == "~") %>%
    dplyr::select(lhs, rhs, est, se, z, pvalue, std.all) %>%
    dplyr::mutate(stars = symnum(pvalue, corr = FALSE, na = FALSE,
                                 cutpoints = c(0, 0.001, 0.01, 0.05, 1),
                                 symbols = c("***", "**", "*", " ")))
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

sanitize_names <- function(x) {
  x <- gsub("[[:space:]]+", "_", x)   # espaços -> _
  x <- gsub("[(),;:./\\-]",  "",  x)  # remove pontuação problemática
  x <- gsub("_+", "_", x)             # colapsa __ em _
  x <- gsub("^_|_$", "", x)           # tira _ nas pontas
  x
}

read_stability <- function(csv_path) {
  read.csv(csv_path) %>%
    dplyr::filter(macro_class != "Water") %>%
    dplyr::select(st_code, macro_class, mean_changes) %>%
    tidyr::pivot_wider(id_cols = st_code, names_from = macro_class,
                       values_from = mean_changes, names_prefix = "mc_") %>%
    { colnames(.) <- sanitize_names(colnames(.)); . }
}

inspect_base <- function(df, title, groups = list()) {
  cat("\n==================================================\n")
  cat("[", title, "] VARIABLES AVAILABLE IN BASE\n", sep = "")
  cat("==================================================\n")
  info <- data.frame(
    column   = colnames(df),
    class    = vapply(df, function(x) class(x)[1], character(1)),
    n_na     = vapply(df, function(x) sum(is.na(x)), integer(1)),
    coverage = round(vapply(df, function(x) mean(!is.na(x)), numeric(1)), 3),
    row.names = NULL)
  print(info, row.names = FALSE)
  for (g in names(groups)) {
    cat("\n---", g, "---\n"); print(intersect(groups[[g]], colnames(df)))
  }
  cat("==================================================\n\n")
  invisible(info)
}

# ---------------- Monthly precipitation table ----------------
build_monthly_precip_table <- function(monthly_dir, year_start, year_end,
                                       filter_na = FALSE, station_json) {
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

# ---------------- Main pipeline per buffer ----------------
run_pipeline <- function(buffer_label, landuse_csv, stability_csv, sep = ';') {
  cat("\n=== BUFFER:", buffer_label, "===\n")

  out_dir <- file.path(results_root, paste0("Buffer_", buffer_label))
  dirs <- list(
    data      = file.path(out_dir, "01_Prepared_Data"),
    macro     = file.path(out_dir, "02_Macro_Model"),
    fine      = file.path(out_dir, "03_Fine_Model"),
    sens      = file.path(out_dir, "04_Slope_Sensitivity"),
    corr      = file.path(out_dir, "05_Correlations"),
    summary   = file.path(out_dir, "06_General_Summary"))
  for (d in dirs) dir.create(d, recursive = TRUE, showWarnings = FALSE)

  save_xlsx <- function(df, dir, name, sheet = "Sheet1") {
    wb <- createWorkbook(); addWorksheet(wb, sheet); writeData(wb, sheet, df)
    saveWorkbook(wb, file.path(dir, paste0(name, "_", buffer_label, ".xlsx")), overwrite = TRUE)
  }

  # ---------- Data preparation ----------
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

  # ---------- Sen's slope per use and per rain ----------
  sen_slope_use <- function(data) {
    ny <- max(data$record_year) - min(data$record_year) + 1
    if (nrow(data) < 3) {
      return(data.frame(st_code   = unique(data$st_code),
                        mb_class  = unique(data$mb_class),
                        slope_use = NA_real_,
                        num_years_use = ny))
    }
    data.frame(st_code   = unique(data$st_code),
              mb_class  = unique(data$mb_class),
              slope_use = mkttest(data$mb_area)[["Sen's slope"]],
              num_years_use = ny)
  }
  use_trends <- table_final %>% group_by(st_code, mb_class) %>% do(sen_slope_use(.))

  sen_slope_rain <- function(data) {
    ny <- max(data$record_year) - min(data$record_year) + 1
    if (nrow(data) < 3) {
      return(data.frame(st_code    = unique(data$st_code),
                        mb_class   = unique(data$mb_class),
                        slope_rain = NA_real_,
                        num_years_rain = ny))
    }
    data.frame(st_code    = unique(data$st_code),
              mb_class   = unique(data$mb_class),
              slope_rain = mkttest(data$precipitation)[["Sen's slope"]],
              num_years_rain = ny)
  }
  rain_trends <- table_final %>% filter(mb_class == "Pasture") %>%
    group_by(st_code) %>% do(sen_slope_rain(.)) %>% select(-mb_class)

  # ---------- Abbreviations and wide format ----------
  make_abbrev <- function(class_name, existing) {
    w  <- strsplit(class_name, " ")[[1]]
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

  wide_base <- merge(use_trends_wide, rain_trends, by = "st_code")
  abbrev_table <- data.frame(mb_class = names(class_abbrev),
                             abbrev   = unlist(class_abbrev), row.names = NULL)

  wide_base <- merge(wide_base, read_stability(stability_csv), by = "st_code", all.x = TRUE)

  all_slp <- grep("_slp$", colnames(wide_base), value = TRUE)
  macro_predictors <- c("ni_slp","nvai_slp","pi_slp","pci_slp","tci_slp","wi_slp")
  fine_predictors_all <- setdiff(all_slp, macro_predictors)

  cat(">>> _slp columns:", paste(all_slp, collapse = ", "), "\n")

  # ---------- Macro model ----------
  macro_arch <- resolve_architecture("MACRO", model_macro_manual, function() {
    build_sem_formula("slope_rain", macro_predictors,
                      covariance_lines(macro_predictors))
  })
  mod_macro <- macro_arch$formula

  macro_data <- wide_base %>%
    filter(if_all(all_of(c("slope_rain", macro_predictors)), ~ !is.na(.x))) %>%
    select(st_code, slope_rain, all_of(macro_predictors))
  cat("Complete stations for MACRO model:", nrow(macro_data), "\n")

  macro_data_std <- standardize_columns(macro_data, c("slope_rain", macro_predictors))
  macro_fit <- sem(mod_macro, data = macro_data_std)
  macro_paths <- extract_paths_std(macro_fit); macro_paths$buffer <- buffer_label
  macro_covs  <- extract_covariances_std(macro_fit)
  macro_fit_indices <- extract_fit_indices(macro_fit, "Macro) Macroclasses only")
  macro_r2_df <- extract_r2(macro_fit, "Macro) Macroclasses only")

  n_macro    <- nrow(macro_data)
  r2_macro   <- unname(inspect(macro_fit, "r2")["slope_rain"])
  p_macro    <- count_response_predictors(macro_fit)
  r2aj_macro <- adjusted_r2(r2_macro, n_macro, p_macro)
  macro_vif  <- vif_from_lm(macro_data, macro_predictors, label = "Macro) Macroclasses only")

  coords_df <- (function() {
    stations_utm <- st_transform(st_read(stations_shp), 31982)
    data.frame(st_code = stations_utm$ST_CODE,
               x = st_coordinates(stations_utm)[,1],
               y = st_coordinates(stations_utm)[,2])
  })()
  stopifnot(!anyDuplicated(coords_df$st_code))

  macro_data_coords <- merge(macro_data, coords_df, by = "st_code")
  coords_macro <- as.matrix(macro_data_coords[, c("x","y")])
  macro_lm <- lm(reformulate(macro_predictors, response = "slope_rain"), data = macro_data_coords)
  macro_res <- residuals(macro_lm)
  lw_macro <- nb2listw(knn2nb(knearneigh(coords_macro, k = 5)), style = "W")
  moran_macro <- moran.test(macro_res, lw_macro)
  moran_macro_sens <- moran_sensitivity_k(macro_res, coords_macro, label = "Macro) Macroclasses only")

  # ---------- Fine model ----------
  fine_data_base <- wide_base %>%
    filter(if_all(all_of(c("slope_rain", macro_predictors)), ~ !is.na(.x))) %>%
    select(st_code, slope_rain, all_of(all_slp))

  inspect_base(fine_data_base, "FINE MODEL — _slp available", groups = list(
    "Response"     = "slope_rain",
    "Macroclasses" = macro_predictors,
    "Fine classes" = fine_predictors_all))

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
  cat("[FINE MODEL] predictors used:", paste(fine_predictors_used, collapse = ", "), "\n")

  fine_data <- fine_data_base %>%
    filter(if_all(all_of(c("slope_rain", fine_predictors_used)), ~ !is.na(.x)))
  n_fine <- nrow(fine_data)
  cat("[FINE MODEL] n (listwise):", n_fine, "\n")

  fine_data_std <- standardize_columns(fine_data, c("slope_rain", fine_predictors_used))
  fine_fit <- sem(mod_fine, data = fine_data_std)
  fine_paths <- extract_paths_std(fine_fit); fine_paths$buffer <- buffer_label
  fine_covs  <- extract_covariances_std(fine_fit)
  fine_fit_indices <- extract_fit_indices(fine_fit, "Fine) Macro + fine classes")
  fine_r2_df <- extract_r2(fine_fit, "Fine) Macro + fine classes")

  r2_fine  <- unname(inspect(fine_fit, "r2")["slope_rain"])
  p_fine   <- count_response_predictors(fine_fit)
  n_fine_eff <- as.integer(fitMeasures(fine_fit, "ntotal"))
  r2aj_fine  <- adjusted_r2(r2_fine, n_fine_eff, p_fine)
  cat(sprintf("[FINE MODEL] R2 = %.4f | R2adj = %.4f | p = %d | n = %d\n",
              r2_fine, r2aj_fine, p_fine, n_fine_eff))
  fine_vif <- vif_from_lm(fine_data, fine_predictors_used, label = "Fine) Macro + fine classes")

  fine_data_coords <- merge(fine_data, coords_df, by = "st_code")
  coords_fine <- as.matrix(fine_data_coords[, c("x","y")])
  fine_lm <- lm(reformulate(fine_predictors_used, response = "slope_rain"), data = fine_data_coords)
  fine_res <- residuals(fine_lm)
  lw_fine <- nb2listw(knn2nb(knearneigh(coords_fine, k = 5)), style = "W")
  moran_fine <- moran.test(fine_res, lw_fine)
  moran_fine_sens <- moran_sensitivity_k(fine_res, coords_fine, label = "Fine) Macro + fine classes")

  # ---------- Comparative summary ----------
  model_summary <- data.frame(
    model              = c("Macro) Macroclasses only", "Fine) Macro + fine classes"),
    architecture_origin= c(macro_arch$origin, fine_arch$origin),
    architecture_line  = c(macro_arch$response_line, fine_arch$response_line),
    R2                 = c(r2_macro, r2_fine),
    R2_adj             = c(r2aj_macro, r2aj_fine),
    p                  = c(p_macro, p_fine),
    n                  = c(n_macro, n_fine),
    moran_I            = c(unname(moran_macro$estimate["Observed Moran I"]),
                           unname(moran_fine$estimate["Moran I statistic"])),
    moran_p            = c(moran_macro$p.value, moran_fine$p.value))

  # ---------- Sen's slope: mkttest vs trend ----------
  rain_per_station <- precip_table %>%
    filter(!is.na(VALUES)) %>%
    group_by(ST_CODE) %>% arrange(YEAR) %>%
    summarise(n_obs = n(),
              sens_mkttest = as.numeric(modifiedmk::mkttest(VALUES)[["Sen's slope"]]),
              .groups = "drop")

  sens_trend_df <- precip_table %>%
    filter(!is.na(VALUES)) %>%
    group_by(ST_CODE) %>% arrange(YEAR) %>%
    group_modify(~ {
      x <- .x$VALUES
      if (length(x) < 3 || length(unique(x)) < 2)
        return(data.frame(sens_trend = NA_real_, se_trend = NA_real_,
                          ci_low = NA_real_, ci_high = NA_real_, p_trend = NA_real_))
      ss <- trend::sens.slope(x, conf.level = 0.95)
      ci <- as.numeric(ss$conf.int)
      data.frame(sens_trend = as.numeric(ss$estimates),
                se_trend   = (ci[2] - ci[1]) / (2 * 1.96),
                ci_low = ci[1], ci_high = ci[2], p_trend = as.numeric(ss$p.value))
    }) %>% ungroup()

  sens_comparison <- rain_per_station %>%
    left_join(sens_trend_df, by = "ST_CODE") %>%
    mutate(diff_sens  = sens_mkttest - sens_trend,
           r2_methods = cor(sens_mkttest, sens_trend, use = "complete.obs")^2) %>%
    arrange(desc(se_trend))

  slp_uncertainty <- table_final %>%
    filter(!is.na(mb_area)) %>%
    group_by(st_code, mb_class) %>% arrange(record_year) %>%
    group_modify(~ {
      x <- .x$mb_area
      if (length(x) < 3 || length(unique(x)) < 2)
        return(data.frame(slope = NA_real_, se_slope = NA_real_, ci_low = NA_real_,
                          ci_high = NA_real_, p_value = NA_real_, n_obs = length(x)))
      ss <- trend::sens.slope(x, conf.level = 0.95)
      ci <- as.numeric(ss$conf.int)
      data.frame(slope = as.numeric(ss$estimates),
                se_slope = (ci[2] - ci[1]) / (2 * 1.96),
                ci_low = ci[1], ci_high = ci[2],
                p_value = as.numeric(ss$p.value), n_obs = length(x))
    }) %>% ungroup() %>% mutate(se_rel = se_slope / abs(slope))

  slp_summary <- slp_uncertainty %>%
    group_by(mb_class) %>%
    summarise(n_stations = n(),
              slope_mean = mean(slope, na.rm = TRUE),
              se_median  = median(se_slope, na.rm = TRUE),
              se_rel_median = median(se_rel, na.rm = TRUE),
              n_significant = sum(p_value < 0.05, na.rm = TRUE),
              .groups = "drop")

  # ---------- Correlations ----------
  temporal_var <- table_final %>%
    filter(mb_class %in% c("Natural Impact","Temporary Crops Impact",
                           "Pasture Impact","Non Vegetated Areas Impact")) %>%
    group_by(st_code, mb_class) %>%
    summarise(mean_area = mean(mb_area, na.rm = TRUE),
              sd_area   = sd(mb_area, na.rm = TRUE),
              cv_area   = sd_area / mean_area, .groups = "drop") %>%
    filter(!is.na(cv_area), is.finite(cv_area)) %>%
    pivot_wider(id_cols = st_code, names_from = mb_class,
                values_from = cv_area, names_prefix = "cv_")
  colnames(temporal_var) <- sanitize_names(colnames(temporal_var))

  cor_base <- wide_base %>% left_join(temporal_var, by = "st_code")

  det_wide <- table_final %>%
    dplyr::filter(!is.na(mb_area)) %>%
    dplyr::group_by(st_code, mb_class) %>%
    dplyr::summarise(mean_area = mean(mb_area, na.rm = TRUE),
                    sd_area   = sd(mb_area,   na.rm = TRUE),
                    .groups = "drop") %>%
    dplyr::mutate(cv_area = dplyr::if_else(mean_area > 0, sd_area / mean_area, NA_real_)) %>%
    dplyr::filter(!is.na(cv_area), is.finite(cv_area)) %>%
    tidyr::pivot_wider(id_cols = st_code, names_from = mb_class,
                      values_from = cv_area, names_prefix = "det_") %>%
    { colnames(.) <- sanitize_names(colnames(.)); . }

  # Merge with the correlation base (mc_* and cv_* are already there)
  cor_base <- cor_base %>% dplyr::left_join(det_wide, by = "st_code")

  cat("\n>>> det_* columns now available:\n  ",
      paste(grep("^det_", colnames(cor_base), value = TRUE), collapse = ", "), "\n")

  # ---------------------------------------------------------------
  # Correlation matrices: every stability metric against every Sen's slope.
  # Three families, all written to ONE Excel workbook with three sheets:
  #   - mc_vs_slp : macroclass turnover (mc_*)   vs every _slp
  #   - cv_vs_slp : temporal CV of Impact classes (cv_*) vs every _slp
  #   - det_vs_slp: fine-class turnover (det_*)  vs every _slp
  # ---------------------------------------------------------------
  filter_constant <- function(df, cols) {
    keep <- vapply(cols, function(v) {
      s <- sd(df[[v]], na.rm = TRUE)
      is.finite(s) && s > 0
    }, logical(1))
    dropped <- cols[!keep]
    if (length(dropped)) {
      cat(">>> Dropping constant columns (sd = 0 or all-NA): ",
          paste(dropped, collapse = ", "), "\n")
    }
    cols[keep]
  }

  stability_cols <- filter_constant(cor_base, grep("^mc_",  colnames(cor_base), value = TRUE))
  cv_cols        <- filter_constant(cor_base, grep("^cv_",  colnames(cor_base), value = TRUE))
  det_cols       <- filter_constant(cor_base, grep("^det_", colnames(cor_base), value = TRUE))
  slope_cols     <- filter_constant(cor_base, grep("_slp$", colnames(cor_base), value = TRUE))
  
  cat("\n>>> mc_  columns:", paste(stability_cols, collapse = ", "), "\n")
  cat(">>> cv_  columns:", paste(cv_cols,        collapse = ", "), "\n")
  cat(">>> det_ columns:", paste(det_cols,       collapse = ", "), "\n")
  cat(">>> _slp columns:", paste(slope_cols,     collapse = ", "), "\n")

  cor_pair <- function(x, y) {
    ok <- !is.na(x) & !is.na(y)
    if (sum(ok) < 5) return(list(pearson_r = NA_real_, pearson_p = NA_real_,
                                spearman_rho = NA_real_, spearman_p = NA_real_,
                                n = sum(ok)))
    ct <- cor.test(x[ok], y[ok], method = "pearson")
    cs <- suppressWarnings(cor.test(x[ok], y[ok], method = "spearman", exact = FALSE))
    list(pearson_r    = unname(ct$estimate),
        pearson_p    = ct$p.value,
        spearman_rho = unname(cs$estimate),
        spearman_p   = cs$p.value,
        n            = sum(ok))
  }

  cor_matrix <- function(df, metric_cols, slope_cols) {
    do.call(rbind, lapply(metric_cols, function(mv) {
      do.call(rbind, lapply(slope_cols, function(slp) {
        cp <- cor_pair(df[[mv]], df[[slp]])
        if (cp$n < 5) return(NULL)
        d <- df[!is.na(df[[mv]]) & !is.na(df[[slp]]), ]
        r2 <- summary(lm(reformulate(mv, response = slp), data = d))$r.squared
        data.frame(metric_var = mv, slope_var = slp, n = cp$n,
                  pearson_r    = cp$pearson_r,    pearson_p    = cp$pearson_p,
                  spearman_rho = cp$spearman_rho, spearman_p   = cp$spearman_p,
                  R2 = r2)
      }))
    }))
  }

  cor_mc  <- cor_matrix(cor_base, stability_cols, slope_cols)
  cor_cv  <- cor_matrix(cor_base, cv_cols,        slope_cols)
  cor_det <- cor_matrix(cor_base, det_cols,       slope_cols)

  # Combined "significant" view across all three families
  cor_all <- dplyr::bind_rows(
    dplyr::mutate(cor_mc,  family = "mc"),
    dplyr::mutate(cor_cv,  family = "cv"),
    dplyr::mutate(cor_det, family = "det")) %>%
    dplyr::filter(abs(pearson_r) >= 0.3 | pearson_p < 0.05) %>%
    dplyr::arrange(dplyr::desc(abs(pearson_r)))

  # One Excel, four sheets
  wb <- createWorkbook()
  addWorksheet(wb, "mc_vs_slp");  writeData(wb, "mc_vs_slp",  cor_mc)
  addWorksheet(wb, "cv_vs_slp");  writeData(wb, "cv_vs_slp",  cor_cv)
  addWorksheet(wb, "det_vs_slp"); writeData(wb, "det_vs_slp", cor_det)
  addWorksheet(wb, "significant");writeData(wb, "significant", cor_all)
  saveWorkbook(wb,
              file.path(dirs$corr,
                        paste0("05_Stability_vs_slope_", buffer_label, ".xlsx")),
              overwrite = TRUE)

  cat("\n>>> Wrote 05_Stability_vs_slope_", buffer_label, ".xlsx with sheets: ",
      "mc_vs_slp, cv_vs_slp, det_vs_slp, significant\n", sep = "")

  # ---------- Export ----------
  save_xlsx(wide_base,     dirs$data, "01_Base_use_rain_all_slp")
  save_xlsx(abbrev_table,  dirs$data, "01_Class_abbreviations")

  save_xlsx(model_summary,       dirs$macro, "02_Summary_Macro_vs_Fine")
  save_xlsx(macro_paths,         dirs$macro, "02_Coef_Macro")
  save_xlsx(macro_covs,          dirs$macro, "02_Covariances_Macro")
  save_xlsx(macro_fit_indices,   dirs$macro, "02_Fit_Indices_Macro")
  save_xlsx(macro_vif,           dirs$macro, "02_VIF_Macro")
  save_xlsx(moran_macro_sens,    dirs$macro, "02_Moran_sensitivity_k_Macro")

  save_xlsx(fine_paths,          dirs$fine, "03_Coef_Fine")
  save_xlsx(fine_covs,           dirs$fine, "03_Covariances_Fine")
  save_xlsx(fine_fit_indices,    dirs$fine, "03_Fit_Indices_Fine")
  save_xlsx(fine_vif,            dirs$fine, "03_VIF_Fine")
  save_xlsx(moran_fine_sens,     dirs$fine, "03_Moran_sensitivity_k_Fine")

  save_xlsx(sens_comparison,     dirs$sens, "04_mkttest_vs_sens_slope")
  save_xlsx(slp_uncertainty,     dirs$sens, "04_Macroclass_slp_uncertainty")
  save_xlsx(slp_summary,         dirs$sens, "04_Macroclass_slp_summary")

  # ---------- Text logs ----------
  writeLines(c(
    "==================================================================",
    paste0("ARCHITECTURES — MACRO + FINE | Buffer: ", buffer_label),
    paste0("Generated: ", Sys.time()),
    "==================================================================", "",
    paste0("==================== MACRO MODEL [", macro_arch$origin, "] ===================="),
    mod_macro, "",
    paste0("==================== FINE MODEL [", fine_arch$origin, "] ===================="),
    mod_fine, "",
    "==================================================================",
    "Notes:",
    "  - No PCNM, no MEM, no variance partitioning.",
    "  - Moran's I is a residual diagnostic; it does not enter the model.",
    "  - All computed _slp columns (macro and fine) are available;",
    "    the manual string selects which enter the FINE model.",
    "=================================================================="
  ), file.path(dirs$summary, paste0("ARCHITECTURES_", buffer_label, ".txt")))

  fmt <- function(x, d = 4) formatC(x, format = "f", digits = d)
  writeLines(c(
    "==================================================================",
    paste0("SUMMARY — MACRO + FINE | Buffer: ", buffer_label),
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
    "=================================================================="
  ), file.path(dirs$summary, paste0("GENERAL_SUMMARY_", buffer_label, ".txt")))

  cat("=== Done:", out_dir, "===\n")

  # ---------- Return everything for the consolidated .rds ----------
  list(
    buffer = buffer_label,
    data = wide_base,
    abbreviations = abbrev_table,
    macro = list(paths = macro_paths, covariances = macro_covs,
                 fit = macro_fit_indices, r2 = macro_r2_df, vif = macro_vif,
                 moran = moran_macro, moran_sensitivity = moran_macro_sens,
                 architecture = macro_arch),
    fine = list(paths = fine_paths, covariances = fine_covs,
                fit = fine_fit_indices, r2 = fine_r2_df, vif = fine_vif,
                moran = moran_fine, moran_sensitivity = moran_fine_sens,
                architecture = fine_arch),
    model_summary = model_summary,
    sen_comparison = sens_comparison,
    slp_uncertainty = slp_uncertainty,
    slp_summary = slp_summary,
    correlations = list(
      mc_vs_slp   = cor_mc,
      cv_vs_slp   = cor_cv,
      det_vs_slp  = cor_det,
      significant = cor_all
    )
  )
}

# ---------------- Run all buffers ----------------
results_all <- list()
for (buf in names(buffer_config)) {
  results_all[[buf]] <- run_pipeline(
    buffer_label = buf,
    landuse_csv  = buffer_config[[buf]]$landuse,
    stability_csv= buffer_config[[buf]]$stability,
    sep = ';'
  )
}

saveRDS(results_all, file.path(results_root, "SEM_results_all_buffers.rds"))
cat("\n=== All buffers finished. Consolidated file: ",
    file.path(results_root, "SEM_results_all_buffers.rds"), "===\n")

# ================================================================
# POST-PROCESSING: multiple-testing correction, Wald tests, buffer overlap
# ================================================================
library(dplyr); library(openxlsx); library(sf); library(purrr)

# ---------- Families of tests: FDR and Bonferroni ----------
all_paths_macro <- purrr::map_dfr(results_all, ~ .x$macro$paths)
all_paths_fine  <- purrr::map_dfr(results_all, ~ .x$fine$paths)

family_macro <- all_paths_macro %>%
  filter(lhs == "slope_rain") %>%
  mutate(p_fdr  = p.adjust(pvalue, method = "fdr"),
         p_bonf = p.adjust(pvalue, method = "bonferroni"))
write.xlsx(family_macro, file.path(results_root, "Test_family_MACRO_corrected.xlsx"))

family_fine <- all_paths_fine %>%
  filter(lhs == "slope_rain") %>%
  mutate(p_fdr  = p.adjust(pvalue, method = "fdr"),
         p_bonf = p.adjust(pvalue, method = "bonferroni"))
write.xlsx(family_fine, file.path(results_root, "Test_family_FINE_corrected.xlsx"))

cat("\n--- MACRO: significant paths ---\n")
print(family_macro %>% summarise(
  sig_raw = sum(pvalue < 0.05), sig_fdr = sum(p_fdr < 0.05), sig_bonf = sum(p_bonf < 0.05)))

cat("\n--- FINE: significant paths ---\n")
print(family_fine %>% summarise(
  sig_raw = sum(pvalue < 0.05), sig_fdr = sum(p_fdr < 0.05), sig_bonf = sum(p_bonf < 0.05)))

# ---------- Wald test: coefficient equality across buffers ----------
wald_pairwise <- function(df) {
  pairs <- combn(unique(df$buffer), 2, simplify = FALSE)
  do.call(rbind, lapply(pairs, function(p) {
    l1 <- df %>% filter(buffer == p[1]); l2 <- df %>% filter(buffer == p[2])
    if (nrow(l1) == 0 || nrow(l2) == 0) return(NULL)
    z  <- (l1$est - l2$est) / sqrt(l1$se^2 + l2$se^2)
    data.frame(buffer_1 = p[1], buffer_2 = p[2],
               est_1 = l1$est, est_2 = l1$est, z = z,
               p_value = 2 * pnorm(-abs(z)))
  }))
}

macro_vars <- unique(all_paths_macro$rhs[all_paths_macro$lhs == "slope_rain"])
wald_macro_all <- map_dfr(macro_vars, function(v) {
  d <- all_paths_macro %>% filter(lhs == "slope_rain", rhs == v) %>%
    select(buffer, est, se, pvalue)
  res <- wald_pairwise(d); if (!is.null(res)) res$variable <- v
  res
})
write.xlsx(wald_macro_all, file.path(results_root, "Wald_MACRO_all_classes.xlsx"))

fine_vars <- unique(all_paths_fine$rhs[all_paths_fine$lhs == "slope_rain"])
wald_fine_all <- map_dfr(fine_vars, function(v) {
  d <- all_paths_fine %>% filter(lhs == "slope_rain", rhs == v) %>%
    select(buffer, est, se, pvalue)
  if (length(unique(d$buffer)) < 2) return(NULL)
  res <- wald_pairwise(d); if (!is.null(res)) res$variable <- v
  res
})
write.xlsx(wald_fine_all, file.path(results_root, "Wald_FINE_all_classes.xlsx"))

# ---------- Physical overlap between neighbouring buffers ----------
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