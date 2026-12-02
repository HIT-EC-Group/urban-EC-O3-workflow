# =============================================================================
# Module A (paper): ACE separation + OVB decomposition + REddyProc input builder
#
# This script performs:
# 1) Data merge (REddyProc output + EddyPro turbulence drivers)
# 2) Footprint land-cover fractions (compute with optional cache; code1-style: 1,2,4,8)
# 3) Method D (Eq. 1): differential regression, NEE ~ fpU
# 4) Method E (Eq. 2): environment-controlled regression (day/night)
# 5) Tier 5 OVB decomposition (Eq. S5): Table S5 (day/night)
# 6) Build ACE-corrected REddyProc input files (D/E/F2) + ORIGINAL
#
# NOT performed here:
# - Re-running REddyProc on corrected inputs
# - Generating Table 1 (annual carbon budget after re-processing)
#
# Outputs (core):
# - out_dir/reddyproc_input_ACE_D_differential.csv
# - out_dir/reddyproc_input_ACE_E_env_controlled.csv
# - out_dir/reddyproc_input_ACE_F2_night_gamma_24h.csv
# - out_dir/REddyProc_results/reddyproc_input_ORIGINAL.csv
# - out_dir/tables/Table_S5_OVB_day.csv
# - out_dir/tables/Table_S5_OVB_night.csv
# - out_dir/intermediate/footprint_fractions_cache_code1style.rds (optional)
# - out_dir/moduleA_pre_reddyproc_state.rds
# - out_dir/tables/ModuleA_run_metadata.(txt|csv)
# =============================================================================

rm(list = ls())
gc()

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(lubridate)
  library(terra)
  library(REddyProc)
})

# -----------------------------------------------------------------------------
# 0) CONFIG (repo-level)
# -----------------------------------------------------------------------------
# Expected: scripts/00_workflow_config.R defines a list named `cfg`
# with paths and key parameters.
source(file.path(getwd(), "scripts", "00_workflow_config.R"))

setwd(cfg$workdir)

if (!dir.exists(cfg$out_dir)) dir.create(cfg$out_dir, recursive = TRUE)
dir.create(file.path(cfg$out_dir, "tables"), showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(cfg$out_dir, "intermediate"), showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(cfg$out_dir, "REddyProc_results"), showWarnings = FALSE, recursive = TRUE)

conv <- 12e-6 * 1800  # umol m-2 s-1 -> gC per half-hour

# -----------------------------------------------------------------------------
# Reproducibility guardrails (deterministic RNG + single-thread hints)
# -----------------------------------------------------------------------------
suppressWarnings({
  do.call(RNGkind, as.list(c(
    kind = "Mersenne-Twister",
    normal.kind = "Inversion",
    sample.kind = "Rejection"
  )))
})
set.seed(cfg$seed)

Sys.setenv(
  OMP_NUM_THREADS = "1",
  MKL_NUM_THREADS = "1",
  OPENBLAS_NUM_THREADS = "1",
  VECLIB_MAXIMUM_THREADS = "1",
  NUMEXPR_NUM_THREADS = "1"
)
options(mc.cores = 1)

# -----------------------------------------------------------------------------
# Metadata logging (lightweight, no extra packages)
# -----------------------------------------------------------------------------
meta_kv <- data.frame(
  key = character(),
  value = character(),
  stringsAsFactors = FALSE
)
meta_add <- function(k, v) {
  meta_kv <<- rbind(meta_kv, data.frame(key = k, value = as.character(v), stringsAsFactors = FALSE))
}

meta_add("timestamp", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"))
meta_add("script", "01_ModuleA_prepare_ACE_inputs_and_OVB.R")
meta_add("seed", cfg$seed)
meta_add("RNGkind", paste(RNGkind(), collapse = " / "))
meta_add("workdir", cfg$workdir)
meta_add("out_dir", cfg$out_dir)

git_commit <- tryCatch(system("git rev-parse HEAD", intern = TRUE), error = function(e) NA)
if (length(git_commit) == 1 && !is.na(git_commit)) meta_add("git_commit", git_commit)

for (nm in c("f_landuse","f_flux","f_eddy","f_raw",
             "zm","z0","domain_size","dx_grid",
             "Rg_day_threshold","wake_min","wake_max",
             "nee_outlier_abs","use_fp_cache","recompute_fp")) {
  if (!is.null(cfg[[nm]])) meta_add(paste0("cfg.", nm), cfg[[nm]])
}

# -----------------------------------------------------------------------------
# STEP 1) Load and merge data
# -----------------------------------------------------------------------------
cat("== STEP 1: Load & merge data ==\n")

landuse_ft <- terra::rast(cfg$f_landuse)
flux_data  <- read.csv(cfg$f_flux, header = TRUE)
eddy_data  <- read.csv(cfg$f_eddy, header = TRUE, na.strings = c("-9999","NaN","","NA"))
raw_input  <- read.csv(cfg$f_raw,  header = TRUE)

stopifnot(all(c("Year","DoY","Hour") %in% names(flux_data)))
stopifnot(all(c("date","time") %in% names(eddy_data)))
stopifnot(all(c("Year","DoY","Hour","NEE","Rg","Tair","rH","VPD","WS","WD","Ustar","LE","H") %in% names(raw_input)))

flux_data$DateTime <- as.POSIXct(
  paste0(flux_data$Year, "-01-01"),
  format = "%Y-%m-%d", tz = "Asia/Shanghai"
) + (flux_data$DoY - 1) * 86400 + flux_data$Hour * 3600

eddy_data$DateTime <- as.POSIXct(
  paste(eddy_data$date, eddy_data$time),
  format = "%Y/%m/%d %H:%M:%S", tz = "Asia/Shanghai"
)

eddy_subset <- eddy_data %>%
  dplyr::select(
    DateTime,
    wind_speed_eddy = wind_speed,
    wind_dir_eddy   = wind_dir,
    ustar_eddy      = u.,
    L_eddy          = L,
    v_var_eddy      = v_var,
    H_eddy          = H
  ) %>%
  dplyr::distinct(DateTime, .keep_all = TRUE)

combined_data <- flux_data %>%
  dplyr::left_join(eddy_subset, by = "DateTime") %>%
  dplyr::mutate(
    wind_speed  = dplyr::coalesce(wind_speed_eddy, WS),
    wind_dir    = dplyr::coalesce(wind_dir_eddy,   WD),
    ustar       = dplyr::coalesce(ustar_eddy,      Ustar),
    L           = dplyr::coalesce(L_eddy, as.numeric(NA)),
    v_var       = dplyr::coalesce(v_var_eddy, as.numeric(NA)),
    sigmav      = sqrt(abs(v_var)),
    hour_of_day = Hour,
    month       = lubridate::month(DateTime),
    season      = dplyr::case_when(
      month %in% c(12,1,2)  ~ "DJF",
      month %in% c(3,4,5)   ~ "MAM",
      month %in% c(6,7,8)   ~ "JJA",
      month %in% c(9,10,11) ~ "SON",
      TRUE ~ NA_character_
    ),
    is_day  = Rg > cfg$Rg_day_threshold,
    is_wake = (!is.na(wind_dir)) & wind_dir >= cfg$wake_min & wind_dir < cfg$wake_max
  ) %>%
  dplyr::arrange(DateTime)

estimate_pbl_height <- function(H, ustar, L, hour) {
  if (is.na(H) || is.na(ustar) || is.na(L) || ustar <= 0) return(1000)
  if (abs(L) > 1) {
    f <- 1e-4
    zeta <- 10 / L
    if (zeta < 0) {
      h <- 0.3 * ustar / f
      h <- min(max(h, 200), 3000)
      if (hour >= 6 && hour <= 18) {
        h <- h * (0.3 + 0.7 * sin((hour - 6) / 12 * pi))
      } else {
        h <- 200
      }
    } else {
      h <- 0.4 * sqrt(abs(ustar * L / f))
      h <- min(max(h, 50), 500)
    }
  } else {
    h <- 800
  }
  h
}

combined_data$h <- mapply(
  estimate_pbl_height,
  combined_data$H_eddy, combined_data$ustar, combined_data$L, combined_data$hour_of_day
)

# -----------------------------------------------------------------------------
# STEP 2) Footprint fractions (compute with optional cache; code1-style 1/2/4/8)
# -----------------------------------------------------------------------------
cat("== STEP 2: Footprint fractions (compute with cache) ==\n")

lu_codes <- c(1, 2, 4, 8)
lu_names <- c("Cropland", "Forest", "Grassland", "Urban")

x_grid <- seq(-cfg$domain_size, cfg$domain_size, by = cfg$dx_grid)
y_grid <- seq(-cfg$domain_size, cfg$domain_size, by = cfg$dx_grid)
nx <- length(x_grid)
ny <- length(y_grid)

if (terra::ncell(landuse_ft) != nx * ny) {
  stop(sprintf(
    "landuse tif ncell=%d != nx*ny=%d. Align raster to grid (±%dm, %dm).",
    terra::ncell(landuse_ft), nx * ny, cfg$domain_size, cfg$dx_grid
  ))
}
lu_matrix <- matrix(terra::values(landuse_ft)[, 1], nrow = ny, ncol = nx, byrow = TRUE)

calc_footprint_FFP <- function(zm, z0, umean, h, ol, sigmav, ustar, wind_dir,
                               x_grid, y_grid) {
  if (any(is.na(c(zm, z0, ustar, ol, sigmav, umean, wind_dir)))) return(NULL)
  if (zm <= 0 || z0 <= 0 || ustar <= 0.1 || abs(ol) < 1 || sigmav <= 0 || umean <= 0) return(NULL)
  if (is.na(h) || h <= zm) h <- 1000
  
  zeta <- max(min(zm / ol, 1), -15.5)
  a <- 1.4524; b <- -1.9914; c_p <- 1.4622; d_p <- 0.1359
  
  if (zeta >= 0) {
    psi_m <- -5.3 * zeta
  } else {
    x <- (1 - 16 * zeta)^0.25
    psi_m <- log((1 + x^2) / 2) + 2 * log((1 + x) / 2) - 2 * atan(x) + pi / 2
  }
  
  us <- ustar / 0.4 * (log(zm / z0) - psi_m)
  if (us <= 0) us <- umean
  
  nx <- length(x_grid); ny <- length(y_grid)
  dx <- abs(x_grid[2] - x_grid[1])
  
  x_pos <- x_grid[x_grid > 0]
  if (length(x_pos) == 0) return(NULL)
  
  xstar <- x_pos * ustar / (us * zm)
  f_x <- a * (xstar - d_p)^b * exp(-c_p / (xstar - d_p))
  f_x[xstar <= d_p] <- 0
  f_x[is.na(f_x) | is.infinite(f_x)] <- 0
  if (sum(f_x) == 0) return(NULL)
  f_x <- f_x / (sum(f_x) * dx)
  
  sigma_y <- sigmav * x_pos / us
  sigma_y[sigma_y <= 0] <- 1
  
  f_2d <- matrix(0, ny, nx)
  for (i in seq_along(x_pos)) {
    xi <- x_pos[i]
    ix <- which.min(abs(x_grid - xi))
    if (f_x[i] > 1e-10) {
      f_2d[, ix] <- f_2d[, ix] +
        f_x[i] * exp(-0.5 * (y_grid / sigma_y[i])^2) / (sqrt(2 * pi) * sigma_y[i])
    }
  }
  
  total <- sum(f_2d) * dx * dx
  if (total > 0) f_2d <- f_2d / total
  
  theta <- (270 - wind_dir) * pi / 180
  f_rot <- matrix(0, ny, nx)
  xc <- (nx + 1) / 2
  yc <- (ny + 1) / 2
  ct <- cos(theta); st <- sin(theta)
  
  for (i in 1:nx) for (j in 1:ny) {
    xr <- i - xc; yr <- j - yc
    xo <- round(xr * ct + yr * st + xc)
    yo <- round(-xr * st + yr * ct + yc)
    if (xo >= 1 && xo <= nx && yo >= 1 && yo <= ny) f_rot[j, i] <- f_2d[yo, xo]
  }
  
  f_rot
}

valid_data <- combined_data %>%
  dplyr::filter(
    !is.na(wind_speed) & wind_speed > 0.5,
    !is.na(wind_dir) & wind_dir >= 0 & wind_dir <= 360,
    !is.na(ustar) & ustar > 0.1,
    !is.na(L) & abs(L) > 1,
    !is.na(sigmav) & sigmav > 0,
    !is.na(h) & h > cfg$zm,
    !is.na(NEE_U50_f),
    !is_wake
  ) %>%
  dplyr::arrange(DateTime)

cat(sprintf("valid_data n = %d\n", nrow(valid_data)))

cache_file <- cfg$fp_cache_file
use_cache <- isTRUE(cfg$use_fp_cache) && file.exists(cache_file) && !isTRUE(cfg$recompute_fp)

if (use_cache) {
  cat("Loading footprint cache:\n  ", normalizePath(cache_file), "\n", sep = "")
  fp_cache <- readRDS(cache_file)
  
  if (!("fp_fractions" %in% names(fp_cache))) stop("Cache object does not contain `fp_fractions`.")
  fp_fractions <- fp_cache$fp_fractions
  
  if (nrow(fp_fractions) != nrow(valid_data)) {
    stop(sprintf("Cache row mismatch: cache=%d, valid_data=%d",
                 nrow(fp_fractions), nrow(valid_data)))
  }
  
  if ("DateTime" %in% names(fp_cache)) {
    if (!all(as.character(fp_cache$DateTime) == as.character(valid_data$DateTime))) {
      stop("Cache DateTime order mismatch. Delete cache and recompute with identical filters.")
    }
  }
  
  expected_cols <- c("fp_Cropland", "fp_Forest", "fp_Grassland", "fp_Urban")
  if (is.null(colnames(fp_fractions)) || !all(expected_cols %in% colnames(fp_fractions))) {
    if (ncol(fp_fractions) == 4) {
      colnames(fp_fractions) <- expected_cols
    } else {
      stop("Cache column structure is not compatible with code1-style footprint fractions.")
    }
  }
  
} else {
  cat("Computing footprint fractions (slow)...\n")
  
  n_obs <- nrow(valid_data)
  fp_fractions <- matrix(0, nrow = n_obs, ncol = length(lu_codes))
  colnames(fp_fractions) <- paste0("fp_", lu_names)
  
  pb <- utils::txtProgressBar(min = 0, max = n_obs, style = 3)
  for (i in 1:n_obs) {
    row <- valid_data[i, ]
    
    fp <- calc_footprint_FFP(
      cfg$zm, cfg$z0,
      row$wind_speed, row$h, row$L,
      row$sigmav, row$ustar, row$wind_dir,
      x_grid, y_grid
    )
    
    if (!is.null(fp)) {
      for (j in seq_along(lu_codes)) {
        mask <- (lu_matrix == lu_codes[j])
        mask[is.na(mask)] <- FALSE
        fp_fractions[i, j] <- sum(fp[mask], na.rm = TRUE)
      }
      s <- sum(fp_fractions[i, ])
      if (s > 0) fp_fractions[i, ] <- fp_fractions[i, ] / s
    }
    
    utils::setTxtProgressBar(pb, i)
  }
  close(pb)
  
  if (isTRUE(cfg$use_fp_cache)) {
    saveRDS(list(fp_fractions = fp_fractions, DateTime = valid_data$DateTime), cache_file)
    cat("Saved footprint cache:\n  ", normalizePath(cache_file), "\n", sep = "")
  }
}

valid_data <- dplyr::bind_cols(valid_data, as.data.frame(fp_fractions)) %>%
  dplyr::mutate(
    fp_U = .data[["fp_Urban"]],
    fp_V = .data[["fp_Cropland"]] + .data[["fp_Forest"]] + .data[["fp_Grassland"]]
  )

reg_data <- valid_data %>%
  dplyr::filter(
    rowSums(as.matrix(fp_fractions)) > 0.5,
    abs(NEE_U50_f) <= cfg$nee_outlier_abs
  )

cat(sprintf("reg_data n = %d (day=%d, night=%d)\n",
            nrow(reg_data), sum(reg_data$is_day), sum(!reg_data$is_day)))

mean_fpU <- mean(reg_data$fp_U, na.rm = TRUE)
sd_fpU   <- sd(reg_data$fp_U, na.rm = TRUE)
cat(sprintf("mean fp_U = %.4f (sd=%.4f)\n", mean_fpU, sd_fpU))

# -----------------------------------------------------------------------------
# STEP 3) Method D (Eq. 1) and Method E (Eq. 2) regressions
# -----------------------------------------------------------------------------
cat("== STEP 3: Regressions (Method D/E) ==\n")

mod_D_day   <- stats::lm(NEE_U50_f ~ fp_U, data = dplyr::filter(reg_data, is_day))
mod_D_night <- stats::lm(NEE_U50_f ~ fp_U, data = dplyr::filter(reg_data, !is_day))

delta_day   <- stats::coef(mod_D_day)[["fp_U"]]
delta_night <- stats::coef(mod_D_night)[["fp_U"]]

# Method E subsets
day_sub   <- reg_data %>% dplyr::filter(is_day,  !is.na(Rg),  !is.na(Tair))
night_sub <- reg_data %>% dplyr::filter(!is_day, !is.na(Tair))

# ---- FIX 1: define aliases to avoid "day_data not found" in later code ----
day_data   <- day_sub
night_data <- night_sub
# -------------------------------------------------------------------------

mod_E_day   <- stats::lm(NEE_U50_f ~ Rg + I(Rg^2) + Tair + fp_U, data = day_data)
mod_E_night <- stats::lm(NEE_U50_f ~ Tair + I(Tair^2) + fp_U, data = night_data)

gamma_day   <- stats::coef(mod_E_day)[["fp_U"]]
gamma_night <- stats::coef(mod_E_night)[["fp_U"]]

cat(sprintf("delta_day=%.6f | delta_night=%.6f\n", delta_day, delta_night))
cat(sprintf("gamma_day=%.6f | gamma_night=%.6f\n", gamma_day, gamma_night))

# -----------------------------------------------------------------------------
# STEP 3b) Tier 5 OVB decomposition (Eq. S5) -> Table S5 (day/night)
# -----------------------------------------------------------------------------
cat("== STEP 3b: OVB decomposition (Eq. S5) ==\n")

ovb_table <- function(short_mod, long_mod, dat, omitted_vars, period_label) {
  
  # ---- FIX 2: take slope by name (stable) ----
  delta <- stats::coef(short_mod)[["fp_U"]]
  gamma <- stats::coef(long_mod)[["fp_U"]]
  # -------------------------------------------
  
  obs_bias <- delta - gamma
  
  rows <- lapply(omitted_vars, function(v) {
    beta <- stats::coef(long_mod)[[v]]
    se_beta <- summary(long_mod)$coefficients[v, "Std. Error"]
    
    aux <- stats::lm(stats::as.formula(paste0(v, " ~ fp_U")), data = dat)
    pi <- stats::coef(aux)[["fp_U"]]
    r2_aux <- summary(aux)$r.squared
    
    data.frame(
      Period = period_label,
      Variable = v,
      Beta = beta,
      SE_Beta = se_beta,
      Pi = pi,
      R2_aux = r2_aux,
      Contribution = beta * pi,
      stringsAsFactors = FALSE
    )
  }) %>% dplyr::bind_rows()
  
  total <- sum(rows$Contribution, na.rm = TRUE)
  explained <- if (isTRUE(all.equal(obs_bias, 0))) NA_real_ else 100 * total / obs_bias
  
  dplyr::bind_rows(
    rows,
    data.frame(Period = period_label, Variable = "Total",
               Beta = NA, SE_Beta = NA, Pi = NA, R2_aux = NA, Contribution = total),
    data.frame(Period = period_label, Variable = "Observed(delta-gamma)",
               Beta = NA, SE_Beta = NA, Pi = NA, R2_aux = NA, Contribution = obs_bias),
    data.frame(Period = period_label, Variable = "Explained(%)",
               Beta = NA, SE_Beta = NA, Pi = NA, R2_aux = NA, Contribution = explained)
  )
}

tbl_ovb_day <- ovb_table(
  short_mod = mod_D_day,
  long_mod  = mod_E_day,
  dat = day_data,
  omitted_vars = c("Rg", "I(Rg^2)", "Tair"),
  period_label = "Day"
)

tbl_ovb_night <- ovb_table(
  short_mod = mod_D_night,
  long_mod  = mod_E_night,
  dat = night_data,
  omitted_vars = c("Tair", "I(Tair^2)"),
  period_label = "Night"
)

write.csv(tbl_ovb_day, file.path(cfg$out_dir, "tables", "Table_S5_OVB_day.csv"), row.names = FALSE)
write.csv(tbl_ovb_night, file.path(cfg$out_dir, "tables", "Table_S5_OVB_night.csv"), row.names = FALSE)

# -----------------------------------------------------------------------------
# STEP 4) Build REddyProc inputs: D / E / F2 + ORIGINAL
# -----------------------------------------------------------------------------
cat("== STEP 4: Generate ACE-corrected REddyProc inputs ==\n")

raw_input[raw_input == -9999] <- NA
raw_input[raw_input == -6999] <- NA

raw_input$sDateTime <- as.POSIXct(
  paste0(raw_input$Year, "-01-01"), format = "%Y-%m-%d", tz = "Asia/Shanghai"
) + (raw_input$DoY - 1) * 86400 + raw_input$Hour * 3600

raw_input$is_day_raw <- raw_input$Rg > cfg$Rg_day_threshold

fp_lookup <- reg_data %>%
  dplyr::select(DateTime, fp_U) %>%
  dplyr::distinct(DateTime, .keep_all = TRUE)

raw_input <- raw_input %>%
  dplyr::left_join(fp_lookup, by = c("sDateTime" = "DateTime"))

raw_input$fp_U[is.na(raw_input$fp_U)] <- mean_fpU

save_method_input <- function(tag, day_coef, night_coef) {
  ace <- ifelse(raw_input$is_day_raw,
                day_coef * raw_input$fp_U,
                night_coef * raw_input$fp_U)
  nee <- raw_input$NEE - ace
  
  out <- raw_input %>%
    dplyr::transmute(
      sDateTime, Year, DoY, Hour,
      NEE = nee,
      NEE_original = NEE,
      ACE_applied = ace,
      LE, H, Rg, Tair, rH, VPD, WS, WD, Ustar
    ) %>%
    dplyr::arrange(sDateTime)
  
  f <- file.path(cfg$out_dir, sprintf("reddyproc_input_ACE_%s.csv", tag))
  write.csv(out, f, row.names = FALSE)
  f
}

file_D  <- save_method_input("D_differential",     day_coef = delta_day,   night_coef = delta_night)
file_E  <- save_method_input("E_env_controlled",   day_coef = gamma_day,   night_coef = gamma_night)
file_F2 <- save_method_input("F2_night_gamma_24h", day_coef = gamma_night, night_coef = gamma_night)

orig_file <- file.path(cfg$out_dir, "REddyProc_results", "reddyproc_input_ORIGINAL.csv")

raw_orig <- raw_input %>%
  dplyr::transmute(
    sDateTime, Year, DoY, Hour,
    NEE = NEE,
    NEE_original = NEE,
    ACE_applied = 0,
    LE, H, Rg, Tair, rH, VPD, WS, WD, Ustar
  ) %>%
  dplyr::arrange(sDateTime)

write.csv(raw_orig, orig_file, row.names = FALSE)

# -----------------------------------------------------------------------------
# STEP 5) Save state for the separate REddyProc rerun step
# -----------------------------------------------------------------------------
state <- list(
  file_D = file_D,
  file_E = file_E,
  file_F2 = file_F2,
  orig_file = orig_file,
  mean_fpU = mean_fpU,
  sd_fpU = sd_fpU,
  delta_day = delta_day,
  delta_night = delta_night,
  gamma_day = gamma_day,
  gamma_night = gamma_night,
  mod_D_day = mod_D_day,
  mod_D_night = mod_D_night,
  mod_E_day = mod_E_day,
  mod_E_night = mod_E_night
)

saveRDS(state, file.path(cfg$out_dir, "moduleA_pre_reddyproc_state.rds"))

# -----------------------------------------------------------------------------
# STEP 6) Write run metadata
# -----------------------------------------------------------------------------
write.csv(meta_kv, file.path(cfg$out_dir, "tables", "ModuleA_run_metadata.csv"), row.names = FALSE)

utils::capture.output(sessionInfo(),
                      file = file.path(cfg$out_dir, "tables", "ModuleA_run_metadata.txt"))

cat("\nModule A preparation finished.\n")
cat("Next step: run the separate REddyProc rerun script on ORIGINAL/D/E/F2 inputs.\n")