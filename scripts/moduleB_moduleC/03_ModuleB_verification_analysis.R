# =============================================================================
# run_P1P2_Fig4Fig5_tables.R
# Outputs (PNG only):
#   P1: Fig4_verification.png
#   P2: Fig5_seasonal_loss.png
# Outputs (CSV):
#   T3-1 window scan table
#   T3-2 SEM results table
#   T3-3 GAM smooth curve table (AOT40_7d effect)
#   T4-1 seasonal effects table
#   T4-2 Monte Carlo annual GPP loss summary
#
# Input:
#   reddyproc_output_Method_D_with_O3.csv  (O3 in ppb)
# =============================================================================

gc()

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(tidyr)
  library(lubridate)
  library(zoo)
  library(mgcv)
  library(patchwork)
  library(car)
  library(scales)
  library(grid)      # unit()
})

lavaan_available <- requireNamespace("lavaan", quietly = TRUE)

select <- dplyr::select
filter <- dplyr::filter
mutate <- dplyr::mutate
summarise <- dplyr::summarise
group_by <- dplyr::group_by

# -----------------------------------------------------------------------------
# CONFIG (edit here)
# -----------------------------------------------------------------------------
source(file.path(getwd(), "scripts", "00_workflow_config.R"))
cfg$input_file <- cfg$f_method_d_o3
cfg$out_dir <- cfg$moduleB_out_dir
setwd(cfg$workdir)

if (!dir.exists(cfg$out_dir)) dir.create(cfg$out_dir, recursive = TRUE)

# -----------------------------------------------------------------------------
# Global style
# -----------------------------------------------------------------------------
PAL <- list(
  green     = "#2CA02C",
  red       = "#D62728",
  blue      = "#1F77B4",
  orange    = "#FF7F0E",
  purple    = "#9467BD",
  gray_dark = "#333333",
  gray_mid  = "#666666",
  gray_light = "#CCCCCC",
  white     = "#FFFFFF",
  DJF = "#4292C6",
  MAM = "#41AB5D",
  JJA = "#EF3B2C",
  SON = "#FE9929"
)

theme_pub <- function(base_size = 10) {
  theme_minimal(base_size = base_size) %+replace%
    theme(
      plot.background   = element_rect(fill = "white", color = NA),
      panel.background  = element_rect(fill = "white", color = NA),
      panel.border      = element_rect(fill = NA, color = PAL$gray_dark, linewidth = 0.4),
      panel.grid.major  = element_line(color = PAL$gray_light, linewidth = 0.2),
      panel.grid.minor  = element_blank(),
      axis.ticks        = element_line(color = PAL$gray_dark, linewidth = 0.3),
      axis.ticks.length = unit(1.5, "pt"),
      axis.title        = element_text(size = base_size, color = PAL$gray_dark),
      axis.text         = element_text(size = base_size - 1, color = PAL$gray_mid),
      plot.title        = element_text(size = base_size + 1, face = "bold",
                                       color = PAL$gray_dark, hjust = 0,
                                       margin = margin(0, 0, 4, 0)),
      plot.subtitle     = element_text(size = base_size - 1, color = PAL$gray_mid,
                                       hjust = 0, margin = margin(0, 0, 6, 0)),
      legend.background = element_rect(fill = "white", color = NA),
      legend.key        = element_rect(fill = "white", color = NA),
      legend.title      = element_text(size = base_size - 1, face = "bold"),
      legend.text       = element_text(size = base_size - 1),
      legend.key.size   = unit(0.4, "cm"),
      legend.position   = "right",
      plot.margin       = margin(6, 8, 6, 6, "pt"),
      strip.text        = element_text(size = base_size, face = "bold",
                                       color = PAL$gray_dark),
      strip.background  = element_rect(fill = "#F0F0F0", color = PAL$gray_light)
    )
}

add_panel_label <- function(label, x = -Inf, y = Inf, size = 4.5) {
  annotate("text", x = x, y = y, label = label,
           hjust = -0.3, vjust = 1.5, size = size,
           fontface = "bold", color = PAL$gray_dark)
}

save_png <- function(filename, plot, width, height, dpi = cfg$fig_dpi) {
  ggsave(file.path(cfg$out_dir, paste0(filename, ".png")),
         plot = plot, width = width, height = height, dpi = dpi, bg = "white")
  cat(sprintf("  ✓ %s.png saved (%.2f × %.2f in, %ddpi)\n", filename, width, height, dpi))
}

# -----------------------------------------------------------------------------
# Helpers
# -----------------------------------------------------------------------------
detect_col <- function(cols, candidates) {
  for (cc in candidates) if (cc %in% cols) return(cc)
  NA_character_
}
sig_mark <- function(p) {
  if (is.na(p)) return("ns")
  if (p < 0.001) "***" else if (p < 0.01) "**" else if (p < 0.05) "*" else "ns"
}

# -----------------------------------------------------------------------------
# STEP 1) Load + prepare + QC (unified)
# -----------------------------------------------------------------------------
cat("== STEP 1: Load + prepare + QC ==\n")

stopifnot(file.exists(cfg$input_file))
data <- read.csv(cfg$input_file, header = TRUE)

# time
if ("sDateTime" %in% names(data)) {
  data$sDateTime <- as.POSIXct(data$sDateTime, tz = "Asia/Shanghai")
} else {
  stop("Input must contain sDateTime column.")
}
data$Date <- as.Date(data$sDateTime)
data$month <- month(data$sDateTime)
data$DOY <- yday(data$sDateTime)
data$Hour_int <- floor(data$Hour)

data$season <- factor(
  case_when(
    data$month %in% c(12,1,2) ~ "DJF",
    data$month %in% c(3,4,5) ~ "MAM",
    data$month %in% c(6,7,8) ~ "JJA",
    data$month %in% c(9,10,11) ~ "SON"
  ),
  levels = c("DJF","MAM","JJA","SON")
)

cols <- names(data)
gpp_col  <- detect_col(cols, c("GPP_DT_U50","GPP_U50_f","GPP_DT_U05","GPP_U05_f","GPP_DT_uStar"))
o3_col   <- detect_col(cols, c("O3_ppb_f","O3_ppb","O3"))
rg_col   <- detect_col(cols, c("Rg_f","Rg"))
tair_col <- detect_col(cols, c("Tair_f","Tair"))
vpd_col  <- detect_col(cols, c("VPD_f","VPD"))
rh_col   <- detect_col(cols, c("rH_f","rH"))
wd_col   <- detect_col(cols, c("WD","WD_f","wind_dir","WindDir"))
nee_col  <- detect_col(cols, c("NEE_U50_f","NEE_U05_f","NEE_uStar_f"))

if (any(is.na(c(gpp_col,o3_col,rg_col,tair_col,vpd_col,wd_col,nee_col)))) {
  cat("Detected columns:\n")
  cat("  GPP:", gpp_col, "\n")
  cat("  O3 :", o3_col, "\n")
  cat("  Rg :", rg_col, "\n")
  cat("  Tair:", tair_col, "\n")
  cat("  VPD:", vpd_col, "\n")
  cat("  WD :", wd_col, "\n")
  cat("  NEE:", nee_col, "\n")
  stop("Missing required columns. Please check your input file column names.")
}

data <- data %>%
  mutate(
    O3 = .data[[o3_col]],
    GPP_f = .data[[gpp_col]],
    Rg_v = .data[[rg_col]],
    Tair_v = .data[[tair_col]],
    VPD_v = .data[[vpd_col]],
    rH_v = if (!is.na(rh_col)) .data[[rh_col]] else NA_real_,
    WD_v = .data[[wd_col]],
    NEE_f = .data[[nee_col]],
    is_day = !is.na(Rg_v) & Rg_v > cfg$Rg_day_threshold,
    WD_excluded = !is.na(WD_v) & WD_v >= cfg$wake_min & WD_v < cfg$wake_max,
    NEE_outlier = !is.na(NEE_f) & abs(NEE_f) > cfg$nee_outlier_abs,
    QC_excluded = WD_excluded | NEE_outlier
  )

data_qc <- data %>% filter(!QC_excluded)

cat(sprintf("QC summary: %d -> %d records | WD excl=%d | NEE outlier=%d\n",
            nrow(data), nrow(data_qc),
            sum(data$WD_excluded, na.rm=TRUE),
            sum(data$NEE_outlier, na.rm=TRUE)))

# -----------------------------------------------------------------------------
# STEP 2) Build day_data (half-hour daytime) and daily_data + AOT40
# -----------------------------------------------------------------------------
cat("== STEP 2: Build day_data + daily_data + AOT40 ==\n")

day_data <- data_qc %>%
  filter(is_day, !is.na(O3), !is.na(GPP_f),
         !is.na(VPD_v), !is.na(Tair_v), !is.na(Rg_v))

# AOT40 contrib per half-hour: (O3-40) when O3>40 and photosynthetic hours
data_qc <- data_qc %>%
  mutate(AOT40_contrib = ifelse(is_day & !is.na(O3) & O3 > 40, O3 - 40, 0))

daily_data <- data_qc %>%
  group_by(Date) %>%
  summarise(
    AOT40_daily  = sum(AOT40_contrib, na.rm=TRUE) * 0.5, # ppb·h
    O3_mean      = mean(O3[is_day], na.rm=TRUE),
    GPP_daily_gC = sum(GPP_f, na.rm=TRUE) * 1800 * 12e-6,
    GPP_mean     = mean(GPP_f, na.rm=TRUE),
    Rg_mean      = mean(Rg_v[is_day], na.rm=TRUE),
    Tair_mean    = mean(Tair_v, na.rm=TRUE),
    VPD_mean     = mean(VPD_v[is_day], na.rm=TRUE),
    season = first(season),
    month  = first(month),
    DOY    = first(DOY),
    n_obs  = n(),
    .groups = "drop"
  ) %>%
  mutate(across(where(is.numeric), ~ ifelse(is.infinite(.), NA, .))) %>%
  filter(n_obs >= 30, !is.na(GPP_daily_gC), !is.na(AOT40_daily),
         !is.na(Rg_mean), !is.na(VPD_mean), !is.na(Tair_mean)) %>%
  arrange(Date)

daily_data$AOT40_7d <- zoo::rollsum(daily_data$AOT40_daily, 7, align="right", fill=NA)

analysis_data <- daily_data %>% filter(!is.na(AOT40_7d))

cat(sprintf("Records: daytime half-hour=%d | daily=%d | 7d analysis=%d\n",
            nrow(day_data), nrow(daily_data), nrow(analysis_data)))

# -----------------------------------------------------------------------------
# STEP 3) Window scan (T3-1) (1/3/7/14/21/30)
# -----------------------------------------------------------------------------
cat("== STEP 3: Window scan (T3-1) ==\n")

windows <- cfg$windows
window_results <- data.frame()

for (w in windows) {
  if (w == 1) {
    aot_var <- "AOT40_daily"
    mdata <- daily_data
  } else {
    col_name <- paste0("AOT40_", w, "d")
    daily_data[[col_name]] <- zoo::rollsum(daily_data$AOT40_daily, w, align="right", fill=NA)
    aot_var <- col_name
    mdata <- daily_data %>% filter(!is.na(.data[[col_name]]))
  }
  
  f <- as.formula(paste("GPP_daily_gC ~", aot_var, "+ Rg_mean + Tair_mean + VPD_mean"))
  m <- lm(f, data = mdata)
  cs <- summary(m)$coefficients
  v <- car::vif(m)
  
  window_results <- rbind(window_results, data.frame(
    Window_days = w,
    Window = paste0(w, "d"),
    n = nrow(mdata),
    Coef = cs[aot_var, "Estimate"],
    SE = cs[aot_var, "Std. Error"],
    p = cs[aot_var, "Pr(>|t|)"],
    VIF = as.numeric(v[aot_var]),
    R2 = summary(m)$r.squared,
    stringsAsFactors = FALSE
  ))
}

window_results <- window_results %>%
  mutate(
    lower = Coef - 1.96 * SE,
    upper = Coef + 1.96 * SE,
    Sig = ifelse(p < 0.05, "sig", "ns"),
    Effect_per_1000 = Coef * 1000
  )

write.csv(window_results, file.path(cfg$out_dir, "T3-1_window_scan_results.csv"), row.names = FALSE)

# -----------------------------------------------------------------------------
# STEP 4) SEM on 7d (T3-2)
# -----------------------------------------------------------------------------
cat("== STEP 4: SEM (T3-2) ==\n")

sem_out <- data.frame(
  n = nrow(analysis_data),
  direct_b1 = NA_real_, direct_p = NA_real_,
  a2_AOT40_to_VPD = NA_real_,
  b4_VPD_to_GPP = NA_real_,
  indirect = NA_real_, indirect_p = NA_real_,
  total = NA_real_, total_p = NA_real_,
  CFI = NA_real_, RMSEA = NA_real_, SRMR = NA_real_,
  stringsAsFactors = FALSE
)

if (lavaan_available) {
  sem_data <- analysis_data %>%
    select(GPP_daily_gC, AOT40_7d, Rg_mean, Tair_mean, VPD_mean) %>%
    na.omit() %>% mutate(across(everything(), scale))
  
  sem_spec <- '
    GPP_daily_gC ~ b1*AOT40_7d + b2*Rg_mean + b3*Tair_mean + b4*VPD_mean
    AOT40_7d ~ a1*Rg_mean + a2*VPD_mean
    direct := b1
    indirect_via_VPD := a2 * b4
    total := b1 + a2 * b4
  '
  
  sem_fit <- lavaan::sem(sem_spec, data = sem_data, estimator = "ML")
  pe <- lavaan::parameterEstimates(sem_fit)
  
  get_est <- function(lbl) pe$est[pe$label == lbl][1]
  get_p   <- function(lbl) pe$pvalue[pe$label == lbl][1]
  
  sem_out$n <- nrow(sem_data)
  sem_out$direct_b1 <- get_est("b1")
  sem_out$direct_p  <- get_p("b1")
  sem_out$a2_AOT40_to_VPD <- get_est("a2")
  sem_out$b4_VPD_to_GPP   <- get_est("b4")
  sem_out$indirect <- get_est("indirect_via_VPD")
  sem_out$indirect_p <- get_p("indirect_via_VPD")
  sem_out$total <- get_est("total")
  sem_out$total_p <- get_p("total")
  
  fm <- lavaan::fitMeasures(sem_fit, c("cfi","rmsea","srmr"))
  sem_out$CFI <- fm["cfi"]; sem_out$RMSEA <- fm["rmsea"]; sem_out$SRMR <- fm["srmr"]
} else {
  cat("  lavaan not installed -> SEM skipped, T3-2 will contain NA.\n")
}

write.csv(sem_out, file.path(cfg$out_dir, "T3-2_SEM_results.csv"), row.names = FALSE)

# -----------------------------------------------------------------------------

# Persist state for the separate Module C script.
saveRDS(list(
  data = data, data_qc = data_qc, day_data = day_data, daily_data = daily_data,
  analysis_data = analysis_data, window_results = window_results, sem_out = sem_out
), file.path(cfg$out_dir, "moduleBC_pre_gam_state.rds"))
cat("Module B verification/window/SEM stage complete. Run 05_ModuleC_7d_linear_GAM_loss.R next.\n")
