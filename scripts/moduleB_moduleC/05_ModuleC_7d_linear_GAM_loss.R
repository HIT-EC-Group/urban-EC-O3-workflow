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
# ============================================================================
# Module C stages 5-7 from Module_B_C
# ============================================================================
state_file <- file.path(cfg$out_dir, "moduleBC_pre_gam_state.rds")
if (!file.exists(state_file)) stop("Run 03_ModuleB_verification_analysis.R first.")
state <- readRDS(state_file)
list2env(state, envir = .GlobalEnv)
# STEP 5) GAM smooth AOT40_7d effect curve (T3-3)
# -----------------------------------------------------------------------------
cat("== STEP 5: GAM smooth curve (T3-3) ==\n")

gam_7d <- mgcv::gam(GPP_daily_gC ~ s(AOT40_7d) + s(Rg_mean) + s(Tair_mean) + s(VPD_mean),
                    data = analysis_data, method = "REML")

edf_7d <- summary(gam_7d)$s.table["s(AOT40_7d)", "edf"]
p_7d <- summary(gam_7d)$s.table["s(AOT40_7d)", "p-value"]

n_pred <- 500
aot_range <- seq(min(analysis_data$AOT40_7d, na.rm=TRUE),
                 max(analysis_data$AOT40_7d, na.rm=TRUE), length.out = n_pred)
pred_7d <- data.frame(
  AOT40_7d = aot_range,
  Rg_mean = rep(mean(analysis_data$Rg_mean, na.rm=TRUE), n_pred),
  Tair_mean = rep(mean(analysis_data$Tair_mean, na.rm=TRUE), n_pred),
  VPD_mean = rep(mean(analysis_data$VPD_mean, na.rm=TRUE), n_pred)
)

pt <- predict(gam_7d, newdata = pred_7d, type = "terms", se.fit = TRUE)
eff_7d <- data.frame(
  AOT40_7d = aot_range,
  effect = pt$fit[, "s(AOT40_7d)"],
  se = pt$se.fit[, "s(AOT40_7d)"],
  EDF = edf_7d,
  p_value = p_7d
)
eff_7d$lower <- eff_7d$effect - 1.96 * eff_7d$se
eff_7d$upper <- eff_7d$effect + 1.96 * eff_7d$se

write.csv(eff_7d, file.path(cfg$out_dir, "T3-3_GAM_smooth_AOT40_7d.csv"), row.names = FALSE)

# -----------------------------------------------------------------------------
# STEP 6) Seasonal heterogeneity table (T4-1)
# -----------------------------------------------------------------------------
cat("== STEP 6: Seasonal table (T4-1) ==\n")

seasonal_df <- data.frame()
for (s in c("DJF","MAM","JJA","SON")) {
  sd <- analysis_data %>% filter(season == s)
  if (nrow(sd) < 30) next
  sm <- lm(GPP_daily_gC ~ AOT40_7d + Rg_mean + Tair_mean + VPD_mean, data = sd)
  cs <- summary(sm)$coefficients
  seasonal_df <- rbind(seasonal_df, data.frame(
    Season = s,
    n = nrow(sd),
    AOT40_mean = mean(sd$AOT40_7d, na.rm=TRUE),
    AOT40_sum  = sum(sd$AOT40_daily, na.rm=TRUE),
    GPP_sum    = sum(sd$GPP_daily_gC, na.rm=TRUE),
    Coef = cs["AOT40_7d","Estimate"],
    SE   = cs["AOT40_7d","Std. Error"],
    p    = cs["AOT40_7d","Pr(>|t|)"],
    R2   = summary(sm)$r.squared,
    stringsAsFactors = FALSE
  ))
}
seasonal_df <- seasonal_df %>%
  mutate(
    Eff1000 = Coef * 1000,
    Sig = ifelse(p < 0.001, "***", ifelse(p < 0.01, "**", ifelse(p < 0.05, "*", "ns"))),
    Season = factor(Season, levels = c("DJF","MAM","JJA","SON"))
  )

write.csv(seasonal_df, file.path(cfg$out_dir, "T4-1_seasonal_effects.csv"), row.names = FALSE)

# -----------------------------------------------------------------------------
# STEP 7) MC annual GPP loss summary (T4-2)
# -----------------------------------------------------------------------------
cat("== STEP 7: MC annual GPP loss (T4-2) ==\n")

set.seed(cfg$seed)

coef_7d <- window_results$Coef[window_results$Window_days == 7][1]
se_7d <- window_results$SE[window_results$Window_days == 7][1]

mean_aot40_7d <- mean(analysis_data$AOT40_7d, na.rm=TRUE)

# IMPORTANT: annual_gpp should be full-year daily sum, not only 7d-valid subset
annual_gpp <- sum(daily_data$GPP_daily_gC, na.rm=TRUE)

mc_coef <- rnorm(cfg$n_mc, coef_7d, se_7d)
mc_loss <- abs(mc_coef) * mean_aot40_7d * 365
mc_pct <- mc_loss / annual_gpp * 100

mc_q <- quantile(mc_loss, c(0.025, 0.5, 0.975), na.rm=TRUE)
pct_q <- quantile(mc_pct, c(0.025, 0.5, 0.975), na.rm=TRUE)

mc_summary <- data.frame(
  n_mc = cfg$n_mc,
  coef_7d = coef_7d, se_7d = se_7d,
  mean_AOT40_7d = mean_aot40_7d,
  annual_GPP = annual_gpp,
  loss_q025 = mc_q[1], loss_median = mc_q[2], loss_q975 = mc_q[3],
  pct_q025 = pct_q[1], pct_median = pct_q[2], pct_q975 = pct_q[3],
  stringsAsFactors = FALSE
)

write.csv(mc_summary, file.path(cfg$out_dir, "T4-2_MC_annual_GPP_loss.csv"), row.names = FALSE)

# -----------------------------------------------------------------------------

# Persist state for publication figures and copy Module C tables.
saveRDS(list(
  window_results = window_results, sem_out = sem_out, analysis_data = analysis_data,
  daily_data = daily_data, seasonal_df = seasonal_df, eff_7d = eff_7d,
  mc_summary = mc_summary, mc_loss = mc_loss, mc_q = mc_q, annual_gpp = annual_gpp,
  data_qc = data_qc, day_data = day_data
), file.path(cfg$out_dir, "moduleBC_publication_state.rds"))
file.copy(file.path(cfg$out_dir, "T3-3_GAM_smooth_AOT40_7d.csv"), cfg$moduleC_out_dir, overwrite=TRUE)
file.copy(file.path(cfg$out_dir, "T4-1_seasonal_effects.csv"), cfg$moduleC_out_dir, overwrite=TRUE)
file.copy(file.path(cfg$out_dir, "T4-2_MC_annual_GPP_loss.csv"), cfg$moduleC_out_dir, overwrite=TRUE)
cat("Module C analysis complete. Run 07_make_Fig4_Fig5_P1P2_tables.R for publication figures.\n")
