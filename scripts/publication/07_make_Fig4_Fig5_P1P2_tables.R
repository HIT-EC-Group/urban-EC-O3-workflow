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
# Publication stages 8-9 from Module_B_C
# ============================================================================
state_file <- file.path(cfg$out_dir, "moduleBC_publication_state.rds")
if (!file.exists(state_file)) stop("Run 05_ModuleC_7d_linear_GAM_loss.R first.")
state <- readRDS(state_file)
list2env(state, envir = .GlobalEnv)
# STEP 8) Build Figure 4 (P1) panels a-d
# -----------------------------------------------------------------------------
cat("== STEP 8: Build Fig4 (P1) ==\n")

# Fig5a
fig4a <- ggplot(window_results, aes(x = Window_days, y = Coef * 1000)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = PAL$gray_light, linewidth = 0.4) +
  geom_errorbar(aes(ymin = lower * 1000, ymax = upper * 1000),
                width = 0.8, linewidth = 0.4, color = PAL$gray_mid) +
  geom_point(aes(fill = Sig), shape = 21, size = 2.5,
             color = PAL$gray_dark, stroke = 0.3) +
  geom_line(linewidth = 0.4, color = PAL$gray_mid, linetype = "dotted") +
  scale_fill_manual(values = c(sig = PAL$red, ns = PAL$gray_light), guide = "none") +
  scale_x_continuous(breaks = windows, labels = paste0(windows, "d")) +
  labs(x = "Accumulation window",
       y = expression(atop(AOT40~coefficient,
                           (gC~m^{-2}~d^{-1}~per~"1000 ppb\u00B7h")))) +
  add_panel_label("(a)") +
  theme_pub(base_size = 9) +
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        axis.text = element_text(color = "black", size = 8))

# Fig5b
fig4b <- ggplot(window_results, aes(x = Window_days, y = -log10(p))) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = PAL$red, linewidth = 0.3) +
  geom_hline(yintercept = -log10(0.01), linetype = "dotted", color = PAL$red, linewidth = 0.3) +
  geom_line(linewidth = 0.5, color = PAL$gray_mid) +
  geom_point(aes(fill = Sig), shape = 21, size = 2.5,
             color = PAL$gray_dark, stroke = 0.3) +
  scale_fill_manual(values = c(sig = PAL$purple, ns = PAL$gray_light), guide = "none") +
  scale_x_continuous(breaks = windows, labels = paste0(windows, "d")) +
  annotate("text", x = min(windows), y = -log10(0.05) + 0.2,
           label = "italic(p)==0.05", parse = TRUE, size = 2.2, color = PAL$red) +
  annotate("text", x = min(windows), y = -log10(0.01) + 0.2,
           label = "italic(p)==0.01", parse = TRUE, size = 2.2, color = PAL$red) +
  labs(x = "Accumulation window", y = bquote(-log[10]~"(" * italic(p) * ")")) +
  add_panel_label("(b)") +
  theme_pub(base_size = 9) +
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        axis.text = element_text(color = "black", size = 8))

# Fig5c: SEM diagram (if lavaan missing -> placeholder)
if (lavaan_available && !is.na(sem_out$direct_b1)) {
  b1_est <- sem_out$direct_b1
  b1_p <- sem_out$direct_p
  a2_est <- sem_out$a2_AOT40_to_VPD
  b4_est <- sem_out$b4_VPD_to_GPP
  ind_est <- sem_out$indirect
  ind_p <- sem_out$indirect_p
  tot_est <- sem_out$total
  tot_p <- sem_out$total_p
  b1_sig <- sig_mark(b1_p)
  
  fig4c <- ggplot() +
    annotate("segment", x = 0.25, y = 1, xend = 1.75, yend = 1,
             arrow = arrow(length = unit(0.15, "cm"), type = "closed"),
             linewidth = 1.2, color = PAL$blue) +
    annotate("text", x = 1, y = 1.15,
             label = sprintf("\u03B2 = %.3f%s", b1_est, b1_sig),
             size = 3, color = PAL$blue, fontface = "bold") +
    annotate("text", x = 1, y = 1.32,
             label = "Direct effect", size = 2.5, color = PAL$blue) +
    annotate("segment", x = 0.15, y = 0.85, xend = 0.85, yend = 0.15,
             arrow = arrow(length = unit(0.12, "cm"), type = "closed"),
             linewidth = 0.6, color = PAL$gray_mid, linetype = "dashed") +
    annotate("text", x = 0.35, y = 0.4, label = sprintf("%.3f", a2_est),
             size = 2.3, color = PAL$gray_mid, angle = -55) +
    annotate("segment", x = 1.15, y = 0.15, xend = 1.85, yend = 0.85,
             arrow = arrow(length = unit(0.12, "cm"), type = "closed"),
             linewidth = 0.6, color = PAL$gray_mid, linetype = "dashed") +
    annotate("text", x = 1.65, y = 0.4, label = sprintf("%.3f", b4_est),
             size = 2.3, color = PAL$gray_mid, angle = 55) +
    annotate("text", x = 1, y = -0.25,
             label = sprintf("Indirect (via VPD): \u03B2 = %.3f, p = %.2f", ind_est, ind_p),
             size = 2.5, color = PAL$gray_mid, fontface = "italic") +
    annotate("label", x = 0, y = 1, label = "AOT40[7*d]", parse = TRUE,
             size = 2.8, fill = PAL$orange, color = "white", fontface = "bold",
             label.padding = unit(0.3, "lines"), label.r = unit(0.15, "lines")) +
    annotate("label", x = 1, y = 0, label = "VPD",
             size = 3, fill = PAL$gray_mid, color = "white", fontface = "bold",
             label.padding = unit(0.3, "lines"), label.r = unit(0.15, "lines")) +
    annotate("label", x = 2, y = 1, label = "GPP",
             size = 3, fill = PAL$green, color = "white", fontface = "bold",
             label.padding = unit(0.3, "lines"), label.r = unit(0.15, "lines")) +
    annotate("text", x = 1, y = -0.5,
             label = "O[3]~effect~independent~of~VPD",
             parse = TRUE, size = 2.8, color = PAL$blue, fontface = "bold") +
    coord_cartesian(xlim = c(-0.5, 2.5), ylim = c(-0.7, 1.6)) +
    add_panel_label("(c)", x = -0.5, y = 1.6) +
    theme_pub(base_size = 9) +
    theme(axis.text = element_blank(),
          axis.title = element_blank(),
          axis.ticks = element_blank(),
          panel.grid.major = element_blank(),
          panel.grid.minor = element_blank(),
          panel.border = element_rect(fill = NA, color = PAL$gray_light, linewidth = 0.3))
} else {
  fig4c <- ggplot() +
    annotate("text", x = 0, y = 0, label = "SEM unavailable\n(lavaan not installed)", size = 4) +
    add_panel_label("(c)") +
    theme_void() +
    theme(panel.border = element_rect(fill = NA, color = PAL$gray_light))
}

# Fig4d GAM smooth (use eff_7d)
p_label <- if (p_7d < 1e-4) "italic(p) < 0.0001" else sprintf("italic(p) == %.4f", p_7d)

fig4d <- ggplot(eff_7d, aes(x = AOT40_7d, y = effect)) +
  geom_ribbon(aes(ymin = lower, ymax = upper), fill = PAL$blue, alpha = 0.12) +
  geom_line(linewidth = 0.9, color = PAL$blue) +
  geom_hline(yintercept = 0, linetype = "dashed", color = PAL$gray_light, linewidth = 0.4) +
  ##geom_vline(xintercept = cfg$breakpoint_display, linetype = "dotted",
  ##           color = PAL$orange, linewidth = 0.5) +
  ##annotate("text", x = cfg$breakpoint_display + 20, y = max(eff_7d$upper, na.rm=TRUE) * 0.8,
  ##         label = paste0("Threshold\n~", cfg$breakpoint_display, " ppb·h"),
  ##         size = 2.3, color = PAL$orange, hjust = 0, fontface = "italic", lineheight = 0.85) +
  geom_rug(data = data.frame(AOT40_7d = analysis_data$AOT40_7d),
           aes(x = AOT40_7d), sides = "b", inherit.aes = FALSE,
           color = PAL$gray_dark, alpha = 0.05, length = unit(0.015, "npc")) +
  annotate("text", x = Inf, y = Inf, label = sprintf("EDF = %.2f", edf_7d),
           hjust = 1.1, vjust = 1.8, size = 2.8, color = PAL$blue) +
  annotate("text", x = Inf, y = Inf, label = p_label, parse = TRUE,
           hjust = 1.1, vjust = 3.0, size = 2.8, color = PAL$blue) +
  labs(x = "7-day cumulative AOT40 (ppb\u00B7h)",
       y = expression(Effect~on~GPP~(gC~m^{-2}~d^{-1}))) +
  add_panel_label("(d)") +
  theme_pub(base_size = 9) +
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        axis.text = element_text(color = "black", size = 8))

fig4 <- (fig4a | fig4b) / (fig4c | fig4d) +
  plot_annotation(theme = theme(plot.margin = margin(2, 2, 2, 2, "pt")))

save_png("Fig4_verification", fig4,
         width = cfg$fig_width_2col,
         height = cfg$fig_width_2col * cfg$fig4_height_ratio)

# -----------------------------------------------------------------------------
# STEP 9) Build Figure 5 (P2)
# -----------------------------------------------------------------------------
cat("== STEP 9: Build Fig5 (P2) ==\n")

# Fig5a seasonal effect bars
fig5a <- ggplot(seasonal_df, aes(x = Season, y = Eff1000, fill = Season)) +
  geom_hline(yintercept = 0, linewidth = 0.4, color = PAL$gray_dark) +
  geom_col(color = PAL$gray_dark, linewidth = 0.2, width = 0.65, alpha = 0.85) +
  geom_errorbar(aes(ymin = (Coef - 1.96*SE)*1000, ymax = (Coef + 1.96*SE)*1000),
                width = 0.2, linewidth = 0.3, color = PAL$gray_dark) +
  geom_text(aes(label = Sig,
                y = Eff1000 + sign(Eff1000) * max(abs(Eff1000), na.rm=TRUE) * 0.12),
            size = 3.5, fontface = "bold", color = PAL$gray_dark) +
  scale_fill_manual(values = c("DJF" = PAL$DJF, "MAM" = PAL$MAM,
                               "JJA" = PAL$JJA, "SON" = PAL$SON),
                    guide = "none") +
  labs(x = "Season",
       y = expression(atop(AOT40~effect,
                           (gC~m^{-2}~d^{-1}~per~"1000 ppb\u00B7h")))) +
  add_panel_label("(a)") +
  theme_pub(base_size = 9) +
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        axis.text = element_text(color = "black", size = 8))

# Fig5b normalized exposure vs production
seasonal_norm <- seasonal_df %>%
  select(Season, AOT40_sum, GPP_sum) %>%
  mutate(
    AOT40_norm = AOT40_sum / max(AOT40_sum, na.rm=TRUE),
    GPP_norm   = GPP_sum / max(GPP_sum, na.rm=TRUE)
  ) %>%
  pivot_longer(cols = c(AOT40_norm, GPP_norm), names_to = "Variable", values_to = "Value") %>%
  mutate(Variable = ifelse(Variable == "AOT40_norm", "AOT40 exposure", "GPP production"))

fig5b <- ggplot(seasonal_norm, aes(x = Season, y = Value, fill = Variable)) +
  geom_col(position = position_dodge(width = 0.65), width = 0.55,
           color = PAL$gray_dark, linewidth = 0.2, alpha = 0.85) +
  scale_fill_manual(values = c("AOT40 exposure" = PAL$purple,
                               "GPP production" = PAL$green),
                    name = NULL) +
  scale_y_continuous(labels = scales::percent_format(),
                     expand = c(0, 0), limits = c(0, 1.3)) +
  labs(x = "Season", y = expression(atop(Normalized~value, (fraction~of~maximum)))) +
  add_panel_label("(b)") +
  theme_pub(base_size = 9) +
  theme(legend.position = c(0.62, 0.9),
        legend.background = element_blank(),
        legend.key.size = unit(0.3, "cm"),
        legend.text = element_text(size = 7),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        axis.text = element_text(color = "black", size = 8))

# Fig5c MC loss distribution
hist_info <- hist(mc_loss, breaks = 60, plot = FALSE)
y_max <- max(hist_info$counts)

mc_df <- data.frame(loss = mc_loss)

fig5c <- ggplot(mc_df, aes(x = loss)) +
  geom_histogram(bins = 60, fill = PAL$red, color = "white",
                 linewidth = 0.1, alpha = 0.7) +
  geom_vline(xintercept = mc_q[2], linewidth = 0.8, color = PAL$red) +
  geom_vline(xintercept = mc_q[c(1,3)], linewidth = 0.5,
             linetype = "dashed", color = PAL$blue) +
  annotate("label",
           x = mc_q[2], y = y_max * 0.65,
           label = sprintf("Median: %.1f gC m\u207B\u00B2 yr\u207B\u00B9\n(%.1f%% of GPP)",
                           mc_q[2], mc_q[2] / annual_gpp * 100),
           size = 2.5, fill = "white", color = PAL$red,
           fontface = "bold", lineheight = 0.9,
           hjust = 0.5, vjust = 0.5,
           label.padding = unit(0.25, "lines"),
           label.r = unit(0.15, "lines")) +
  annotate("text", x = mc_q[1], y = y_max * 1.1, hjust = 1.1,
           label = sprintf("%.1f", mc_q[1]), size = 2.3, color = PAL$blue) +
  annotate("text", x = mc_q[3], y = y_max * 1.1, hjust = -0.1,
           label = sprintf("%.1f", mc_q[3]), size = 2.3, color = PAL$blue) +
  annotate("text", x = mean(mc_loss, na.rm=TRUE) * 1.6, y = y_max * 0.9, hjust = 0.3,
           label = "95% CI", size = 2.2, color = PAL$blue, fontface = "italic") +
  labs(x = expression(Annual~GPP~loss~(gC~m^{-2}~yr^{-1})),
       y = "Count (Monte Carlo simulations)") +
  add_panel_label("(c)") +
  theme_pub(base_size = 9) +
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        axis.text = element_text(color = "black", size = 8))

fig5 <- (fig5a | fig5b | fig5c) +
  plot_layout(widths = c(1, 1, 1.2)) +
  plot_annotation(theme = theme(plot.margin = margin(2, 2, 2, 2, "pt")))

save_png("Fig5_seasonal_loss", fig5,
         width = cfg$fig_width_2col,
         height = cfg$fig_width_2col * cfg$fig5_height_ratio)

cat("\nDONE.\nOutputs written to: ", normalizePath(cfg$out_dir), "\n")
file.copy(list.files(cfg$out_dir, pattern="^Fig4_.*\\.png$", full.names=TRUE), cfg$publication_out_dir, overwrite=TRUE)
file.copy(list.files(cfg$out_dir, pattern="^Fig5_.*\\.png$", full.names=TRUE), cfg$publication_out_dir, overwrite=TRUE)
cat("Publication figures copied to ", cfg$publication_out_dir, "\n", sep="")
