# Optional deep GAM diagnostics.
source(file.path(getwd(), "scripts", "00_workflow_config.R"))
out <- cfg$moduleC_out_dir
dir.create(out, recursive = TRUE, showWarnings = FALSE)
state_file <- file.path(cfg$moduleB_out_dir, "moduleBC_publication_state.rds")
if (!file.exists(state_file)) stop("Run 05_ModuleC_7d_linear_GAM_loss.R first.")
state <- readRDS(state_file)

if (!requireNamespace("mgcv", quietly = TRUE)) {
  writeLines("status=skipped; reason=mgcv package is not installed",
             file.path(out, "GAM_deep_diagnostics_status.txt"))
  message("Optional deep GAM diagnostics skipped: install mgcv.")
} else {
  d <- state$analysis_data
  d <- d[complete.cases(d[, c("GPP_daily_gC", "AOT40_7d", "Rg_mean", "Tair_mean", "VPD_mean")]), , drop = FALSE]
  m <- mgcv::gam(GPP_daily_gC ~ s(AOT40_7d) + s(Rg_mean) + s(Tair_mean) + s(VPD_mean),
                 data = d, method = "REML")
  x <- seq(min(d$AOT40_7d), max(d$AOT40_7d), length.out = 500)
  nd <- data.frame(AOT40_7d = x, Rg_mean = mean(d$Rg_mean),
                   Tair_mean = mean(d$Tair_mean), VPD_mean = mean(d$VPD_mean))
  y <- as.numeric(predict(m, newdata = nd, type = "response"))
  dx <- x[2] - x[1]
  derivative <- c(NA_real_, diff(y) / dx)
  out_df <- data.frame(AOT40_7d = x, fitted_GPP = y, numerical_derivative = derivative)
  write.csv(out_df, file.path(out, "GAM_deep_diagnostics.csv"), row.names = FALSE)
  saveRDS(m, file.path(out, "GAM_deep_model.rds"))
  writeLines("status=completed", file.path(out, "GAM_deep_diagnostics_status.txt"))
}
