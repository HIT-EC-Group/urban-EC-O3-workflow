# Optional Module B DLNM diagnostic.
# It is intentionally non-fatal when dlnm is not installed.
source(file.path(getwd(), "scripts", "00_workflow_config.R"))
out <- cfg$moduleB_out_dir
dir.create(out, recursive = TRUE, showWarnings = FALSE)
status_file <- file.path(out, "DLNM_status.txt")

if (!requireNamespace("dlnm", quietly = TRUE)) {
  writeLines(c("status=skipped", "reason=dlnm package is not installed"), status_file)
  message("Optional DLNM skipped: install package 'dlnm' to enable it.")
} else {
  state_file <- file.path(out, "moduleBC_pre_gam_state.rds")
  if (!file.exists(state_file)) stop("Run 03_ModuleB_verification_analysis.R first.")
  state <- readRDS(state_file)
  x <- state$data_qc
  x <- x[order(x$sDateTime), , drop = FALSE]
  keep <- is.finite(x$GPP_f) & is.finite(x$O3) & is.finite(x$Rg_v) &
    is.finite(x$Tair_v) & is.finite(x$VPD_v)
  x <- x[keep, , drop = FALSE]
  if (nrow(x) < 200) {
    writeLines(c("status=skipped", "reason=not enough complete half-hour records"), status_file)
    message("Optional DLNM skipped: not enough complete records.")
  } else {
    cb <- dlnm::crossbasis(x$O3, lag = 48,
                           argvar = list(fun = "lin"),
                           arglag = list(fun = "ns", df = 3))
    fit <- stats::lm(GPP_f ~ cb + Rg_v + Tair_v + VPD_v, data = x)
    pred <- dlnm::crosspred(cb, fit, by = 1)
    saveRDS(list(model = fit, prediction = pred), file.path(out, "moduleB_DLNM_results.rds"))
    writeLines(c("status=completed", paste0("n_records=", nrow(x))), status_file)
    message("Optional DLNM completed.")
  }
}
