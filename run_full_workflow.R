# One-command runner for urban-EC-O3-workflow.
# Run from the repository root with: source("scripts/run_full_workflow.R")
source(file.path(getwd(), "scripts", "00_workflow_config.R"))

required_A <- c("dplyr", "tidyr", "lubridate", "terra", "REddyProc")
missing_A <- required_A[!vapply(required_A, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_A)) {
  stop("Module A requires missing R package(s): ", paste(missing_A, collapse = ", "),
       ". Run source('requirements.R') first.")
}

message("== Module A: ACE/OVB/FULLFP preparation ==")
source(file.path(getwd(), "scripts", "moduleA", "01_ModuleA_ACE_OVB_minimal.R"), local = .GlobalEnv)
message("== Module A: seeded REddyProc reruns ==")
source(file.path(getwd(), "scripts", "moduleA", "02_ModuleA_rerun_REddyProc_methods_D_E_F2.R"), local = .GlobalEnv)

if (!file.exists(cfg$f_method_d_o3)) {
  warning("Missing ", cfg$f_method_d_o3,
          "; Module B/C and publication steps are skipped. Module A outputs are complete.")
} else {
  required_BC <- c("dplyr", "ggplot2", "tidyr", "lubridate", "zoo", "mgcv", "patchwork", "car", "scales")
  missing_BC <- required_BC[!vapply(required_BC, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing_BC)) {
    warning("Missing Module B/C package(s): ", paste(missing_BC, collapse = ", "),
            "; Module B/C and publication steps are skipped.")
  } else {
    message("== Module B: verification/window/SEM ==")
    source(file.path(getwd(), "scripts", "moduleB_moduleC", "03_ModuleB_verification_analysis.R"), local = .GlobalEnv)
    message("== Module B: optional DLNM ==")
    source(file.path(getwd(), "scripts", "moduleB_moduleC", "04_ModuleB_window_scan_DLNM_optional.R"), local = .GlobalEnv)
    message("== Module C: GAM and annual GPP loss ==")
    source(file.path(getwd(), "scripts", "moduleB_moduleC", "05_ModuleC_7d_linear_GAM_loss.R"), local = .GlobalEnv)
    message("== Module C: optional deep diagnostics ==")
    source(file.path(getwd(), "scripts", "moduleB_moduleC", "06_ModuleC_GAM_deep_diagnostics_optional.R"), local = .GlobalEnv)
    message("== Publication: Figure 4/Figure 5 ==")
    source(file.path(getwd(), "scripts", "publication", "07_make_Fig4_Fig5_P1P2_tables.R"), local = .GlobalEnv)
  }
}
message("Workflow finished. Outputs: ", file.path(getwd(), "outputs"))
