# Check the repository contract without requiring heavy R packages.
root <- normalizePath(if (basename(getwd()) == "tests") ".." else getwd(), winslash = "/", mustWork = TRUE)
setwd(root)
source("scripts/00_workflow_config.R")
stopifnot(file.exists("data/README_data_manifest.md"))
stopifnot(file.exists("scripts/moduleA/01_ModuleA_ACE_OVB_minimal.R"))
stopifnot(file.exists("scripts/moduleA/02_ModuleA_rerun_REddyProc_methods_D_E_F2.R"))
stopifnot(file.exists("scripts/moduleB_moduleC/03_ModuleB_verification_analysis.R"))
stopifnot(file.exists("scripts/moduleB_moduleC/05_ModuleC_7d_linear_GAM_loss.R"))
stopifnot(file.exists("scripts/publication/07_make_Fig3_Fig4_P1P2_tables.R"))
stopifnot(identical(cfg$zm, 16.92), identical(cfg$z0, 0.44), identical(cfg$seed, 42))
module_a <- paste(readLines("scripts/moduleA/01_ModuleA_ACE_OVB_minimal.R", encoding="UTF-8"), collapse="\n")
for (needle in c("PAPER_Table1_comparison", "Table_S5_OVB_day", "sEstimateUstarScenarios", "footprint_fractions_cache_code1style")) {
  stopifnot(grepl(needle, module_a, fixed = TRUE))
}
cat("input contract test passed\n")
