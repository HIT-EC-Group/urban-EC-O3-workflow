# Optional full demo test. It executes only when heavy dependencies are available.
# The cleanup handler is registered inside a function so it also runs on error.
run_demo_test <- function() {
  root <- normalizePath(if (basename(getwd()) == "tests") ".." else getwd(),
                        winslash = "/", mustWork = TRUE)
  setwd(root)

  needed <- c("dplyr", "tidyr", "lubridate", "ggplot2", "zoo", "terra",
              "REddyProc", "mgcv", "car", "patchwork", "scales")
  missing <- needed[!vapply(needed, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing)) {
    cat("SKIPPED: missing package(s):", paste(missing, collapse = ", "), "\n")
    return(invisible(FALSE))
  }

  source("scripts/make_demo_data.R")
  if (!file.exists("config/demo.R.example")) stop("Demo config was not generated.")

  local_file <- "config/local.R"
  backup_file <- paste0(local_file, ".backup")
  had_local <- file.exists(local_file)
  if (had_local) file.copy(local_file, backup_file, overwrite = TRUE)

  cleanup <- function() {
    if (file.exists(backup_file)) {
      file.copy(backup_file, local_file, overwrite = TRUE)
      unlink(backup_file)
    } else if (file.exists(local_file)) {
      unlink(local_file)
    }
  }
  on.exit(cleanup(), add = TRUE)

  file.copy("config/demo.R.example", local_file, overwrite = TRUE)
  source("scripts/run_full_workflow.R")

  required_outputs <- c(
    "outputs/moduleA/tables/PAPER_Table1_comparison.csv",
    "outputs/moduleA/tables/Table_S5_OVB_day.csv",
    "outputs/moduleA/tables/Table_S5_OVB_night.csv"
  )
  missing_outputs <- required_outputs[!file.exists(required_outputs)]
  if (length(missing_outputs)) {
    stop("Demo completed without required Module A output(s): ",
         paste(missing_outputs, collapse = ", "))
  }
  cat("demo end-to-end test passed\n")
  invisible(TRUE)
}

run_demo_test()
