# Shared configuration for urban-EC-O3-workflow.
# Run all scripts from the repository root.

root <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
if (!file.exists(file.path(root, "README.md")) || !dir.exists(file.path(root, "scripts"))) {
  stop("Run the workflow from the urban-EC-O3-workflow repository root.")
}

data_dir <- file.path(root, "data")
out_dir  <- file.path(root, "outputs")

cfg <- list(
  workdir = root,
  out_dir = file.path(out_dir, "moduleA"),
  moduleB_out_dir = file.path(out_dir, "moduleB"),
  moduleC_out_dir = file.path(out_dir, "moduleC"),
  publication_out_dir = file.path(out_dir, "publication_figures"),
  f_landuse = file.path(data_dir, "Landuse_footprint_area.tif"),
  f_flux    = file.path(data_dir, "REddyProc_output_QC_spike_filtered.csv"),
  f_eddy    = file.path(data_dir, "EddyPro_raw_output.csv"),
  f_raw     = file.path(data_dir, "REddyProc_input_data.csv"),
  f_method_d_o3 = file.path(data_dir, "Reddyproc_output_Method_D_with_O3.csv"),
  f_ozone       = file.path(data_dir, "O3.csv"),
  zm = 16.92,
  z0 = 0.44,
  d  = 4.78,
  domain_size = 500,
  dx_grid = 5,
  Rg_day_threshold = 10,
  nee_outlier_abs = 50,
  wake_min = 247.5,
  wake_max = 292.5,
  Lat = 22.5914,
  Long = 113.9619,
  TimeZone = 8,
  DTS = 48,
  ustar_bootstrap = 500,
  use_fp_cache = TRUE,
  recompute_fp = FALSE,
  seed = 42,
  Rg_day_threshold_BC = 10,
  windows = c(1, 3, 7, 14, 21, 30),
  n_mc = 10000,
  breakpoint_display = 670,
  n_scatter = 3000,
  fig_dpi = 600,
  fig_width_2col = 17.1 / 2.54,
  fig4_height_ratio = 0.65,
  fig5_height_ratio = 0.35
)

local_file <- file.path(root, "config", "local.R")
if (file.exists(local_file)) {
  local_env <- new.env(parent = .GlobalEnv)
  source(local_file, local = local_env)
  
  if (exists("workflow_config", envir = local_env, inherits = FALSE)) {
    cfg <- utils::modifyList(cfg, get("workflow_config", envir = local_env), keep.null = TRUE)
  }
}

if (is.null(cfg$use_fp_cache)) cfg$use_fp_cache <- TRUE
if (is.null(cfg$recompute_fp)) cfg$recompute_fp <- FALSE

cfg$use_fp_cache <- isTRUE(cfg$use_fp_cache)
cfg$recompute_fp <- isTRUE(cfg$recompute_fp)

cfg$tables_dir      <- file.path(cfg$out_dir, "tables")
cfg$intermediate_dir<- file.path(cfg$out_dir, "intermediate")
cfg$reddyproc_dir   <- file.path(cfg$out_dir, "REddyProc_results")

cfg$fp_cache_file <- file.path(cfg$intermediate_dir, "footprint_fractions_cache_code1style.rds")

for (x in c(cfg$out_dir, cfg$tables_dir, cfg$intermediate_dir, cfg$reddyproc_dir,
            cfg$moduleB_out_dir, cfg$moduleC_out_dir, cfg$publication_out_dir)) {
  dir.create(x, recursive = TRUE, showWarnings = FALSE)
}