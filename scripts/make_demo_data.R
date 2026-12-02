# Generate a synthetic end-to-end dataset for interface testing.
# This deliberately does not represent a real site or support scientific claims.
source(file.path(getwd(), "scripts", "00_workflow_config.R"))
if (!requireNamespace("terra", quietly = TRUE)) stop("Demo generation requires package 'terra'.")

set.seed(cfg$seed)
demo_dir <- file.path(getwd(), "data", "demo")
dir.create(demo_dir, recursive = TRUE, showWarnings = FALSE)

# REddyProc requires at least 90 days of half-hourly data. Use a margin
# above that threshold so the demo exercises the real REddyProc initializer.
demo_days <- 120L
tz <- "Asia/Shanghai"
dt <- seq(as.POSIXct("2024-12-01 00:00:00", tz = tz),
          by = "30 min", length.out = demo_days * 48L)
n <- length(dt)
hour <- as.numeric(format(dt, "%H")) + as.numeric(format(dt, "%M")) / 60
doy <- as.integer(format(dt, "%j"))
year <- as.integer(format(dt, "%Y"))
month <- as.integer(format(dt, "%m"))
sun <- pmax(0, sin(pi * (hour - 6) / 12)); sun[hour < 6 | hour > 18] <- 0
Rg <- pmax(0, 700 * sun + rnorm(n, 0, 6))
Tair <- 18 + 5 * sin(2 * pi * seq_len(n) / (n * 1.2)) + rnorm(n, 0, .8)
VPD <- pmax(0, 8 + 10 * sun + rnorm(n, 0, 1.5))
rH <- pmax(20, pmin(100, 75 - 25 * sun + rnorm(n, 0, 3)))
WS <- pmax(.65, .9 + .2 * sin(seq_len(n) / 50) + rnorm(n, 0, .08))
WD <- (35 + 80 * sin(seq_len(n) / 90) + rnorm(n, 0, 8)) %% 360
Ustar <- pmax(.14, .22 + .05 * sin(seq_len(n) / 70) + rnorm(n, 0, .02))
L <- ifelse(sun > 0, -80 - 30 * sin(seq_len(n) / 80), 80 + 20 * sin(seq_len(n) / 70))
v_var <- pmax(.04, .16 + rnorm(n, 0, .02))
H <- 80 * sun + rnorm(n, 0, 5)
fpU <- pmin(.8, pmax(.05, .25 + .12 * sin(seq_len(n) / 120) + rnorm(n, 0, .02)))
gpp <- -pmax(0, Rg) * .010 * exp(-.02 * VPD)
reco <- 1.5 * exp(.035 * (Tair - 18))
ace <- ifelse(Rg > 10, 2.2, 2.5) * fpU
nee <- gpp + reco + ace + rnorm(n, 0, .35)
o3 <- pmax(0, 32 + 45 * sun + 8 * sin(seq_len(n) / 100) + rnorm(n, 0, 5))

# Flux table consumed by Module A.
flux <- data.frame(
  Year = year, DoY = doy, Hour = hour,
  NEE_U50_f = nee, Rg = Rg, Tair = Tair, VPD = VPD, rH = rH,
  WS = WS, WD = WD, Ustar = Ustar, LE = 40 + 100 * sun, H = H
)
write.csv(flux, file.path(demo_dir, "REddyProc_output_QC_spike_filtered.csv"), row.names = FALSE)

# EddyPro table consumed by Module A. `u.` matches the source script.
eddy <- data.frame(
  date = format(dt, "%Y/%m/%d"), time = format(dt, "%H:%M:%S"),
  wind_speed = WS, wind_dir = WD, u. = Ustar, L = L, v_var = v_var, H = H
)
write.csv(eddy, file.path(demo_dir, "EddyPro_raw_output.csv"), row.names = FALSE)

# Baseline REddyProc input.
raw <- data.frame(
  Year = year, DoY = doy, Hour = hour, NEE = nee, LE = 40 + 100 * sun,
  H = H, Rg = Rg, Tair = Tair, rH = rH, VPD = VPD,
  WS = WS, WD = WD, Ustar = Ustar
)
write.csv(raw, file.path(demo_dir, "REddyProc_input_data.csv"), row.names = FALSE)

# Synthetic Method-D + O3 file for downstream B/C interface testing.
method_d_o3 <- data.frame(
  sDateTime = format(dt, "%Y-%m-%d %H:%M:%S"),
  Year = year, DoY = doy, Hour = hour,
  GPP_DT_U50 = gpp, Reco_DT_U50 = reco,
  NEE_U50_f = nee - ace, O3_ppb_f = o3,
  Rg_f = Rg, Tair_f = Tair, VPD_f = VPD, rH_f = rH,
  WD = WD, stringsAsFactors = FALSE
)
write.csv(method_d_o3, file.path(demo_dir, "Reddyproc_output_Method_D_with_O3.csv"), row.names = FALSE)

# 201 x 201 raster aligned to the default FULLFP grid.
nside <- 201L
vals <- matrix(2L, nrow = nside, ncol = nside)
vals[, 1:55] <- 1L
vals[1:55, 56:145] <- 4L
vals[146:201, 56:145] <- 8L
vals[60:145, 80:165] <- 8L
lu <- terra::rast(nrows = nside, ncols = nside,
                  xmin = -500, xmax = 500, ymin = -500, ymax = 500,
                  crs = "LOCAL_CS[\"demo local grid\"]")
terra::values(lu) <- as.vector(vals)
terra::writeRaster(lu, file.path(demo_dir, "Landuse_footprint_area.tif"), overwrite = TRUE)

# A demo local configuration, kept outside the real data manifest.
demo_cfg <- file.path(getwd(), "config", "demo.R.example")
writeLines(c(
  "workflow_config <- list(",
  "  f_landuse = 'data/demo/Landuse_footprint_area.tif',",
  "  f_flux = 'data/demo/REddyProc_output_QC_spike_filtered.csv',",
  "  f_eddy = 'data/demo/EddyPro_raw_output.csv',",
  "  f_raw = 'data/demo/REddyProc_input_data.csv',",
  "  f_method_d_o3 = 'data/demo/Reddyproc_output_Method_D_with_O3.csv',",
  "  out_dir = 'outputs/moduleA',",
  "  recompute_fp = TRUE, use_fp_cache = TRUE, seed = 42",
  ")"
), demo_cfg)

cat("Demo data written to: ", demo_dir, "\n", sep = "")
cat("Demo span: ", demo_days, " calendar days / ", n, " half-hour records.\n", sep = "")
cat("Copy config/demo.R.example to config/local.R before running the full demo.\n")
