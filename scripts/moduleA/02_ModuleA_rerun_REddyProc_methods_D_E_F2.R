# =====================================================================
# Module A Step 2: seeded REddyProc reruns and paper tables
# Derived from the supplied ModuleA_OVB_reproduce.md without changing its
# REddyProc/ACE/OVB calculations.
# =====================================================================
gc()
source(file.path(getwd(), "scripts", "00_workflow_config.R"))
state_file <- file.path(cfg$out_dir, "moduleA_pre_reddyproc_state.rds")
if (!file.exists(state_file)) stop("Run 01_ModuleA_ACE_OVB_minimal.R first: state file not found.")
state <- readRDS(state_file)
list2env(state, envir = .GlobalEnv)
conv <- 12e-6 * 1800
dir.create(file.path(cfg$out_dir, "REddyProc_results"), showWarnings=FALSE, recursive=TRUE)

# REddyProc's initializer requires at least 90 days of half-hour data.
# Fail early with an actionable message instead of exposing the internal
# fCheckHHTimeSeries error.
raw_span_days <- as.numeric(difftime(max(raw_input$sDateTime, na.rm = TRUE),
                                     min(raw_input$sDateTime, na.rm = TRUE),
                                     units = "days")) + 1
if (!is.finite(raw_span_days) || raw_span_days < 90) {
  stop("REddyProc requires at least 90 calendar days of half-hour data; ",
       "the current input spans ", round(raw_span_days, 2),
       " days. Extend the demo or provide a longer real dataset.")
}
# ---------------------------------------------------------------
# 5) Re-run REddyProc
# ---------------------------------------------------------------
cat("== STEP 5: Re-run REddyProc (seeded u* bootstrap) ==\n")

run_reddyproc_one <- function(input_file, label, seed) {
  
  dat <- read.csv(input_file, header = TRUE)
  dat[dat == -9999] <- NA
  dat[dat == -6999] <- NA
  
  if ("Hour" %in% names(dat) && max(dat$Hour, na.rm = TRUE) > 24) {
    dat$Hour <- (dat$Hour %% 48) / 2
  }
  
  dat$sDateTime <- as.POSIXct(
    paste0(dat$Year, "-01-01"), format = "%Y-%m-%d", tz = "Asia/Shanghai"
  ) + (dat$DoY - 1) * 86400 + dat$Hour * 3600
  
  EddyData <- dat %>%
    select(sDateTime, Year, DoY, Hour, NEE, LE, H, Rg, Tair, rH, VPD, WS, WD, Ustar) %>%
    arrange(sDateTime)
  
  EProc <- sEddyProc$new(
    ID = "HIT_Shenzhen",
    Data = EddyData,
    ColNames = c("NEE","LE","H","Rg","Tair","rH","VPD","WS","WD","Ustar"),
    ColPOSIXTime = "sDateTime",
    DTS = cfg$DTS,
    ColNamesNonNumeric = character(0)
  )
  EProc$sSetLocationInfo(LatDeg = cfg$Lat, LongDeg = cfg$Long, TimeZoneHour = cfg$TimeZone)
  
  # --------- KEY: reset seed right before bootstrap ----------
  set.seed(seed)
  EProc$sEstimateUstarScenarios(
    nSample = cfg$ustar_bootstrap,
    probs = c(0.05, 0.5, 0.95),
    UstarColName = "Ustar",
    NEEColName = "NEE",
    TempColName = "Tair",
    RgColName = "Rg"
  )
  # ----------------------------------------------------------
  
  for (v in c("Rg","Tair","VPD","rH","WS","WD")) EProc$sMDSGapFill(v, FillAll = FALSE)
  EProc$sMDSGapFillUStarScens("NEE")
  EProc$sMDSGapFill("LE", FillAll = FALSE)
  EProc$sMDSGapFill("H",  FillAll = FALSE)
  
  EProc$sMRFluxPartitionUStarScens()
  try(EProc$sGLFluxPartitionUStarScens(), silent = TRUE)
  
  Result <- EProc$sExportResults()
  Final  <- cbind(dat, Result)
  
  out_csv <- file.path(cfg$out_dir, "REddyProc_results", sprintf("reddyproc_output_%s.csv", label))
  write.csv(Final, out_csv, row.names = FALSE)
  
  # code1 fixed-column policy
  gpp_dt  <- if ("GPP_DT_U50"  %in% names(Final)) "GPP_DT_U50"  else NA
  reco_dt <- if ("Reco_DT_U50" %in% names(Final)) "Reco_DT_U50" else NA
  gpp_nt  <- if ("GPP_U50_f"   %in% names(Final)) "GPP_U50_f"   else NA
  reco_nt <- if ("Reco_U50"    %in% names(Final)) "Reco_U50"    else NA
  nee_f   <- if ("NEE_U50_f"   %in% names(Final)) "NEE_U50_f"   else NA
  
  summarize_budget <- function(col) if (!is.na(col)) sum(Final[[col]] * conv, na.rm = TRUE) else NA_real_
  
  list(
    Method = label,
    file = out_csv,
    NEE_original = if ("NEE_original" %in% names(Final)) sum(Final$NEE_original * conv, na.rm = TRUE) else NA_real_,
    ACE = if ("ACE_applied" %in% names(Final)) sum(Final$ACE_applied * conv, na.rm = TRUE) else 0,
    NEE = if (!is.na(nee_f)) summarize_budget(nee_f) else NA_real_,
    GPP_DT = summarize_budget(gpp_dt),
    Reco_DT = summarize_budget(reco_dt),
    GPP_NT = summarize_budget(gpp_nt),
    Reco_NT = summarize_budget(reco_nt)
  )
}

res_O  <- run_reddyproc_one(orig_file, "Original",  cfg$seed)
res_D  <- run_reddyproc_one(file_D,    "Method_D",  cfg$seed)
res_E  <- run_reddyproc_one(file_E,    "Method_E",  cfg$seed)
res_F2 <- run_reddyproc_one(file_F2,   "Method_F2", cfg$seed)

comparison <- bind_rows(res_O, res_D, res_E, res_F2) %>%
  mutate(
    RecoGPP_DT = Reco_DT / GPP_DT,
    RecoGPP_NT = Reco_NT / GPP_NT
  )

# ---------------------------------------------------------------
# 6) PAPER_Table1_comparison.csv
# ---------------------------------------------------------------
cat("== STEP 6: Write PAPER_Table1_comparison.csv (code1-style) ==\n")

write.csv(comparison,
          file.path(cfg$out_dir, "tables", "PAPER_Table1_comparison.csv"),
          row.names = FALSE)
print(comparison)

# ---------------------------------------------------------------
# 7) OVB decomposition
# ---------------------------------------------------------------
cat("== STEP 7: OVB decomposition (Table S5) ==\n")

ovb_table <- function(short_mod, long_mod, dat, omitted_vars, period_label) {
  delta <- coef(short_mod)[["fp_U"]]
  gamma <- coef(long_mod)[["fp_U"]]
  obs_bias <- delta - gamma
  
  rows <- lapply(omitted_vars, function(v) {
    beta <- coef(long_mod)[[v]]
    se_beta <- summary(long_mod)$coefficients[v, "Std. Error"]
    
    aux <- lm(as.formula(paste0(v, " ~ fp_U")), data = dat)
    pi <- coef(aux)[["fp_U"]]
    r2_aux <- summary(aux)$r.squared
    
    data.frame(
      Period = period_label,
      Variable = v,
      Beta = beta,
      SE_Beta = se_beta,
      Pi = pi,
      R2_aux = r2_aux,
      Contribution = beta * pi,
      stringsAsFactors = FALSE
    )
  }) %>% bind_rows()
  
  total <- sum(rows$Contribution, na.rm = TRUE)
  explained <- 100 * total / obs_bias
  
  bind_rows(
    rows,
    data.frame(Period = period_label, Variable = "Total",
               Beta = NA, SE_Beta = NA, Pi = NA, R2_aux = NA, Contribution = total),
    data.frame(Period = period_label, Variable = "Observed(delta-gamma)",
               Beta = NA, SE_Beta = NA, Pi = NA, R2_aux = NA, Contribution = obs_bias),
    data.frame(Period = period_label, Variable = "Explained(%)",
               Beta = NA, SE_Beta = NA, Pi = NA, R2_aux = NA, Contribution = explained)
  )
}

tbl_day <- ovb_table(
  short_mod = mod_D_day,
  long_mod  = mod_E_day,
  dat = day_data,
  omitted_vars = c("Rg", "I(Rg^2)", "Tair"),
  period_label = "Day"
)

tbl_night <- ovb_table(
  short_mod = mod_D_night,
  long_mod  = mod_E_night,
  dat = night_data,
  omitted_vars = c("Tair", "I(Tair^2)"),
  period_label = "Night"
)

write.csv(tbl_day,   file.path(cfg$out_dir, "tables", "Table_S5_OVB_day.csv"),   row.names = FALSE)
write.csv(tbl_night, file.path(cfg$out_dir, "tables", "Table_S5_OVB_night.csv"), row.names = FALSE)

cat("\nDONE. Core outputs written to:\n")
cat(normalizePath(cfg$out_dir), "\n")