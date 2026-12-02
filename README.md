# urban-EC-O3-workflow

A transferable, site-agnostic R workflow for urban eddy covariance diagnostics.

- **Module A** separates anthropogenic carbon emissions (ACE) from measured NEE, computes FULLFP footprint fractions, decomposes OVB, and reruns REddyProc after ACE correction.
- **Module B** quantifies ozone effects on GPP using AOT40 windows, SEM, verification strategies, and optional DLNM diagnostics.
- **Module C** fits GAM dose-response relationships and estimates seasonal/annual GPP loss with uncertainty.

The repository contains no real site data. Place private inputs under `data/input/` according to `data/README_data_manifest.md`, or use `config/local.R` to override paths.

## 0. Contact

Main Contact Information

- Name: Fang Zhang
- Institution: Shenzhen Key Laboratory of Organic Pollution Prevention and Control, School of Eco-Environment, Harbin Institute of Technology (Shenzhen), Shenzhen, 518055, PR China
- Email: [zhangfang2021@hit.edu.cn]

Alternate Contact Information

- Name: Haiyang Liu
- Institution: Shenzhen Key Laboratory of Organic Pollution Prevention and Control, School of Eco-Environment, Harbin Institute of Technology (Shenzhen), Shenzhen, 518055, PR China
- Email: [haiyangliu@hit.edu.cn]


## 1. Repository layout

```text
urban-EC-O3-workflow/
├─ README.md
├─ renv.lock
├─ requirements.R
├─ config/
│  ├─ local.R.example
│  └─ demo.R.example        # written by make_demo_data.R
├─ data/
│  ├─ README_data_manifest.md
│  └─ demo/                  # generated synthetic data, not tracked
│  └─ input/                 # real site data
├─ scripts/
│  ├─ 00_workflow_config.R
│  ├─ run_full_workflow.R
│  ├─ make_demo_data.R
│  ├─ moduleA/
│  │  ├─ 01_ModuleA_ACE_OVB_minimal.R
│  │  └─ 02_ModuleA_rerun_REddyProc_methods_D_E_F2.R
│  ├─ moduleB_moduleC/
│  │  ├─ 03_ModuleB_verification_analysis.R
│  │  ├─ 04_ModuleB_window_scan_DLNM_optional.R
│  │  ├─ 05_ModuleC_7d_linear_GAM_loss.R
│  │  └─ 06_ModuleC_GAM_deep_diagnostics_optional.R
│  └─ publication/
│     └─ 07_make_Fig4_Fig5_P1P2_tables.R
├─ outputs/
│  ├─ moduleA/
│  ├─ moduleB/
│  ├─ moduleC/
│  └─ publication_figures/
└─ tests/
```

## 2. Installation

### Option A: ordinary package installation

```r
source("requirements.R")
```

### Option B: renv

`renv.lock` is a reproducibility template. It records the intended R repository but does not claim that package versions have been validated in this environment. After installing `renv`, create the site-specific lockfile with:

```r
install.packages("renv")
renv::init(bare = TRUE)
renv::restore(lockfile = "renv.lock")
renv::snapshot()
```

Core packages:

```text
dplyr, tidyr, lubridate, ggplot2, zoo, terra,
REddyProc, mgcv, car, boot, patchwork, scales
```

Optional packages:

```text
lavaan, dlnm, gratia
```

## 3. Data inputs

The expected real-data filenames are:

```text
data/Landuse_footprint_area.tif
data/REddyProc_output_QC_spike_filtered.csv
data/EddyPro_raw_output.csv
data/REddyProc_input_data.csv
data/Reddyproc_output_Method_D_with_O3.csv
```

Their purpose and required columns are documented in:

```text
data/README_data_manifest.md
```

The Method-D-with-O3 file is an explicit input to Module B/C. The one-command runner does not invent or silently merge an O3 series. If that file is absent, Module A finishes and Module B/C/publication stages are skipped with a warning.

## 4. Scientific defaults

```text
zm = 16.92 m
z0 = 0.44 m
d = 4.78 m
FULLFP domain = ±500 m
grid resolution = 5 m
land-use codes = 1, 2, 4, 8
Urban = code 8
fpV = 1 - fpU
Daytime = Rg > 10 W m-2
Wake sector = 247.5° ≤ WD < 292.5°
NEE outlier = |NEE| > 50 umol m-2 s-1
AOT40 threshold = 40 ppb
u* bootstrap = 500
DTS = 48
seed = 42
```

## 5. Run the complete workflow

From the repository root:

```r
source("run_full_workflow.R")
```

The runner executes:

```text
Module A ACE/OVB/FULLFP preparation
Module A seeded REddyProc reruns
Module B verification/window/SEM
Optional DLNM
Module C GAM and annual GPP loss
Optional GAM deep diagnostics
Figure 4 and Figure 5 publication outputs
```

The scripts are also independently runnable in the same order:

```r
source("scripts/moduleA/01_ModuleA_ACE_OVB_minimal.R")
source("scripts/moduleA/02_ModuleA_rerun_REddyProc_methods_D_E_F2.R")
source("scripts/moduleB_moduleC/03_ModuleB_verification_analysis.R")
source("scripts/moduleB_moduleC/04_ModuleB_window_scan_DLNM_optional.R")
source("scripts/moduleB_moduleC/05_ModuleC_7d_linear_GAM_loss.R")
source("scripts/moduleB_moduleC/06_ModuleC_GAM_deep_diagnostics_optional.R")
source("scripts/publication/07_make_Fig4_Fig5_P1P2_tables.R")
```

## 6. Module A outputs

```text
outputs/moduleA/reddyproc_input_ACE_D_differential.csv
outputs/moduleA/reddyproc_input_ACE_E_env_controlled.csv
outputs/moduleA/reddyproc_input_ACE_F2_night_gamma_24h.csv
outputs/moduleA/tables/PAPER_Table1_comparison.csv
outputs/moduleA/tables/Table_S5_OVB_day.csv
outputs/moduleA/tables/Table_S5_OVB_night.csv
outputs/moduleA/REddyProc_results/reddyproc_output_Original.csv
outputs/moduleA/REddyProc_results/reddyproc_output_Method_D.csv
outputs/moduleA/REddyProc_results/reddyproc_output_Method_E.csv
outputs/moduleA/REddyProc_results/reddyproc_output_Method_F2.csv
```

The footprint cache is:

```text
outputs/moduleA/intermediate/footprint_fractions_cache_code1style.rds
```

The cache records the `DateTime` order and stops when the cached rows do not match the current valid-data filter.

## 7. Module B/C and publication outputs

```text
outputs/moduleB/T3-1_window_scan_results.csv
outputs/moduleB/T3-2_SEM_results.csv
outputs/moduleB/T3-3_GAM_smooth_AOT40_7d.csv
outputs/moduleB/DLNM_status.txt
outputs/moduleC/T4-1_seasonal_effects.csv
outputs/moduleC/T4-2_MC_annual_GPP_loss.csv
outputs/moduleC/GAM_deep_diagnostics.csv
outputs/publication_figures/Fig4_verification.png
outputs/publication_figures/Fig5_seasonal_loss.png
```

If `lavaan`, `dlnm`, or `gratia` is not installed, the corresponding optional diagnostic is skipped or written with an explicit status file. The core Module B/C run remains separate from those optional diagnostics.

## 8. Demo workflow

Generate synthetic data and a 201 × 201 aligned raster:

```r
source("scripts/make_demo_data.R")
file.copy("config/demo.R.example", "config/local.R", overwrite = TRUE)
source("scripts/run_full_workflow.R")
```

A small synthetic demo dataset is included under `data/demo/` for file-contract inspection and can be regenerated by the script. The demo contains 120 days of synthetic half-hour data because REddyProc requires at least 90 days. It calls the actual FULLFP and REddyProc code when the required packages are installed. It is an interface test only and must not be used for scientific claims.

## 9. Tests

Run the structural checks:

```bash
Rscript tests/test_syntax.R
Rscript tests/test_input_contract.R
```

Run the demo end-to-end test after installing heavy dependencies:

```bash
Rscript tests/test_demo_end_to_end.R
```

The demo test reports `SKIPPED` rather than `PASSED` if `terra` or `REddyProc` is unavailable.

## 10. Citation

If you find this repository helpful, please cite our paper:

A transferable three-module diagnostic framework for urban eddy covariance: Separating anthropogenic CO2 contributions and unmasking ozone damage to carbon sinks. Agricultural and Forest Meteorology (under review).

## 11. Reproducibility and limitations

- FULLFP requires the land-use raster to be aligned to the configured grid.
- A Method-D-with-O3 file must be supplied for Module B/C; the workflow does not fabricate O3.
- Code parsing, demo execution, and real-data analysis are separate validation levels.
- The generated demo is synthetic and does not validate scientific site results.

## 12. License
This project is licensed under the MIT License - see the [LICENSE](LICENSE) file for details.
