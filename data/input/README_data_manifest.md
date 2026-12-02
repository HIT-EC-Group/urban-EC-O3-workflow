# Data manifest

Real inputs are private and are not included in the repository. The workflow expects the following filenames under `data/`, unless overridden in `config/local.R`.

## Module A

### `Landuse_footprint_area.tif`

Land-use raster aligned with the FULLFP grid. With the default settings:

```text
domain_size = 500 m
dx_grid = 5 m
expected grid = 201 × 201 cells
```

Codes used by the paper-consistent Module A implementation:

```text
1 = Cropland
2 = Forest
4 = Grassland
8 = Urban/Built-up
```

The four selected classes are normalized internally. The paper definition is:

```text
fpU = fp_Urban
fpV = 1 - fpU
```

### `REddyProc_output_QC_spike_filtered.csv`

Typical required columns:

```text
Year, DoY, Hour, NEE_U50_f, Rg, Tair, VPD, rH,
WS, WD, Ustar, LE, H
```

### `EddyPro_raw_output.csv`

Typical required columns:

```text
date, time, wind_speed, wind_dir, u., L, v_var, H
```

### `REddyProc_input_data.csv`

Baseline REddyProc input:

```text
Year, DoY, Hour, NEE, LE, H, Rg, Tair,
rH, VPD, WS, WD, Ustar
```

## Module B/C

### `Reddyproc_output_Method_D_with_O3.csv`

Required columns are detected among the following names:

```text
sDateTime
GPP_DT_U50 or GPP_U50_f
O3_ppb_f or O3_ppb or O3
Rg_f or Rg
Tair_f or Tair
VPD_f or VPD
WD or WD_f
NEE_U50_f
```

O₃ is interpreted as ppb. VPD is interpreted according to the input convention documented by the user; the supplied Module B/C code uses the selected VPD column without an additional unit conversion.

## QC defaults

```text
Daytime: Rg > 10 W m-2
Wake sector: 247.5° ≤ WD < 292.5°
NEE outlier: |NEE| > 50 umol m-2 s-1
AOT40 threshold: O3 > 40 ppb
Half-hour exposure duration: 0.5 h
```
