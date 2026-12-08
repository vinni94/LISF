# GOES LST / ΔLST data assimilation and CustomNcReader projection support

Branch: `LST_DA`

This branch adds:

1. Assimilation of **GOES-R ABI land surface temperature (LST)** into Noah-MP 4.0.1, either as
   - absolute LST (obs set `"GOES LST"`), which updates model temperatures, or
   - the **morning LST rise ΔLST** (obs set `"GOES dLST"`), which updates soil moisture. ΔLST = LST(sunrise + 1.5 h) to LST(solar noon − 1.5 h), following Hain et al. and Anderson et al. (2012).
2. **Lambert / projected-grid support** for the CustomNcReader (Custom LAI, SSM and VOD observations).
3. Quality-flag handling for **CGLS LAI 300 m V2** in the CustomNcReader.

---

## 1. Summary of changes

### Commits

| Commit | Summary |
|---|---|
| `13b31015` | CustomNcReader: handle CGLS 300 m V2 QFLAG water bit and detect the QFLAG type (8-/16-bit) |
| `9d3f9ec6` | CustomNcReader: support projected (lambert/mercator/polar) LIS observation grids |
| `f90b3370` | GOES ABI LST / ΔLST DA for Noah-MP 4.0.1 (reader, shared obs operator, LSM routines, registration) |

### New files

| File | Description |
|---|---|
| `core/LIS_LSTobsOpMod.F90` | Observation operator shared by the reader and the LSM. Expresses every LST aggregation as a weighted sum of hourly samples (hour keys and weights per obs grid cell). Also provides: NOAA solar timing (sunrise, solar noon, sunset per cell and local solar day); time utilities (seconds since 2000-01-01, hour keys, civil dates); model-side hourly `trad` ring buffers in obs-ensemble space; the daily ΔLST buffer used for composites; and the model predicted observation. |
| `dataassim/obs/GOES_LST/GOESLST_Mod.F90` | Observation reader for both `"GOES LST"` and `"GOES dLST"`. Covers: config parsing; GOES file discovery; GOES-R fixed-grid navigation (inverse and forward) and view zenith angle; pixel QC (DQF, PQI bits, view angle, value range); projection-agnostic regridding to the LIS obs grid (average or nearest); East/West merge; hourly obs ring buffer; all aggregations and their per-cell trigger times; optional CDF / normal-deviate scaling; obs perturbation set-up; and DAOBS output. |
| `dataassim/obs/GOES_LST/goes_lst_create_filelist.c` | POSIX `glob` helper that lists GOES files. It is a copy of the SMAP NRT helper with its own symbol name, so it does not depend on the SMAP reader being compiled. |
| `dataassim/obs/GOES_LST/README.md` | This document. |
| `surfacemodels/land/noahmp.4.0.1/da_LST/noahmp401_daLST_Mod.F90` | DA init routines. `noahmp401_daLST_init` (absolute LST) registers the LSM with the obs operator. `noahmp401_dadLST_init` (ΔLST) also initialises the soil-moisture DA. |
| `surfacemodels/land/noahmp.4.0.1/da_LST/noahmp401_diagnose_LST.F90` | Stores Noah-MP `trad` (radiometric surface temperature) once per hour, at the model sampling minute, for each ensemble member. |
| `surfacemodels/land/noahmp.4.0.1/da_LST/noahmp401_getLSTpred.F90` | Predicted observation: the same weighted sum of buffered hourly `trad` that the observation used. |
| `surfacemodels/land/noahmp.4.0.1/da_LST/noahmp401_qc_LSTobs.F90` | Model-based observation screening. Rejects observations where there is rain in the step (> 3e-6 kg m⁻² s⁻¹), SWE > 0.001, snow cover > 0.0001, or soil layer 1 or ground temperature ≤ 273.15 K. |
| `surfacemodels/land/noahmp.4.0.1/da_LST/noahmp401_LSTvars.F90` | State-vector routines for absolute LST: get, set, qc (clip to the Min/Max in the attributes file), update, and scale/descale (identity). States are `tg`, `tv`, `tah` and `tslb(1)`. |

### Modified files

| File | Change |
|---|---|
| `dataassim/obs/CustomNcReader/CustomNcReader_Mod.F90` | **V2 QFLAG** (commit `13b31015`): the bit width is taken from the netCDF type, and the meaning of the water bit follows the `product_version` attribute (V1 vs V2). **Projection support** (commit `9d3f9ec6`), five changes: (1) new `CustomNcReader_obsres_deg` returns the obs grid spacing in degrees; for projected grids it uses `gridDesc(8)` km / 111.195, because `gridDesc(10)` is *truelat1* there. (2) The interpolate-vs-upscale decision is stored once in `use_interp`. (3) For non-latlon grids without configured lat/lon bounds, the input box defaults to the LIS domain extent plus 5 native cells, snapped to the native grid. (4) New `CustomNcReader_get_offsets` reads a sub-box from larger (e.g. global) files using the file's `lat`/`lon` coordinates. It replaces the hard-coded offset of 1 and the exact-size check. (5) The same offset logic now applies to the mean-uncertainty file. |
| `plugins/LIS_pluginIndices.F90` | New obs IDs `LIS_GOESLSTobsId = "GOES LST"` and `LIS_GOESdLSTobsId = "GOES dLST"`. |
| `plugins/LIS_DAobs_pluginMod.F90` | Registers setup, read and write for both obs sets under `#if defined DA_OBS_GOES_LST`. |
| `plugins/LIS_lsmda_pluginMod.F90` | Adds `register_noahmp401_lstda` (temperature states) and `register_noahmp401_dlstda` (soil-moisture states, reusing the `da_soilm` routines). Both register `getLSTpred`, `qc_LSTobs` and `diagnose_LST`. |
| `make/default.cfg` | New section `[DA OBS GOES_LST]` (macro `DA_OBS_GOES_LST`), and `noahmp.4.0.1/da_LST` added to the Noah-MP 4.0.1 DA paths. |

---

## 2. How it works

### 2.1 Observation processing (every model time step)

1. **Hourly LSM sample.** If due, the reader asks the LSM to store its `trad` for the current hour (see 2.3).
2. **File discovery.**
   - Pattern: `<dir>/YYYY/DDD/OR_ABI-L2-LSTC-*_sYYYYDDDHH*.nc`, searched for the current and previous hour.
   - A file is processed in the step in which its **scan start** lies in `(now − ts, now]`.
   - The listing is done on the master processor and broadcast to the others.
3. **Pixel QC.** The QC depends on the ABI LST algorithm version, which is detected per file. In this archive both G16 and G17 switched on **2021 day 232 (20 Aug 2021)**.
   - **v01** (no `PQI` variable): `DQF` is bit-packed (2 invalid input, 4 cloudy, 8 degraded by local zenith angle, 16 water, 32 LST out of range).
     - Pixels with any of the bits 2, 4, 16 or 32 set are rejected.
     - Bit 8 is accepted only if `maximum DQF ≥ 1`.
     - There is no snow/ice or probably-clear information, so snow is screened only by the LSM observation QC.
   - **v02** (`PQI` present): a pixel must pass all of the checks below.
   - `LST` raw value in [9200, 61200] and scaled value in 230–345 K; fill = 65535
   - `DQF ≤ maximum DQF` (0 high, 1 medium, 2 low)
   - `PQI` cloud bits = clear (or probably clear, if allowed)
   - input-data-bad bit = 0 and AOD-out-of-range bit = 0
   - surface type = land; snow/ice only if not excluded; inland water and coastal always rejected.
     Note: the PQI metadata says 0 = land, 64 = snow/ice, but in the actual v02 data the two are
     swapped (64 = snow-free land, 0 = snow/ice), so the code treats 0 as snow.
   - large-view-angle bit = 0 and computed view zenith ≤ maximum
4. **Navigation and regridding.**
   - Pixels are geolocated with the GOES-R PUG fixed-grid equations. The projection parameters are read from each file, so G16, G17 and G18 and different sectors work.
   - The geometry is cached per satellite and recomputed if the fixed grid changes.
   - **average**: valid pixels inside a LIS cell are averaged if `valid / total ≥ minimum valid fraction`. Pixels are assigned to cells with `latlon_to_ij` on the obs-grid projection, so any LIS projection works.
   - **nearest**: each LIS cell takes the GOES pixel at its own lat/lon (forward navigation).
   - **auto** picks average when the obs grid spacing is > 0.02°, otherwise nearest.
5. **East/West merge.** For the same hour, the value with the **smaller view zenith angle** wins.
6. **Hourly buffer.** Merged values are kept, with their exact scan time, in a per-cell ring buffer keyed by hour.

### 2.2 Aggregation and assimilation time (per cell, local solar time)

| Aggregation | Observation | Assimilated at |
|---|---|---|
| `instantaneous` | merged LST of the scan | the step the scan is read |
| `local time snapshot` | LST at hh:mm local solar time (interpolated or nearest) | after the next scan / after the tolerance has passed |
| `daily mean` | mean of valid hours over the local solar day | after the end of the day |
| `daytime mean` | mean of valid hours, sunrise → sunset | after sunset |
| `nighttime mean` | mean of valid hours, sunset → next sunrise | after sunrise |
| `morning rise` | ΔLST = LST(t2) − LST(t1), with t1 = sunrise + offset1 and t2 = noon − offset2 | t2: the step in which the scan after t2 is read (≤ 1 h after t2) |
| `morning rise composite` | mean of valid daily ΔLST over the last N days | same as `morning rise` |

How LST is taken at t1, t2 or the snapshot time:
- `interpolate`: linear between the two clear scans that bracket the target time. They must be at most 1.5 h apart, i.e. adjacent hourly scans.
- `nearest`: the closest clear scan within the tolerance.

Readiness and missing data:
- An event is processed once every active satellite has delivered a scan after the target time, or 2 h after the target at the latest (fallback for missing files).
- Events whose window starts before the run start are skipped, because the hourly buffers are still empty.
- ΔLST is checked against −20…40 K and absolute LST against 230…345 K.

### 2.3 Model counterpart (observation operator)

- Each hour, at the first model step at or after `HH:<model sampling minute>`, Noah-MP `trad` is converted to obs-ensemble space and stored with that hour's key.
- The reader stores, for every obs cell, which hour keys and weights made up the observation. For ΔLST these are +weights at t2 and −weights at t1.
- `getLSTpred` applies the same weights to the model buffer, per ensemble member. Model and observation are therefore sampled at the same clear-sky hours.
- For the composite, the daily model ΔLST is stored per day and averaged over the same days as the observation.
- If a required model sample is missing (e.g. after a restart), the observation is dropped and counted in the log as `dropped (no model samples)`.

### 2.4 State updates

| Obs set | State vector (in this order) | Routines |
|---|---|---|
| `GOES LST` | `Ground Temperature` (tg), `Vegetation Temperature` (tv), `Canopy Air Temperature` (tah), `Soil Temperature Layer 1` (tslb(1)) | `noahmp401_LSTvars.F90` |
| `GOES dLST` | `Soil Moisture Layer 1–4` | existing `da_soilm` routines |

---

## 3. Build

The `[DA OBS GOES_LST]` section in `make/default.cfg` is enabled by default. `make` regenerates `Filepath` and `LIS_plugins.h` automatically when `default.cfg` changes. Do not run `plugins.py` by hand, because the Makefile also appends `../offline`.

```
cd lis/make
source ../../load_modules
make -j 8
```

---

## 4. Configuration (lis.config)

### 4.1 DA block (ΔLST example)

```
Number of data assimilation instances:               1
Data assimilation algorithm:                         "EnKF"
Data assimilation set:                               "GOES dLST"      # or "GOES LST"
Number of state variables:                           4                # 4 SM layers / 4 temperatures
Data assimilation exclude analysis increments:       1                # 1 = obs-only diagnostic run, 0 = DA
Data assimilation output processed observations:     1                # writes DAOBS
Data assimilation output innovations:                1                # writes EnKF/…_innov files
Data assimilation scaling strategy:                  "none"           # "CDF matching" | "Normal deviate scaling" | "Neighbor Anomaly Scaling"
Data assimilation observation domain file:           "./lis_input_9km.nc"

State attributes file:                    "./…/states/attribs.a01.txt"            # SM (dLST) or attribs.goes_lst.txt (LST)
State perturbation attributes file:       "./…/states/pert_attribs.a01.txt"
Observation attributes file:              "./…/observations/attribs.goes_dlst.txt"
Observation perturbation attributes file: "./…/observations/pert_attribs.goes_dlst.txt"
Observation perturbation frequency:       "1hr"
```

### 4.2 Reader options

All labels start with the obs set name: `GOES dLST …` or `GOES LST …`.

| Option | Values / default | Applies to |
|---|---|---|
| `data directory (east):` | path or `none` (default `none`) | all |
| `data directory (west):` | path or `none` (default `none`); at least one directory is required | all |
| `aggregation:` | dLST: `"morning rise"` (default), `"morning rise composite"`<br>LST: `"instantaneous"` (default), `"daily mean"`, `"daytime mean"`, `"nighttime mean"`, `"local time snapshot"` | all |
| `sunrise offset (hours):` | 1.5 — t1 = sunrise + offset | dLST |
| `noon offset (hours):` | 1.5 — t2 = solar noon − offset | dLST |
| `snapshot local time (hour):` | 13 (local solar time) | snapshot |
| `snapshot local time (minute):` | 30 | snapshot |
| `time matching method:` | `"interpolate"` (default) or `"nearest"` | dLST, snapshot |
| `time matching tolerance (minutes):` | 30 | `nearest` only |
| `composite window (days):` | 3 | composite only |
| `composite minimum valid days:` | 1 | composite only |
| `minimum valid hours for mean:` | 6 for daily, 3 for day/night | means |
| `maximum DQF:` | 0 (0 high, 1 medium, 2 low) | all |
| `accept probably clear:` | 0 / 1 (default 0) | all |
| `exclude snow/ice:` | 1 / 0 (default 1) | all |
| `maximum view zenith angle:` | 60 (degrees) | all |
| `regridding method:` | `"auto"` (default), `"average"`, `"nearest"` | all |
| `minimum valid fraction:` | 0.5 — minimum share of valid GOES pixels in a LIS cell | `average` only |
| `model sampling minute:` | 2 — minute after the hour at which model `trad` is sampled; keep it at about the scan start/midpoint | all |
| `model CDF file:` | path | CDF matching / normal deviate |
| `observation CDF file:` | path | CDF matching / normal deviate |
| `CDF variable name:` | `dLST` / `LST` | CDF matching / normal deviate |
| `number of bins in the CDF:` | 100 | CDF matching |
| `use scaled standard deviation model:` | 0 / 1 (default 0) | CDF matching / normal deviate |
| `neighbor climatology file:` | path | Neighbor Anomaly Scaling |
| `neighbor climatology variable name:` | `nonirr_neighbor` | Neighbor Anomaly Scaling |
| `model climatology file:` | path | Neighbor Anomaly Scaling |
| `model climatology variable name:` | `dLST_climatology` / `LST_climatology` | Neighbor Anomaly Scaling |

Example (ΔLST):

```
GOES dLST data directory (east):        /staging/leuven/stg_00024/OUTPUT/vinayakh/GOES_LST/data
GOES dLST data directory (west):        /staging/leuven/stg_00024/OUTPUT/vinayakh/GOES_LST/data_west
GOES dLST aggregation:                  "morning rise"
GOES dLST sunrise offset (hours):       1.5
GOES dLST noon offset (hours):          1.5
GOES dLST time matching method:         "interpolate"
GOES dLST maximum DQF:                  0
GOES dLST accept probably clear:        0
GOES dLST exclude snow/ice:             1
GOES dLST maximum view zenith angle:    60
GOES dLST regridding method:            "auto"
GOES dLST minimum valid fraction:       0.5
GOES dLST model sampling minute:        2
```

### 4.3 Attribute files

**Observation attributes:**

```
#nfields
1
#name  varmin  varmax
GOES dLST                 # or: GOES LST
  -20.0 40.0              #     230.0 345.0
```

**Observation perturbation attributes.** Use std ≈ 1.5 K for ΔLST and ≈ 2 K for LST:

```
#perttype std  std_max  zeromean  tcorr  xcorr ycorr ccorr
GOES dLST
  0   1.5    2.5      1  0   0.0    0.0    1.0
```

**State attributes for `GOES LST`.** The names and order must match exactly:

```
#nfields
4
#name  varmin  varmax
Ground Temperature
  200.0 350.0
Vegetation Temperature
  200.0 350.0
Canopy Air Temperature
  200.0 350.0
Soil Temperature Layer 1
  200.0 350.0
```

**State attributes for `GOES dLST`:** the usual `Soil Moisture Layer 1–4` file.

Note: a perturbation restart (DAPERT) written for soil-moisture states cannot be used with the temperature states. Use `Perturbations start mode: "coldstart"` for `GOES LST`.

### 4.4 CustomNcReader (Custom LAI/SSM/VOD) on projected grids

No new options are needed. The reader now works on lambert, mercator and polar-stereographic LIS domains.

- If `Custom <var> lat/lon min/max:` are **not** given and the LIS projection is not latlon, the input box defaults to the LIS domain extent plus 5 native cells.
- Input files may be larger than the box (e.g. global). The sub-box is located from the file's `lat` (descending) and `lon` coordinates. The box must lie on the file's grid; otherwise LIS stops with an alignment error.
- The log shows the input box and the interpolate/upscale choice.

---

## 5. Outputs and comparing observations with the model

| Output | Content |
|---|---|
| `DAOBS/YYYYMM/LISDAOBS_YYYYMMDDHHMM.a01.d01.1gs4r` | Processed (QC'd, model-screened, scaled if enabled) LST or ΔLST on the LIS grid, at the step it was assimilated |
| `EnKF/YYYYMM/LIS_DA_EnKF_YYYYMMDDHHMM_innov.a01.d01.nc` | `innov_01` = obs − ensemble-mean prediction; `ninnov_01` = normalised innovation |
| log `lisdiag.*` | per file: `valid pixels`, `valid cells`; per step: `observations created`, `dropped (no model samples)` |

- **Model ΔLST (or LST) at the observation:** `model = DAOBS − innov_01` (same timestamp). These values are computed even with `exclude analysis increments: 1`.
- For ΔLST each cell appears at most once per local day, at its own t2. Over CONUS that is roughly 15–20 UTC, so merging all files of a UTC date gives a daily map.
- Do **not** recompute model ΔLST from hourly history output: the history output does not use the per-cell t1/t2 interpolation weights or the clear-sky sampling.

---

## 6. Recommended workflow

1. **Obs-only run**: `scaling strategy: "none"` and `exclude analysis increments: 1`. Produces DAOBS and innovations, i.e. matched obs and model values.
2. **Build CDFs** from these pairs, per cell, with variable name `dLST` or `LST`.
3. **DA run**: `scaling strategy: "CDF matching"` (plus the CDF file options) and `exclude analysis increments: 0`.

### 6.1 Neighbor Anomaly Scaling (irrigation-preserving)

The same scheme as `SMAP(NASA)` `"Neighbor Anomaly Scaling"`. Each observation is referenced to the climatology of the surrounding **non-irrigated** cells, not to its own, and that departure is added to the cell's model climatology:

```
y* = y − nbr_clim(t) + model_clim(t)
```

This is a pure shift per cell and time of year, and the observation error is not rescaled. An irrigated cell that is persistently cooler (smaller ΔLST) than its neighbours keeps that departure. CDF matching against the cell's own climatology would remove it.

Differences from the SMAP version (which uses the UTC model day, `LIS_rc%doy`):
- The time index is taken **per cell** from the local solar day of the observation: the event day for ΔLST, snapshots and means.
- For `instantaneous` LST it also uses the local solar hour of the scan, if the files resolve it.
- A **composite** uses the mean shift over its valid days. Because the shift is linear, this equals compositing shifted daily values.
- Observations are **dropped**, not clipped, if either climatology is undefined or the shifted value leaves the valid range (ΔLST −20…40 K, LST 230…345 K). The counts are logged every step.

Files have the same layout as the SMAP ones, and the core routines `LIS_getCDFattributes_irr` / `read_IrrAnomalyAndClimData` read them:
- variables `(ntimes, ngrid)` on the global obs land grid
- `_FillValue = -9999`
- global attribute `temporal_resolution = ntimes`

| `ntimes` | Index |
|---|---|
| 1 | constant |
| 12 | month |
| 365 / 366 | calendar day of year (leap-aware, as pandas `dayofyear`) |
| 24 | local solar hour (`instantaneous` only) |
| 288 | month × local solar hour, index `(month−1)·24 + hour + 1` (`instantaneous` only) |

Both files must have the same `ntimes`.

Build both files from the obs-only run of step 1 (DAOBS = obs, DAOBS − innov = model):
- `nbr_clim`: the DOY climatology of the GOES ΔLST mean over the k nearest non-irrigated neighbours of each cell, using the same pairing as for SMAP.
- `model_clim`: the model ΔLST DOY climatology of the cell.

```
Data assimilation scaling strategy:                 "Neighbor Anomaly Scaling"
GOES dLST neighbor climatology file:                ./GOES_dLST_nonirr_neighbor_DOY.nc
GOES dLST neighbor climatology variable name:       nonirr_neighbor
GOES dLST model climatology file:                   ./LIS_dLST_climatology_DOY.nc
GOES dLST model climatology variable name:          dLST_climatology
```

Example run setup (9 km lambert domain, western US): `/staging/leuven/stg_00024/OUTPUT/vinayakh/SM_OL_9km`

- `lis.config.goes_dlst[.test]` and `LIS.slurm.goes_dlst.{test,full}`
- `lis.config.goes_lst[.test]` and `LIS.slurm.goes_lst.{test,full}`
- binary `LIS_GOESLST` (symlink to `lis/LIS_GOESLST`)

---

## 7. Caveats and limitations

- **Restarts.** The hourly obs/model buffers and the composite day buffers are not stored in LIS restart files. The first local day (or composite window) after a (re)start produces no observations.
- **Timing offset.** Model `trad` is sampled at the first step ≥ HH:02 (HH:15 with a 15 min step), while the scan is at about HH:02. For ΔLST the offset largely cancels; for absolute morning LST it can cause a bias of a few tenths of a K. A shorter model step reduces it.
- **Solar timing** uses the NOAA fractional-year equations. These agree with the NOAA/Meeus algorithm to within about 2 min for sunrise and 1 min for solar noon. Local time is local *solar* time (longitude × 4 min), not the time zone.
- **Composites** reuse days, so observation errors of consecutive composites are correlated.
- **Memory.** The model buffers need about 4 bytes × obs cells per processor × ensemble size × slots. There are 24 slots for ΔLST, 48 for means, 3 for instantaneous and 6 for snapshot. The amount is logged at start-up.
- **LSM support.** Only Noah-MP 4.0.1 is registered. Other LSMs can use the reader only if they register the `diagnosevars`, `getobspred` and `qcobsstate` routines for these obs IDs.

---

## 8. Verification done

- **GOES navigation** checked against `pyproj` `geos` for G16, G17 and G18 files:
  - lat/lon agree to about 1e-9°
  - forward/inverse round trip agrees to < 1e-10 pixel
  - sub-satellite point maps to (0°, lon₀)
- **Sunrise and solar noon** checked against the NOAA/Meeus solar calculator for 5 CONUS points × 5 dates: max difference 2.1 min (sunrise) and 0.8 min (noon).
- **Build:** LIS builds and links with `DA_OBS_GOES_LST` and Noah-MP 4.0.1 enabled.
- **Not yet done:** test LIS runs (`LIS.slurm.goes_*.test`) are pending.
