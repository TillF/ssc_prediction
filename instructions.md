# Processing Discharge and SSC-Data for Sedigraph-Reconstruction and Sediment Yield Calculation

Technical documentation. Revised: 14.12.2026.

Ref.: Zimmermann, A., Francke, T., & Elsenbeer, H. (2012). Forests and erosion: Insights from
a study of suspended-sediment dynamics in an overland flow-prone rainforest catchment.
*Journal of Hydrology*, 428-429, 170-181. doi:10.1016/j.jhydrol.2012.01.039

Knowledge requirements: read and understand the methodology of the referenced paper.

Software requirements: R (r-project.org), packages **randomForest** and **quantregForest** (>= 0.3-5, checked at runtime by `call_mc.R`).

    install.packages(c("randomForest", "quantregForest"))

## General advice

- Process the numbered directories step-by-step. Where an adjustment is needed, the
  relevant line is referred to with a `##tag` that can be searched for in the source.
- Use **relative paths**. At the very beginning of every step, change R's working
  directory to the directory that contains the script for that step (in R:
  File -> Change Directory), i.e. run each script from inside its own numbered folder.
- All directories and their scripts must be executed in the numbered/alphabetical
  order below. Scripts only see each other's products if the folder names are kept exactly.
- In general, modifications are only needed in the mentioned scripts and passages. Do not
  change anything else unless you have good reason.

## Steps

### 0. Data preparation

Provide CONTINUOUS data for discharge, rainfall and INTERMITTENT SSC in `0_data/`:

- discharge: `0_data/H1_discharge.txt` (date + discharge, one gauge)
- rainfall: `0_data/TESP_..._....txt` (date + one column per rain gauge)
- ssc: `0_data/H1_ssc.txt` (date + ssc, intermittent samples)

Use the existing files in `0_data/` as templates and **check the column names**.

> **IMPORTANT - the three series MUST overlap in time.** The predictor generator
> (step 2) builds one contiguous 5-minute time line over the UNION of the rainfall
> and discharge ranges, then left-joins the SSC onto it. If the series do not share
> a common time span, every row with an SSC value carries NAs in the rain/discharge
> predictors and step 4 drops them, leaving **zero training rows**.
>
> The current `0_data/` files now form a consistent example: rainfall and discharge
> both span **01.06.2008 - 31.12.2008** (see "Example data"), and the SSC samples of
> `H1_ssc.txt` that fall inside this window (128 samples) are used for training.
> For your own data, make sure rainfall and discharge cover the SSC period before
> running steps 3-5. Note that the union grid of rainfall and discharge also defines
> the amount of work in step 2 - keep the window as small as possible for a quick
> example run.

### 1. General settings (`settings.R`)

- `tres`: temporal resolution of the input files and desired output [minutes]; the
  example data is 5-minute, so `tres = 5`.
- `precip_data_file` / `discharge_data_file` / `ssc_data_file`: file names relative to
  the repo root (every step sources `../settings.R` from its own folder).
- `fmt_precip` / `fmt_discharge` / `fmt_ssc`: the exact format of the date column in
  each file, e.g. `"%d.%m.%Y %H:%M"`. These MUST match the input files exactly.
- Paths use forward slashes (`/`); this also works on Windows in R.

### 2. Generation of ancillary predictors (`2_predictor_generation/runme.R`)

- In `runme.R` adjust the "##settings for ancillary predictors" block: names of the
  primary predictors (rain gauges + discharge) and the number of aggregation levels /
  the aggregation factor. The table must be in a format the code can read.
- More predictors and more aggregation levels increase memory use and runtime.
- If ANY series (or its derived columns) has NODATA values at a timestep, that timestep
  cannot be used for training or prediction. If you lose a lot of training data in step 4,
  successively remove predictors that carry little explanatory power or many gaps, and repeat.
- Run `runme.R`. It produces `ancillary_data_<tres>.RData` (full series) and
  `ancillary_data_<tres>_train_ssc.RData` (subset that has SSC values) plus `.txt`
  copies for inspection. The downstream steps use the binary (`.RData`) versions, so
  the `.txt` files may be deleted after checking them (correct column names, few NAs -
  some at the very start are OK). For long time windows the full `.txt` dump can be
  hundreds of MB - keep it out of version control.

### 3. Record selection from very large training data sets (`3_record_selection_discharge_model`)

Thins out excessively large training sets so that model generation does not become
bloated. **Not needed for reasonably sized datasets**: if step 4 runs fast enough for
you, simply skip this folder and go to step 4. (The folder is intentionally empty in
this repository - step 4 reads the step-2 output directly.)

### 4. Model building and validation (`4_model_building/runme.R`)

Builds a Random Forest (RF) and a Quantile Regression Forest (QRF) model for SSC and
reports their performance.

In `settings.R`, adjust the parameters under `##4_model_building`:

- `mtrybest`: `"tune"` auto-tunes the RF mtry (slow); set a fixed integer for a fast run.
- `importance`: `TRUE` estimates and plots variable importance (RF only).
- `dontuse_cols`: predictor column names to exclude (e.g. add low-importance columns
  from a previous iteration).
- `doplot`: enable/disable validation plots (set `FALSE` to run headless).
- `n_valid_periods`: number of validation periods for n-fold cross-validation
  (`0` = single quick build without cross-validation).
- `replaceNAs`: replacing NAs by -999 MAY help when there are large data gaps.

`runme.R` builds: a quick RF (no CV), an RF with NAs replaced (to test whether extra
training data helps), a QRF, and finally the "real" RF and QRF models.
The QRF model is saved as `model_ssc.RData`; this is what step 5 applies (only a QRF
can be used in the MC routine of step 5).

For fine-tuning: enable `importance`, inspect the variable-importance plots, add the
least useful predictors to `dontuse_cols`, and repeat.
Optional: `runme4.R` builds an ensemble of models with perturbed observations
(`model_ssc_multi.RData`) if you want to mimic observation uncertainty.

### 5. Model application (`5_model_application/`)

Applies the QRF model from step 4 in Monte-Carlo mode and computes sediment yields
for the selected flood periods.

- Edit `5_model_application/flood_numbering.txt`: the time sub-periods (events, months,
  years) for which yields are computed. Columns (tab-separated): `Location`,
  `individual_flood_number`, `general_flood_number`, `begin`, `end`; dates in
  `"%d.%m.%Y %H:%M"`. These periods MUST fall inside the range of the data you have.
- In `settings.R` (`##5_model_application`):
  - `n_slaves`: number of parallel workers (1 for a single local run).
  - `flood_periods`: which flood numbers from `flood_numbering.txt` to treat (e.g. `1:3`).
  - `do_interfloods`: also treat the periods between the floods.
  - `nrealisations`: number of Monte-Carlo realisations per timestep (lower for a quick test).
- Run `replicate_dirs.R` in `5_model_application/`: it creates `MC_01` (and `MC_02`, ...)
  from the `./templ` template and writes a `conf.txt` into each.
- Then run `call_mc.R` inside each generated folder (or `start_jobs.sh` to submit PBS
  jobs). Each `MC_xx` folder produces:
  - `flood_periods_quantForest_<gauge>.txt` (per-period sediment yield + CI)
  - `flood_periods_quantForest_<gauge>_ssc_q.txt` (reconstructed hydro/sedigraph)
  - `flood_periods_quantForest_<gauge>_hist<N>.txt` (yield histogram per period)

  Dates in the reconstructed series are written as `"%Y-%m-%d %H:%M"`.
- Note: `call_mc.R` only loads the SSC model. If a discharge QRF
  (`model_discharge.RData` / `model_discharge_multi.RData`) is also available it is used
  to simulate discharge as well; otherwise the observed discharge series is used directly.

### 6. Visualisation of results (`6_visualise_results/`)

Scripts that need to be adapted to your specific problem:

- `plot_durationcurves.R`: merged duration curves of water and sediment flux
  (creates `../5_model_application/merged_series.RData`).
- `plot_durationcurves1.R` / `plot_durationcurves2.R`: per-year duration curves + sediment-yield metrics.
- `visualize_SSYvsRain*.R`: sediment yield versus rainfall.

These open interactive graphics via `windows()`/`x11()` and use `identify()`; run them
in an environment with a display. The core computation (reading MC output, flood
numbering, per-year statistics) runs headless.

## Example data (running example)

The committed `0_data/` files form a **consistent, small running example**:

- `H1_ssc.txt` is the unchanged real record (SSC samples Jun 2008 - Dec 2010).
- `TESP_5minres_2007_2010.txt` is **fake**: the original rainfall record only spanned
  Jan-Mar 2007, so the real 2007 rain season (61 days, all 20 gauges) was tiled
  back-to-back. Rainfall is thus continuous and seasonally realistic (it repeats
  roughly every 61 days), but it is **not** real rainfall. Fine for testing the
  pipeline, **not** for science.
- `H1_discharge.txt` (real record, 5-min) and the rainfall file are truncated to the
  **01.06.2008 - 31.12.2008** window (the SSC record contains no 2009 samples).
  Step 2 builds its time grid over the union of rainfall and discharge, so both had
  to be truncated to keep the example small and step 2 fast. Inside this window,
  128 of the 266 SSC samples fall and form the step-4 training set. For real
  applications use your full data records.

The example `flood_numbering.txt` defines one period covering the window
(01.06.2008 - 01.01.2009), selected via `flood_periods = 1` in `settings.R`. For a
faster local run you can lower `nrealisations` in step 5.

The committed `2_predictor_generation/ancillary_data_5*.RData` and
`4_model_building/model_ssc.RData` files were generated from exactly this example
window, so steps 4 and 5 can be run as-is. Regenerate them (step 2, step 4) whenever
you replace or extend the data in `0_data/`.

A fully self-contained copy of the pipeline with small synthetic data (all steps
pre-run, outputs included) is in `smoke_test/` - see `smoke_test/README.md`.

## Known limitations / notes

- The shipped rainfall file is fake (tiled 2007 season, see above). Replace it with
  real rainfall data for any real application.
- The committed ancillary data and model files are derived from the small example
  window above. They are committed so the repository stays runnable without a step-2
  run; the large ASCII dump `ancillary_data_5.txt` that step 2 also writes is
  intentionally **not** committed (it exceeds GitHub's file-size limit for long
  windows).
- Step 3 is optional (empty folder).
- `6_visualise_results` scripts are interactive (display + `identify()` required).

## Fixes applied in this revision (code only; no change to intended behaviour)

- `4_model_building/runme.R`: now sources `build_validate_model2.R` (the current
  implementation that accepts the arguments `runme.R` passes) instead of the obsolete
  `build_validate_model.R`.
- `4_model_building/runme4.R`: corrected the training-data path to
  `../2_predictor_generation/...` (there is no `3_predictor_generation` folder).
- `5_model_application/templ/call_mc.R`: initialise `qrf_model_ssc`/`qrf_model_discharge`
  before loading, so the MC routine no longer fails with
  `object 'qrf_model_discharge' not found`; also fixed a log line that printed the wrong
  model file name.
- `6_visualise_results/plot_durationcurves*.R`: read the reconstructed-series dates with
  `"%Y-%m-%d %H:%M"` to match what step 5 writes (the old format `"%Y-%m-%d %H:%M:%S"`
  returned `NA`).
- `6_visualise_results/plot_durationcurves.R`: repaired an unbalanced parenthesis that
  made the file unparseable.
- `settings.R`: point at the 5-minute example data files that exist, with the correct
  date format (`"%d.%m.%Y %H:%M"`) and forward slashes.
