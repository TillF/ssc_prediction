# smoke_test – self-contained running example (synthetic data)

This is a complete, **self-contained copy** of the pipeline that was executed
end-to-end as a smoke test. It works out of the box (no external data needed)
because it contains its own small, mutually consistent synthetic data set in
`0_data/` (3 rain gauges + discharge, 2010-06-01 to 2010-07-10, 5-min, and 118
intermittent SSC samples).

Contents (the same numbered structure as the main project):

| dir | role |
|---|---|
| `0_data/` | synthetic `TESP_5minres_synthetic.txt`, `H1_discharge_synthetic.txt`, `H1_ssc_synthetic.txt` |
| `2_predictor_generation/` | already contains the generated `ancillary_data_5*.RData` |
| `4_model_building/` | already contains `model_ssc.RData` (QRF) built from the smoke data |
| `5_model_application/` | already contains `MC_01/` with the Monte-Carlo outputs |
| `6_visualise_results/` | the visualisation scripts |

Its `settings.R` differs from the main project on purpose (marked `#SMOKE`):
synthetic file names, `tres = 5`, reduced aggregation levels (3 instead of 9),
`mtrybest = 3`, `n_valid_periods = 0`, `flood_periods = 1`, `nrealisations = 30`.
Its `flood_numbering.txt` has a single period (01.06.2010-11.07.2010).

## How to re-run the whole example

Run every script from inside its own directory (relative paths!):

    cd 2_predictor_generation && Rscript runme.R
    cd ../4_model_building      && Rscript runme.R
    cd ../5_model_application   && Rscript replicate_dirs.R
    cd MC_01                    && Rscript call_mc.R
    cd ../6_visualise_results  && Rscript plot_durationcurves1.R   # needs a display

Verified outputs of the run: step 2 -> 118 training rows; step 4 ->
`model_ssc.RData`; step 5 -> `MC_01/flood_periods_quantForest_h1*.txt`
(sediment yields + reconstructed hydro/sedigraph); step 6 duration-curve
computation (interactive plot calls `windows()`/`identify()` need a display).
