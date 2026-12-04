# ERT Inversion Scripts

This project contains pyGIMLi scripts for evaluating regularisation strength and producing ERT inversion models for available survey seasons. The three scripts documented here are in `site-specific-inversions/`:

- `find_optimal_lambda.py` evaluates a smooth inversion over a lambda grid and selects a shared lambda using Chi2 across the supplied seasons.
- `find_optimal_lambda_blocky.py` performs the same analysis using blocky model regularisation.
- `ensemble_lambda_blocky.py` runs blocky inversions over a lambda range and builds an RMSE-weighted model ensemble separately for each season.

These scripts were coded with the aid of an AI agent using ChatGPT 6.

## Environment

The supplied Conda/Mamba environment is named `ert-inversion` and is defined in `environment.yml`. Create and activate it with:

```bash
mamba env create -f environment.yml
mamba activate ert-inversion
```

Required Python packages include pyGIMLi, NumPy, pandas, and Matplotlib. Run the commands below from the project root, or adjust the data paths to match your working directory.

## Shared-Lambda Search

`find_optimal_lambda.py` runs each supplied season across one common lambda grid. Before, during, and after inputs are optional, but at least one is required. The default grid is integer lambda values 4 through 24, inclusive.

For every season and lambda, the script records Chi2, Phi, PhiD, PhiM, and relative RMS. It chooses one lambda for all supplied seasons by minimizing the average squared log-ratio of each season's Chi2 to `--target-chi2` (default 1). This is not simply the minimum raw Chi2. If scores tie, it selects the larger lambda.

Example with all three seasons:

```bash
python site-specific-inversions/find_optimal_lambda.py \
  --before pyGIMLi_files/before_ISM_2023/8_beforeISM.ohm \
  --during pyGIMLi_files/during_ISM_2023/6010_duringISM.ohm \
  --after pyGIMLi_files/after_ISM_2022/6010_afterISM.ohm \
  --name ERT6010_ListiRidge \
  --paradepth 30
```

For a location without during-season data, omit `--during`. Change the lambda candidates with `--lambdas`, for example `--lambdas 1 2 3 4 5 6 8 10 12 16 20 24`. Other useful options are `--target-chi2`, `--max-iter`, `--output-dir`, and `--verbose`.

By default, outputs are written beside the script:

- `<name>_lambda_metrics.csv`: all metrics for each season and lambda, with selection score and selected-lambda flag.
- `<name>_optimal_lambda.csv`: the selected lambda and Chi2 for each season.
- `<name>_lambda_chi2.png`: combined Chi2-versus-lambda curves with the target and selected lambda marked.

## Blocky Shared-Lambda Search

`find_optimal_lambda_blocky.py` has the same inputs, lambda-selection criterion, and outputs as `find_optimal_lambda.py`, but passes `blockyModel=True` to pyGIMLi. Use this to compare blocky and smooth regularisation while keeping the data, lambda grid, and other inversion settings consistent.

Example:

```bash
python site-specific-inversions/find_optimal_lambda_blocky.py \
  --before pyGIMLi_files/before_ISM_2023/8_beforeISM.ohm \
  --during pyGIMLi_files/during_ISM_2023/6010_duringISM.ohm \
  --after pyGIMLi_files/after_ISM_2022/6010_afterISM.ohm \
  --name ERT6010_ListiRidge \
  --paradepth 30
```

Its output files have `_blocky_` in their names, for example `<name>_blocky_lambda_chi2.png`.

## Blocky Lambda Ensemble

`ensemble_lambda_blocky.py` runs a blocky inversion for each lambda and separately for each supplied season, then computes an RMSE-weighted geometric mean of the resistivity models. Each season is processed on its own parameter mesh. All lambda models in one season must use the same cell mesh for the averaging to be valid; the script checks mesh centers during the sweep.

The normalized weights are proportional to:

```text
weight(lambda) = exp(-RelRMS(lambda) / rmse_scale)
```

The default `--rmse-scale` is 10 relative-RMS percentage points. Smaller values concentrate weight more strongly on the lowest-RMS inversion; larger values make weights more even. Since RelRMS is calculated on the inversion data, it may reward overfitting. Treat the ensemble as a summary of the tested models, not proof that its lowest-RMS components are geologically correct. Review the individual fit metrics and, where possible, assess predictions against independent data.

Example:

```bash
python site-specific-inversions/ensemble_lambda_blocky.py \
  --before pyGIMLi_files/before_ISM_2023/8_beforeISM.ohm \
  --during pyGIMLi_files/during_ISM_2023/6010_duringISM.ohm \
  --after pyGIMLi_files/after_ISM_2022/6010_afterISM.ohm \
  --name ERT6010_ListiRidge \
  --paradepth 30 \
  --lambda_min 1 \
  --lambda_max 25
```

The lambda endpoints are included, with unit spacing. Defaults are 4 through 24. The option names currently use underscores: `--lambda_min` and `--lambda_max`. The script also accepts `--rmse-scale`, `--max-iter`, `--output-dir`, and `--verbose`.

For each season, the script writes:

- `<name>_<season>_blocky_ensemble.npz`: lambda values, per-lambda models and metrics, normalized weights, ensemble model, cell centers, and mesh node/triangle connectivity.
- `<name>_<season>_blocky_ensemble_model.csv`: cell coordinates and weighted geometric-mean resistivity.
- `<name>_blocky_ensemble_metrics.csv`: per-season, per-lambda metrics and normalized weights.

The default output directory is `site-specific-inversions/`; set `--output-dir` to choose another location.

## Interpretation Notes

- Lambda balances data fit against model regularization. A lower RMS alone is not sufficient to choose a model, because reducing regularization can fit measurement noise.
- Chi2 values depend on the error estimates and robust data fitting settings. Interpret a target such as Chi2 near 1 in the context of those assumptions.
- The scripts estimate data errors from absolute and relative error terms and enable robust data fitting.
- The standard and blocky lambda-search scripts choose a common lambda across the seasons provided in a single run. The ensemble script instead calculates a separate weighted ensemble for each season.
- Mesh, depth, error, robust-fitting, and iteration settings affect results. When comparing model types or locations, keep these settings consistent unless their effect is being tested deliberately.

## Notebooks

The notebooks directory contains the notebooks used to generate figures for submission.