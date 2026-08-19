# Weekly Pattern Project

This folder contains the code and data used to reproduce the report analyses. The input data are in `data/`; generated CSV results are in `results/`; generated figures are in `plots/`.

Run the full workflow from the repository root with:

```sh
Rscript report_code/run_all.R
```

or from inside `report_code/` with:

```sh
Rscript run_all.R
```

## Structure

- `R/`: shared configuration and CSV-reading helpers.
- `main/`: analysis scripts that fit or calculate model outputs.
- `plot_scripts/`: plotting scripts that turn generated results into figures.
- `data/`: input data.
- `results/`: generated CSV outputs.
- `plots/`: generated figures.

## Main

- `initial_condition_11-31May.R` estimates the initial SEEEEIR state and reconstructs daily beta from 1 June 2021.
- `generation_time_fit.R` compares SEIR and SEEEEIR generation-time distributions against the reference Weibull distribution.
- `discrete_additive_matchbeta.R` reconstructs daily beta and supplies starting values for the direct fits.
- `direct_exposure_fit_exclude_tuesday_matches.R` estimates day-of-week multipliers while excluding 22 June and 29 June 2021 from the likelihood.
- `direct_fixed_excluded_dow_match_fit_1jun_1nov.R` fixes the day-of-week multipliers from the exclusion fit and refits all match additions with all match dates included. This is the final reported match-effect model.
- `dow_no_dow_forward_1jun_1nov.R` simulates the final fitted model with and without day-of-week multipliers while keeping the initial state, weekly baselines, and match additions fixed.
- `no_match.R` simulates the final two-stage fitted model after removing match-day beta additions.
- `renewal_matrix_resonance.R` calculates growth-rate differences using renewal matrices.

## Plots

- `generation_time_fit.R` plots the Weibull, SEIR, and SEEEEIR generation-time distributions.
- `direct_fixed_excluded_dow_match_fit_1jun_1nov.R` plots the final empirical-versus-simulated trajectory.
- `direct_fixed_dow_bars.R` plots the final fixed day-of-week multipliers.
- `dow_no_dow_forward_1jun_1nov.R` plots empirical exposure with the with-DOW and no-DOW forward simulations.
- `E_I_prev_no_match.R` plots fitted transmission and infectious prevalence with and without final match additions.
- `hart_delta_generation_time.R` plots the current Weibull target against the retained Hart et al. Delta intrinsic generation-time curve.
- `randomisation_density_no_bootstrap.R` validates the retained no-bootstrap randomisation summary and refreshes the retained density figure. The full randomisation sample used to draw that density is not present in `report_code`.

## Report figure mapping

- `figures/image2.png`: generated from `main/generation_time_fit.R` and `plot_scripts/generation_time_fit.R`.
- `figures/final_two_stage_direct_fit.png`: generated from `main/direct_fixed_excluded_dow_match_fit_1jun_1nov.R` and `plot_scripts/direct_fixed_excluded_dow_match_fit_1jun_1nov.R`.
- `figures/dow_no_dow_forward_1jun_1nov.png`: generated from `main/dow_no_dow_forward_1jun_1nov.R` and `plot_scripts/dow_no_dow_forward_1jun_1nov.R`.
- `figures/no_match_counterfactual.png`: generated from `main/no_match.R` and `plot_scripts/E_I_prev_no_match.R`.
- `figures/discrete_additive_matchbeta_dow.png`: generated from `results/direct_fixed_excluded_dow_match_fit_1jun_1nov/direct_fixed_excluded_dow_match_fit_1jun_1nov_dow.csv` and `plot_scripts/direct_fixed_dow_bars.R`.
- `figures/density_cumexposure_additive_no_bootstrap.png`: retained as a final report figure by `plot_scripts/randomisation_density_no_bootstrap.R`. The no-bootstrap randomisation summary is in `results/no_match/randomisation_no_bootstrap_cumexposure_summary.csv`; the full randomised distribution used to draw the density curve was not present in `report_code`.
- `figures/hart_delta_vs_weibull_generation_time.png`: generated from `results/hart_delta_vs_weibull_generation_time.csv` and `plot_scripts/hart_delta_generation_time.R`.

`sync_report_figures.R` copies the generated `report_code/plots/` figures into `manuscript/latex_report/figures/` under the filenames used by the report. `verify_report_outputs.R` checks the generated CSV values against the rounded values described in the report text and tables.
