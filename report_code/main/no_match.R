source(if (file.exists(file.path("R", "io.R"))) file.path("R", "io.R") else file.path("report_code", "R", "io.R"))
source(if (file.exists(file.path("R", "seeeeir_fine_step.R"))) file.path("R", "seeeeir_fine_step.R") else file.path("report_code", "R", "seeeeir_fine_step.R"))

dir.create(no_match_dir, recursive = TRUE, showWarnings = FALSE)

final_fit_path <- file.path(
  results_dir,
  "direct_fixed_excluded_dow_match_fit_1jun_1nov",
  "direct_fixed_excluded_dow_match_fit_1jun_1nov_daily.csv"
)
if (!file.exists(final_fit_path)) {
  stop(
    "Run main/direct_fixed_excluded_dow_match_fit_1jun_1nov.R ",
    "before the no-match counterfactual."
  )
}

beta_dat <- read.csv(final_fit_path, stringsAsFactors = FALSE)

beta_dat$date <- as.Date(beta_dat$date)

beta_dat <- beta_dat[beta_dat$date >= analysis_start & beta_dat$date <= analysis_end, ]
beta_dat <- beta_dat[order(beta_dat$date), ]
beta_dat$beta_baseline_dow <- beta_dat$beta_baseline
beta_dat$beta_event_addition <- beta_dat$beta_match
beta_dat$beta_fitted <- beta_dat$fitted_beta

state0 <- read_initial_state()
N_eff <- sum(state0)

simulate_seeeeir <- function(beta_values) {
  state <- state0
  rows <- vector("list", length(beta_values))

  for (tt in seq_along(beta_values)) {
    day <- simulate_seeeeir_day(
      state = state,
      beta = beta_values[tt],
      N_eff = N_eff
    )

    rows[[tt]] <- data.frame(
      date = beta_dat$date[tt],
      beta = beta_values[tt],
      transmission = day$exposure,
      I_inflow = day$I_inflow,
      infectious_prevalence = state[["I"]],
      S = state[["S"]],
      E1 = state[["E1"]],
      E2 = state[["E2"]],
      E3 = state[["E3"]],
      E4 = state[["E4"]],
      I = state[["I"]],
      R = state[["R"]],
      row.names = NULL
    )

    state <- day$state
  }

  do.call(rbind, rows)
}

with_matches <- simulate_seeeeir(beta_dat$beta_fitted)
no_matches <- simulate_seeeeir(beta_dat$beta_baseline_dow)

comparison <- merge(
  with_matches[, c("date", "beta", "transmission", "I_inflow", "infectious_prevalence")],
  no_matches[, c("date", "beta", "transmission", "I_inflow", "infectious_prevalence")],
  by = "date",
  suffixes = c("_with_matches", "_no_matches")
)
comparison$beta_baseline_dow <- beta_dat$beta_baseline_dow
comparison$beta_match_removed <- beta_dat$beta_event_addition
comparison$transmission_difference <- (
  comparison$transmission_with_matches - comparison$transmission_no_matches
)
comparison$I_inflow_difference <- comparison$I_inflow_with_matches - comparison$I_inflow_no_matches

write_csv_result(
  comparison,
  no_match_dir,
  "daily_beta_EI_profile_nomatch.csv"
)

summary_output <- data.frame(
  model = "direct_fixed_excluded_dow_match_fit_1jun_1nov_no_match",
  analysis_start = analysis_start,
  analysis_end = analysis_end,
  observed_exposure_total = sum(beta_dat$observed_exposure),
  with_match_total = sum(comparison$transmission_with_matches),
  no_match_total = sum(comparison$transmission_no_matches),
  difference = sum(comparison$transmission_with_matches) -
    sum(comparison$transmission_no_matches),
  no_match_percent_of_with_match =
    100 * sum(comparison$transmission_no_matches) /
      sum(comparison$transmission_with_matches),
  difference_percent_of_with_match =
    100 * (
      sum(comparison$transmission_with_matches) -
        sum(comparison$transmission_no_matches)
    ) / sum(comparison$transmission_with_matches),
  no_match_percent_of_observed =
    100 * sum(comparison$transmission_no_matches) /
      sum(beta_dat$observed_exposure),
  with_match_percent_of_observed =
    100 * sum(comparison$transmission_with_matches) /
      sum(beta_dat$observed_exposure)
)

write_csv_result(
  summary_output,
  no_match_dir,
  "no_match_summary.csv"
)

print(summary_output)
