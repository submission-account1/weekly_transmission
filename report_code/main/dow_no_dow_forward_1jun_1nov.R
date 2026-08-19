source(if (file.exists(file.path("R", "io.R"))) file.path("R", "io.R") else file.path("report_code", "R", "io.R"))
source(if (file.exists(file.path("R", "seeeeir_fine_step.R"))) file.path("R", "seeeeir_fine_step.R") else file.path("report_code", "R", "seeeeir_fine_step.R"))

output_dir <- file.path(results_dir, "dow_no_dow_forward_1jun_1nov")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

final_fit_path <- file.path(
  results_dir,
  "direct_fixed_excluded_dow_match_fit_1jun_1nov",
  "direct_fixed_excluded_dow_match_fit_1jun_1nov_daily.csv"
)
if (!file.exists(final_fit_path)) {
  stop(
    "Run main/direct_fixed_excluded_dow_match_fit_1jun_1nov.R before dow_no_dow_forward_1jun_1nov.R.",
    call. = FALSE
  )
}

daily <- read.csv(final_fit_path, stringsAsFactors = FALSE)
daily$date <- as.Date(daily$date)
daily <- daily[daily$date >= analysis_start & daily$date <= analysis_end, ]
daily <- daily[order(daily$date), ]

state0 <- read_initial_state()
N_eff <- sum(state0)

simulate_window <- function(beta_values) {
  state <- state0
  rows <- vector("list", length(beta_values))

  for (tt in seq_along(beta_values)) {
    day <- simulate_seeeeir_day(
      state = state,
      beta = beta_values[tt],
      N_eff = N_eff
    )

    rows[[tt]] <- data.frame(
      date = daily$date[tt],
      expected_exposure = day$exposure,
      I_inflow = day$I_inflow,
      infectious_prevalence_start = state[["I"]],
      S_start = state[["S"]],
      row.names = NULL
    )

    state <- day$state
  }

  do.call(rbind, rows)
}

with_dow <- simulate_window(daily$fitted_beta)
no_dow <- simulate_window(daily$beta_week + daily$beta_match)

daily_output <- data.frame(
  date = daily$date,
  observed_exposure = daily$observed_exposure,
  with_dow_exposure = with_dow$expected_exposure,
  no_dow_exposure = no_dow$expected_exposure,
  with_dow_I_inflow = with_dow$I_inflow,
  no_dow_I_inflow = no_dow$I_inflow,
  with_dow_infectious_prevalence = with_dow$infectious_prevalence_start,
  no_dow_infectious_prevalence = no_dow$infectious_prevalence_start,
  beta_with_dow = daily$fitted_beta,
  beta_no_dow = daily$beta_week + daily$beta_match,
  beta_week = daily$beta_week,
  beta_dow = daily$beta_dow,
  beta_match = daily$beta_match
)
daily_output$cumulative_with_dow <- cumsum(daily_output$with_dow_exposure)
daily_output$cumulative_no_dow <- cumsum(daily_output$no_dow_exposure)

summary_output <- data.frame(
  model = "dow_no_dow_forward_1jun_1nov",
  analysis_start = min(daily_output$date),
  analysis_end = max(daily_output$date),
  n_days = nrow(daily_output),
  observed_exposure_total = sum(daily_output$observed_exposure),
  with_dow_total = sum(daily_output$with_dow_exposure),
  no_dow_total = sum(daily_output$no_dow_exposure),
  cumulative_ratio_dow_to_no_dow =
    sum(daily_output$with_dow_exposure) / sum(daily_output$no_dow_exposure),
  cumulative_ratio_no_dow_to_dow =
    sum(daily_output$no_dow_exposure) / sum(daily_output$with_dow_exposure),
  final_day = max(daily_output$date),
  final_day_with_dow = tail(daily_output$with_dow_exposure, 1),
  final_day_no_dow = tail(daily_output$no_dow_exposure, 1),
  final_day_ratio_dow_to_no_dow =
    tail(daily_output$with_dow_exposure, 1) / tail(daily_output$no_dow_exposure, 1),
  final_day_ratio_no_dow_to_dow =
    tail(daily_output$no_dow_exposure, 1) / tail(daily_output$with_dow_exposure, 1)
)

write_csv_result(
  daily_output,
  output_dir,
  "dow_no_dow_forward_1jun_1nov_daily.csv"
)
write_csv_result(
  summary_output,
  output_dir,
  "dow_no_dow_forward_1jun_1nov_summary.csv"
)

print(summary_output)
