source(if (file.exists(file.path("R", "io.R"))) file.path("R", "io.R") else file.path("report_code", "R", "io.R"))
source(if (file.exists(file.path("R", "seeeeir_fine_step.R"))) file.path("R", "seeeeir_fine_step.R") else file.path("report_code", "R", "seeeeir_fine_step.R"))

output_dir <- file.path(
  results_dir,
  "direct_fixed_excluded_dow_match_fit_1jun_1nov"
)
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

sigma_obs <- 0.35

fixed_dow <- read.csv(file.path(
  results_dir,
  "direct_exposure_fit_exclude_tuesday_matches",
  "direct_exposure_exclude_tuesday_matches_dow.csv"
))
fixed_dow <- fixed_dow[order(fixed_dow$dow_num), ]
fixed_beta_dow <- fixed_dow$beta_dow_multiplier

daily_beta <- read_beta_daily("additive")
daily_beta$date <- as.Date(daily_beta$date)
fit_dat <- daily_beta[
  daily_beta$date >= analysis_start & daily_beta$date <= analysis_end,
]
fit_dat$observed <- pmax(fit_dat$observed_exposure, 1e-9)
fit_dat <- add_calendar_fields(fit_dat)

n_week <- max(fit_dat$week_id)
n_match <- length(match_dates)
match_rows <- match(match_dates, fit_dat$date)

state0 <- read_initial_state()
N_eff <- sum(state0)

parts_from_par <- function(par) {
  log_week <- par[seq_len(n_week)]
  match_value <- par[n_week + seq_len(n_match)]

  beta_week <- exp(log_week)
  beta_baseline <- beta_week[fit_dat$week_id] *
    fixed_beta_dow[fit_dat$dow_num]

  beta_match <- rep(0, nrow(fit_dat))
  beta_match[match_rows] <- match_value

  list(
    beta_week = beta_week,
    beta_dow = fixed_beta_dow,
    beta_baseline = beta_baseline,
    beta_match = beta_match,
    match_value = match_value,
    beta_values = beta_baseline + beta_match
  )
}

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
      date = fit_dat$date[tt],
      beta = beta_values[tt],
      expected_observed = max(day$exposure, 1e-9),
      I_inflow = day$I_inflow,
      infectious_prevalence_start = state[["I"]],
      S_start = state[["S"]],
      row.names = NULL
    )

    state <- day$state
  }

  do.call(rbind, rows)
}

objective <- function(par) {
  parts <- parts_from_par(par)
  sim <- simulate_window(parts$beta_values)
  -sum(dlnorm(
    fit_dat$observed,
    meanlog = log(sim$expected_observed),
    sdlog = sigma_obs,
    log = TRUE
  ))
}

start_week <- as.numeric(tapply(
  log(pmax(fit_dat$daily_beta / fixed_beta_dow[fit_dat$dow_num], 1e-9)),
  fit_dat$week_id,
  median
))
start_match <- pmax(
  fit_dat$daily_beta[match_rows] -
    exp(start_week[fit_dat$week_id[match_rows]]) *
      fixed_beta_dow[fit_dat$dow_num[match_rows]],
  0
)
start <- c(start_week, start_match)

lower <- c(
  start[seq_len(n_week)] - log(3),
  rep(0, n_match)
)
upper <- c(
  start[seq_len(n_week)] + log(3),
  pmax(start[n_week + seq_len(n_match)] * 3 + 0.5, 3)
)
fit <- coordinate_refine(
  par = start,
  objective = objective,
  lower = lower,
  upper = upper,
  tolerance = function(idx) if (idx <= n_week) 1e-3 else 1e-2,
  cycles = 10
)

fit_parts <- parts_from_par(fit$par)
fit_sim <- simulate_window(fit_parts$beta_values)

daily_output <- data.frame(
  model = "direct_fixed_excluded_dow_match_fit_1jun_1nov",
  date = fit_dat$date,
  week_id = fit_dat$week_id,
  dow_num = fit_dat$dow_num,
  day_of_week = fit_dat$day_of_week,
  observed_exposure = fit_dat$observed,
  expected_observed = fit_sim$expected_observed,
  daily_beta = fit_dat$daily_beta,
  beta_week = fit_parts$beta_week[fit_dat$week_id],
  beta_dow = fit_parts$beta_dow[fit_dat$dow_num],
  beta_match = fit_parts$beta_match,
  beta_baseline = fit_parts$beta_baseline,
  fitted_beta = fit_parts$beta_values,
  I_inflow = fit_sim$I_inflow,
  infectious_prevalence_start = fit_sim$infectious_prevalence_start,
  S_start = fit_sim$S_start
)

dow_output <- data.frame(
  model = "direct_fixed_excluded_dow_match_fit_1jun_1nov",
  dow_num = seq_along(dow_names),
  day_of_week = dow_names,
  beta_dow_multiplier = fit_parts$beta_dow
)

match_output <- data.frame(
  model = "direct_fixed_excluded_dow_match_fit_1jun_1nov",
  match_id = paste0("match_", seq_along(match_dates)),
  match_date = match_dates,
  match_label = match_labels,
  beta_match = fit_parts$match_value,
  beta_baseline = fit_parts$beta_baseline[match_rows],
  fitted_beta = fit_parts$beta_values[match_rows],
  daily_beta = fit_dat$daily_beta[match_rows]
)

summary_output <- data.frame(
  model = "direct_fixed_excluded_dow_match_fit_1jun_1nov",
  analysis_start = analysis_start,
  analysis_end = analysis_end,
  elapsed_days = as.integer(analysis_end - analysis_start),
  n_inclusive_dates = nrow(fit_dat),
  convergence_code = fit$convergence,
  objective_value = fit$value,
  observed_exposure_total = sum(daily_output$observed_exposure),
  simulated_exposure_total = sum(daily_output$expected_observed),
  simulated_minus_observed = sum(daily_output$expected_observed) -
    sum(daily_output$observed_exposure),
  simulated_percent_of_observed = 100 * sum(daily_output$expected_observed) /
    sum(daily_output$observed_exposure),
  rmse = sqrt(mean(
    (daily_output$expected_observed - daily_output$observed_exposure)^2
  )),
  log_rmse = sqrt(mean(
    (log(daily_output$expected_observed) -
      log(daily_output$observed_exposure))^2
  ))
)

write_csv_result(
  daily_output,
  output_dir,
  "direct_fixed_excluded_dow_match_fit_1jun_1nov_daily.csv"
)
write_csv_result(
  dow_output,
  output_dir,
  "direct_fixed_excluded_dow_match_fit_1jun_1nov_dow.csv"
)
write_csv_result(
  match_output,
  output_dir,
  "direct_fixed_excluded_dow_match_fit_1jun_1nov_match.csv"
)
write_csv_result(
  summary_output,
  output_dir,
  "direct_fixed_excluded_dow_match_fit_1jun_1nov_summary.csv"
)

print(summary_output)
