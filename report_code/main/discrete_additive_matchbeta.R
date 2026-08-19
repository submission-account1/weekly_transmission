source(if (file.exists(file.path("main", "initial_condition_11-31May.R"))) file.path("main", "initial_condition_11-31May.R") else file.path("report_code", "main", "initial_condition_11-31May.R"))
source(if (file.exists(file.path("R", "io.R"))) file.path("R", "io.R") else file.path("report_code", "R", "io.R"))

dir.create(beta_decomposition_dir, recursive = TRUE, showWarnings = FALSE)

beta_day <- daily_beta[, c("date", "observed", "beta_t", "gamma", "delta")]
beta_day$date <- as.Date(beta_day$date)
beta_day <- beta_day[
  beta_day$date >= analysis_start & beta_day$date <= analysis_end,
]
beta_day <- add_calendar_fields(beta_day)

n_week <- max(beta_day$week_id)
n_match <- length(match_dates)

start_week <- as.numeric(tapply(log(beta_day$beta_t), beta_day$week_id, median))
start_dow <- as.numeric(tapply(
  log(beta_day$beta_t) - start_week[beta_day$week_id],
  beta_day$dow_num,
  median
))
start_dow[is.na(start_dow)] <- 0
start_dow <- start_dow - mean(start_dow)

start_baseline <- exp(start_week[beta_day$week_id] + start_dow[beta_day$dow_num])
start_match <- rep(0, n_match)
for (i in seq_along(match_dates)) {
  row <- beta_day$date == match_dates[i]
  start_match[i] <- max(beta_day$beta_t[row] - start_baseline[row], 0)
}

start <- c(start_week, start_dow[1:6], start_match)

beta_parts <- function(par) {
  log_week <- par[seq_len(n_week)]
  log_dow_free <- par[n_week + seq_len(6)]
  log_dow <- c(log_dow_free, -sum(log_dow_free))
  match_value <- par[n_week + 6 + seq_len(n_match)]

  beta_week <- exp(log_week)
  beta_dow <- exp(log_dow)
  beta_baseline <- beta_week[beta_day$week_id] * beta_dow[beta_day$dow_num]

  beta_match <- rep(0, nrow(beta_day))
  match_rows <- match(match_dates, beta_day$date)
  beta_match[match_rows] <- match_value

  list(
    beta_week = beta_week,
    beta_dow = beta_dow,
    beta_match = beta_match,
    match_value = match_value,
    beta_baseline = beta_baseline,
    fitted_beta = beta_baseline + beta_match
  )
}

loss <- function(par) {
  parts <- beta_parts(par)
  week_baseline <- parts$beta_week[beta_day$week_id]
  sum((beta_day$beta_t - parts$fitted_beta)^2 / pmax(week_baseline, 1e-9))
}

fit <- optim(
  start,
  loss,
  method = "L-BFGS-B",
  lower = c(rep(-Inf, n_week + 6), rep(0, n_match)),
  upper = rep(Inf, n_week + 6 + n_match),
  control = list(maxit = 30000, factr = 1e4, pgtol = 1e-10)
)

fit_beta <- beta_parts(fit$par)

simulate_exposure_from_parts <- function(parts) {
  state <- setNames(initial_state$value, initial_state$compartment)
  exposure <- numeric(nrow(beta_day))
  for (tt in seq_len(nrow(beta_day))) {
    day <- simulate_seeeeir_day(
      state = state,
      beta = parts$fitted_beta[tt],
      N_eff = N_eff,
      gamma = gamma,
      delta = delta
    )
    exposure[tt] <- max(day$exposure, 1e-9)
    state <- day$state
  }
  exposure
}

fit_expected_exposure <- simulate_exposure_from_parts(fit_beta)

direct_exposure_loss <- function(par) {
  parts <- beta_parts(par)
  expected_exposure <- simulate_exposure_from_parts(parts)
  -sum(dlnorm(
    beta_day$observed,
    meanlog = log(expected_exposure),
    sdlog = sigma_obs,
    log = TRUE
  ))
}

direct_lower <- c(
  fit$par[seq_len(n_week)] - log(3),
  fit$par[n_week + seq_len(6)] - log(2),
  rep(0, n_match)
)
direct_upper <- c(
  fit$par[seq_len(n_week)] + log(3),
  fit$par[n_week + seq_len(6)] + log(2),
  pmax(fit$par[n_week + 6 + seq_len(n_match)] * 3 + 0.5, 2)
)
direct_fit <- coordinate_refine(
  par = fit$par,
  objective = direct_exposure_loss,
  lower = direct_lower,
  upper = direct_upper,
  tolerance = function(idx) if (idx <= n_week + 6) 1e-3 else 1e-2,
  cycles = 4,
  message_prefix = "Direct exposure coordinate refinement"
)

direct_fit_beta <- beta_parts(direct_fit$par)
direct_expected_exposure <- simulate_exposure_from_parts(direct_fit_beta)

match_rows <- match(match_dates, beta_day$date)

beta_parts_without_dow <- function(par) {
  log_week <- par[seq_len(n_week)]
  match_value <- par[n_week + seq_len(n_match)]

  beta_week <- exp(log_week)
  beta_baseline <- beta_week[beta_day$week_id]

  beta_match <- rep(0, nrow(beta_day))
  beta_match[match_rows] <- match_value

  list(
    beta_week = beta_week,
    beta_match = beta_match,
    match_value = match_value,
    beta_baseline = beta_baseline,
    fitted_beta = beta_baseline + beta_match
  )
}

start_week_without_dow <- as.numeric(tapply(beta_day$beta_t, beta_day$week_id, median))
start_match_without_dow <- pmax(
  beta_day$beta_t[match_rows] -
    start_week_without_dow[beta_day$week_id[match_rows]],
  0
)
start_without_dow <- c(log(pmax(start_week_without_dow, 1e-9)), start_match_without_dow)

loss_without_dow <- function(par) {
  parts <- beta_parts_without_dow(par)
  week_baseline <- parts$beta_week[beta_day$week_id]
  sum((beta_day$beta_t - parts$fitted_beta)^2 / pmax(week_baseline, 1e-9))
}

fit_without_dow <- optim(
  start_without_dow,
  loss_without_dow,
  method = "L-BFGS-B",
  lower = c(rep(-Inf, n_week), rep(0, n_match)),
  upper = rep(Inf, n_week + n_match),
  control = list(maxit = 30000, factr = 1e4, pgtol = 1e-10)
)

fit_beta_without_dow <- beta_parts_without_dow(fit_without_dow$par)

decomposition <- data.frame(
  model = "additive",
  date = beta_day$date,
  week_id = beta_day$week_id,
  dow_num = beta_day$dow_num,
  day_of_week = beta_day$day_of_week,
  observed_exposure = beta_day$observed,
  expected_observed = fit_expected_exposure,
  daily_beta = beta_day$beta_t,
  beta_t = beta_day$beta_t,
  gamma = beta_day$gamma,
  delta = beta_day$delta,
  beta_dow = fit_beta$beta_dow[beta_day$dow_num],
  beta_match = fit_beta$beta_match,
  beta_week = fit_beta$beta_week[beta_day$week_id],
  fitted_beta = fit_beta$fitted_beta,
  beta_baseline = fit_beta$beta_baseline
)

decomposition_direct <- data.frame(
  model = "direct_exposure",
  date = beta_day$date,
  week_id = beta_day$week_id,
  dow_num = beta_day$dow_num,
  day_of_week = beta_day$day_of_week,
  observed_exposure = beta_day$observed,
  expected_observed = direct_expected_exposure,
  daily_beta = beta_day$beta_t,
  beta_t = beta_day$beta_t,
  gamma = beta_day$gamma,
  delta = beta_day$delta,
  beta_dow = direct_fit_beta$beta_dow[beta_day$dow_num],
  beta_match = direct_fit_beta$beta_match,
  beta_week = direct_fit_beta$beta_week[beta_day$week_id],
  fitted_beta = direct_fit_beta$fitted_beta,
  beta_baseline = direct_fit_beta$beta_baseline
)

decomposition_without_dow <- data.frame(
  model = "without_dow",
  date = beta_day$date,
  week_id = beta_day$week_id,
  dow_num = beta_day$dow_num,
  day_of_week = beta_day$day_of_week,
  observed_exposure = beta_day$observed,
  expected_observed = simulate_exposure_from_parts(fit_beta_without_dow),
  daily_beta = beta_day$beta_t,
  beta_t = beta_day$beta_t,
  gamma = beta_day$gamma,
  delta = beta_day$delta,
  beta_dow = 1,
  beta_match = fit_beta_without_dow$beta_match,
  beta_week = fit_beta_without_dow$beta_week[beta_day$week_id],
  fitted_beta = fit_beta_without_dow$fitted_beta,
  beta_baseline = fit_beta_without_dow$beta_baseline
)

week_table <- data.frame(
  model = "additive",
  week_id = seq_len(n_week),
  week_start = as.Date(tapply(beta_day$date, beta_day$week_id, min)),
  n_days = as.integer(tapply(beta_day$date, beta_day$week_id, length)),
  beta_week_baseline = fit_beta$beta_week
)

week_direct_table <- data.frame(
  model = "direct_exposure",
  week_id = seq_len(n_week),
  week_start = as.Date(tapply(beta_day$date, beta_day$week_id, min)),
  n_days = as.integer(tapply(beta_day$date, beta_day$week_id, length)),
  beta_week_baseline = direct_fit_beta$beta_week
)

week_only_table <- data.frame(
  model = "without_dow",
  week_id = seq_len(n_week),
  week_start = as.Date(tapply(beta_day$date, beta_day$week_id, min)),
  n_days = as.integer(tapply(beta_day$date, beta_day$week_id, length)),
  beta_week_baseline = fit_beta_without_dow$beta_week
)

dow_table <- data.frame(
  model = "additive",
  dow_num = seq_along(dow_names),
  day_of_week = factor(dow_names, levels = dow_names),
  beta_dow_multiplier = fit_beta$beta_dow
)

dow_direct_table <- data.frame(
  model = "direct_exposure",
  dow_num = seq_along(dow_names),
  day_of_week = factor(dow_names, levels = dow_names),
  beta_dow_multiplier = direct_fit_beta$beta_dow
)

match_table <- data.frame(
  model = "additive",
  match_id = paste0("match_", seq_along(match_dates)),
  match_date = match_dates,
  match_label = match_labels,
  beta_match = fit_beta$match_value,
  beta_match_type = "addition",
  beta_baseline = fit_beta$beta_baseline[match_rows],
  fitted_beta = fit_beta$fitted_beta[match_rows],
  daily_beta = beta_day$beta_t[match_rows]
)

match_table_direct <- data.frame(
  model = "direct_exposure",
  match_id = paste0("match_", seq_along(match_dates)),
  match_date = match_dates,
  match_label = match_labels,
  beta_match = direct_fit_beta$match_value,
  beta_match_type = "addition",
  beta_baseline = direct_fit_beta$beta_baseline[match_rows],
  fitted_beta = direct_fit_beta$fitted_beta[match_rows],
  daily_beta = beta_day$beta_t[match_rows]
)

match_table_without_dow <- data.frame(
  model = "without_dow",
  match_id = paste0("match_", seq_along(match_dates)),
  match_date = match_dates,
  match_label = match_labels,
  beta_match = fit_beta_without_dow$match_value,
  beta_match_type = "addition",
  beta_baseline = fit_beta_without_dow$beta_baseline[match_rows],
  fitted_beta = fit_beta_without_dow$fitted_beta[match_rows],
  daily_beta = beta_day$beta_t[match_rows]
)

write_csv_result(
  rbind(decomposition, decomposition_direct, decomposition_without_dow),
  beta_decomposition_dir,
  "beta_decomposition_daily.csv"
)
write_csv_result(
  rbind(week_table, week_direct_table, week_only_table),
  beta_decomposition_dir,
  "beta_decomposition_week.csv"
)
write_csv_result(
  rbind(dow_table, dow_direct_table),
  beta_decomposition_dir,
  "beta_decomposition_dow.csv"
)
write_csv_result(
  rbind(match_table, match_table_direct, match_table_without_dow),
  beta_decomposition_dir,
  "beta_decomposition_match.csv"
)

direct_fit_diagnostics <- data.frame(
  model = c("additive", "direct_exposure"),
  objective = c("beta_space_normalized_sse", "forward_lognormal_exposure_likelihood"),
  convergence_code = c(fit$convergence, direct_fit$convergence),
  objective_value = c(fit$value, direct_fit$value),
  exposure_rmse = c(
    sqrt(mean((beta_day$observed - fit_expected_exposure)^2)),
    sqrt(mean((beta_day$observed - direct_expected_exposure)^2))
  ),
  exposure_log_rmse = c(
    sqrt(mean((log(beta_day$observed) - log(fit_expected_exposure))^2)),
    sqrt(mean((log(beta_day$observed) - log(direct_expected_exposure))^2))
  )
)

write_csv_result(
  direct_fit_diagnostics,
  beta_decomposition_dir,
  "direct_exposure_fit_diagnostics.csv"
)
