source(if (file.exists(file.path("R", "io.R"))) file.path("R", "io.R") else file.path("report_code", "R", "io.R"))

output_dir <- file.path(results_dir, "renewal_rt_from_beta_growth_1jun_1jul")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

growth_start <- as.Date("2021-06-01")
growth_end <- as.Date("2021-07-01")

final_fit_path <- file.path(
  results_dir,
  "direct_fixed_excluded_dow_match_fit_1jun_1nov",
  "direct_fixed_excluded_dow_match_fit_1jun_1nov_daily.csv"
)
if (!file.exists(final_fit_path)) {
  stop(
    "Run main/direct_fixed_excluded_dow_match_fit_1jun_1nov.R before ",
    "renewal_rt_from_beta_growth_1jun_1jul.R.",
    call. = FALSE
  )
}

daily <- read.csv(final_fit_path, stringsAsFactors = FALSE)
daily$date <- as.Date(daily$date)
daily <- daily[daily$date >= growth_start & daily$date <= growth_end, ]
daily <- daily[order(daily$date), ]

se4ir_generation_density <- function(t, gamma, delta, n_stages) {
  exposed_stage_rate <- n_stages * gamma
  a <- exposed_stage_rate - delta

  if (abs(a) < 1e-4) {
    density <- dgamma(t, shape = n_stages + 1, rate = delta)
  } else {
    upper <- a * t
    series <- Reduce(
      `+`,
      lapply(0:(n_stages - 1), function(k) upper^k / factorial(k))
    )
    lower_gamma <- factorial(n_stages - 1) *
      (1 - exp(-upper) * series)
    density <- delta / factorial(n_stages - 1) *
      (exposed_stage_rate / a)^n_stages *
      exp(-delta * t) *
      lower_gamma
  }

  pmax(density, 0)
}

se4ir_kernel <- function(max_lag, gamma, delta, n_stages,
                         integration_step = 0.001) {
  tau <- seq_len(max_lag)
  t <- seq(integration_step / 2, max_lag, by = integration_step)
  density <- se4ir_generation_density(t, gamma, delta, n_stages)
  g <- vapply(tau, function(lag) {
    sum(density[t > lag - 1 & t <= lag]) * integration_step
  }, numeric(1))
  g / sum(g)
}

make_day_matrix <- function(R_t, g) {
  A <- matrix(0, nrow = length(g), ncol = length(g))
  A[1, ] <- R_t * g
  for (i in 2:length(g)) {
    A[i, i - 1] <- 1
  }
  A
}

window_growth_rate <- function(R_values, g) {
  P <- diag(length(g))
  for (R_t in R_values) {
    P <- make_day_matrix(R_t, g) %*% P
  }
  log(max(Mod(eigen(P, only.values = TRUE)$values))) / length(R_values)
}

fitted_kernel <- se4ir_kernel(
  max_lag = 30,
  gamma = gamma_fixed,
  delta = delta_fixed,
  n_stages = n_exposed
)
kernel_mean <- sum(seq_along(fitted_kernel) * fitted_kernel)
kernel_sd <- sqrt(sum((seq_along(fitted_kernel) - kernel_mean)^2 * fitted_kernel))

beta_with_dow <- daily$beta_week * daily$beta_dow + daily$beta_match
beta_no_dow <- daily$beta_week + daily$beta_match

S_over_N_with_dow <- rep(1, length(beta_with_dow))
S_over_N_no_dow <- rep(1, length(beta_no_dow))

R_with_dow <- beta_with_dow / delta_fixed * S_over_N_with_dow
R_no_dow <- beta_no_dow / delta_fixed * S_over_N_no_dow

r_with_dow <- window_growth_rate(R_with_dow, fitted_kernel)
r_no_dow <- window_growth_rate(R_no_dow, fitted_kernel)
delta_r <- r_with_dow - r_no_dow

projection_days <- as.integer(as.Date("2021-11-01") - as.Date("2021-06-01"))
projection_ratio <- exp(delta_r * projection_days)

daily_output <- data.frame(
  date = daily$date,
  beta_week = daily$beta_week,
  beta_dow = daily$beta_dow,
  beta_match = daily$beta_match,
  beta_with_dow = beta_with_dow,
  beta_no_dow = beta_no_dow,
  S_over_N_with_dow = S_over_N_with_dow,
  S_over_N_no_dow = S_over_N_no_dow,
  R_with_dow = R_with_dow,
  R_no_dow = R_no_dow
)

summary_output <- data.frame(
  model = "renewal_rt_from_beta_growth_1jun_1jul",
  growth_start = min(daily$date),
  growth_end = max(daily$date),
  n_daily_update_steps = nrow(daily),
  generation_kernel = "Fitted SE4IR generation time",
  K = length(fitted_kernel),
  mean_days = kernel_mean,
  sd_days = kernel_sd,
  peak_tau = which.max(fitted_kernel),
  peak_mass = max(fitted_kernel),
  delta_per_day = delta_fixed,
  R_equation_with_dow =
    "R_DOW(t) = {beta_week(t) * beta_dow(t) + beta_match(t)} / delta, assuming S(t) / N_eff approximately 1",
  R_equation_no_dow =
    "R_noDOW(t) = {beta_week(t) + beta_match(t)} / delta, assuming S(t) / N_eff approximately 1",
  r_no_dow = r_no_dow,
  r_with_dow = r_with_dow,
  delta_r = delta_r,
  percent_change_in_r = 100 * delta_r / abs(r_no_dow),
  projection_start = as.Date("2021-06-01"),
  projection_end = as.Date("2021-11-01"),
  projection_elapsed_days = projection_days,
  projected_final_day_ratio_dow_to_no_dow = projection_ratio,
  projected_final_day_reduction_removing_dow_percent =
    100 * (1 - 1 / projection_ratio),
  mean_R_no_dow = mean(R_no_dow),
  mean_R_with_dow = mean(R_with_dow)
)

write_csv_result(
  daily_output,
  output_dir,
  "renewal_rt_from_beta_growth_1jun_1jul_daily.csv"
)
write_csv_result(
  summary_output,
  output_dir,
  "renewal_rt_from_beta_growth_1jun_1jul_summary.csv"
)

print(summary_output)
