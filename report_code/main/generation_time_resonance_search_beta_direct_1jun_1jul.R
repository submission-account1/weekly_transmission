source(if (file.exists(file.path("R", "io.R"))) file.path("R", "io.R") else file.path("report_code", "R", "io.R"))

output_dir <- file.path(results_dir, "generation_time_resonance_search_beta_direct_1jun_1jul")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

growth_start <- as.Date("2021-06-01")
growth_end <- as.Date("2021-07-01")
projection_start <- as.Date("2021-06-01")
projection_end <- as.Date("2021-11-01")

K <- 60
mean_grid <- seq(2, 14, by = 0.25)
sd_grid <- seq(0.25, 6, by = 0.25)

final_fit_path <- file.path(
  results_dir,
  "direct_fixed_excluded_dow_match_fit_1jun_1nov",
  "direct_fixed_excluded_dow_match_fit_1jun_1nov_daily.csv"
)
if (!file.exists(final_fit_path)) {
  stop(
    "Run main/direct_fixed_excluded_dow_match_fit_1jun_1nov.R before ",
    "generation_time_resonance_search_beta_direct_1jun_1jul.R.",
    call. = FALSE
  )
}

daily <- read.csv(final_fit_path, stringsAsFactors = FALSE)
daily$date <- as.Date(daily$date)
daily <- daily[daily$date >= growth_start & daily$date <= growth_end, ]
daily <- daily[order(daily$date), ]

beta_with_dow <- daily$beta_week * daily$beta_dow + daily$beta_match
beta_no_dow <- daily$beta_week + daily$beta_match

# Direct beta-to-renewal conversion under S(t) / N_eff approximately equal to 1.
R_with_dow <- beta_with_dow / delta_fixed
R_no_dow <- beta_no_dow / delta_fixed

gamma_generation_kernel <- function(K, mean_days, sd_days) {
  tau <- seq_len(K)
  shape <- (mean_days / sd_days)^2
  rate <- mean_days / sd_days^2
  g <- pgamma(tau, shape = shape, rate = rate) -
    pgamma(tau - 1, shape = shape, rate = rate)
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

results <- vector("list", length(mean_grid) * length(sd_grid))
row_index <- 1

for (mean_days in mean_grid) {
  for (sd_days in sd_grid) {
    g <- gamma_generation_kernel(K, mean_days, sd_days)
    r_no_dow <- window_growth_rate(R_no_dow, g)
    r_with_dow <- window_growth_rate(R_with_dow, g)

    results[[row_index]] <- data.frame(
      mean_days = mean_days,
      sd_days = sd_days,
      cv = sd_days / mean_days,
      K = K,
      peak_tau = which.max(g),
      peak_mass = max(g),
      r_no_dow = r_no_dow,
      r_with_dow = r_with_dow,
      delta_r = r_with_dow - r_no_dow,
      percent_change_in_r = 100 * (r_with_dow - r_no_dow) / abs(r_no_dow)
    )
    row_index <- row_index + 1
  }
}

results <- do.call(rbind, results)
best <- results[which.max(results$delta_r), ]
best_kernel <- gamma_generation_kernel(K, best$mean_days, best$sd_days)

projection_days <- as.integer(projection_end - projection_start)
best$growth_start <- growth_start
best$growth_end <- growth_end
best$n_daily_update_steps <- nrow(daily)
best$projection_start <- projection_start
best$projection_end <- projection_end
best$projection_elapsed_days <- projection_days
best$projected_final_day_ratio_dow_to_no_dow <- exp(best$delta_r * projection_days)
best$projected_final_day_reduction_removing_dow_percent <-
  100 * (1 - 1 / best$projected_final_day_ratio_dow_to_no_dow)
best$delta_per_day <- delta_fixed
best$R_equation_with_dow <- "R_DOW(t) = {beta_week(t) * beta_dow(t) + beta_match(t)} / delta, assuming S(t) / N_eff approximately 1"
best$R_equation_no_dow <- "R_noDOW(t) = {beta_week(t) + beta_match(t)} / delta, assuming S(t) / N_eff approximately 1"

daily_output <- data.frame(
  date = daily$date,
  beta_week = daily$beta_week,
  beta_dow = daily$beta_dow,
  beta_match = daily$beta_match,
  beta_with_dow = beta_with_dow,
  beta_no_dow = beta_no_dow,
  R_with_dow = R_with_dow,
  R_no_dow = R_no_dow
)

kernel_output <- data.frame(
  tau = seq_len(K),
  g_tau = best_kernel,
  mean_days = best$mean_days,
  sd_days = best$sd_days
)

write_csv_result(
  results,
  output_dir,
  "generation_time_resonance_search_beta_direct_grid.csv"
)
write_csv_result(
  best,
  output_dir,
  "generation_time_resonance_search_beta_direct_best.csv"
)
write_csv_result(
  kernel_output,
  output_dir,
  "generation_time_resonance_search_beta_direct_best_kernel.csv"
)
write_csv_result(
  daily_output,
  output_dir,
  "generation_time_resonance_search_beta_direct_daily_R.csv"
)

print(best)
