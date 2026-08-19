source(if (file.exists(file.path("R", "config.R"))) file.path("R", "config.R") else file.path("report_code", "R", "config.R"))

check_close <- function(label, observed, expected, tolerance) {
  if (!is.finite(observed) || abs(observed - expected) > tolerance) {
    stop(
      label, " mismatch: observed ", signif(observed, 12),
      ", expected ", signif(expected, 12),
      ", tolerance ", tolerance,
      call. = FALSE
    )
  }
  cat("OK ", label, " = ", signif(observed, 10), "\n", sep = "")
}

read_result <- function(...) {
  read.csv(file.path(results_dir, ...), stringsAsFactors = FALSE)
}

initial_state <- read_result("initial_condition_2021_06_01.csv")
state_value <- function(compartment) initial_state$value[initial_state$compartment == compartment][1]
check_close("initial E1", state_value("E1"), 16.52, 0.01)
check_close("initial E2", state_value("E2"), 19.54, 0.01)
check_close("initial E3", state_value("E3"), 23.11, 0.01)
check_close("initial E4", state_value("E4"), 27.34, 0.01)
check_close("initial I", state_value("I"), 32.33, 0.01)

final_summary <- read_result(
  "direct_fixed_excluded_dow_match_fit_1jun_1nov",
  "direct_fixed_excluded_dow_match_fit_1jun_1nov_summary.csv"
)
check_close("final observed exposure total", final_summary$observed_exposure_total[1], 121132, 1)
check_close("final simulated exposure total", final_summary$simulated_exposure_total[1], 118594, 1)
check_close("final percent of observed", final_summary$simulated_percent_of_observed[1], 97.90, 0.01)
check_close("final RMSE", final_summary$rmse[1], 166.08, 0.01)
check_close("final log RMSE", final_summary$log_rmse[1], 0.1619, 0.0001)

dow <- read_result(
  "direct_fixed_excluded_dow_match_fit_1jun_1nov",
  "direct_fixed_excluded_dow_match_fit_1jun_1nov_dow.csv"
)
expected_dow <- c(
  Monday = 0.878,
  Tuesday = 0.860,
  Wednesday = 0.814,
  Thursday = 0.828,
  Friday = 1.102,
  Saturday = 1.589,
  Sunday = 1.121
)
for (day in names(expected_dow)) {
  check_close(
    paste("DOW", day),
    dow$beta_dow_multiplier[dow$day_of_week == day][1],
    expected_dow[[day]],
    0.001
  )
}

match <- read_result(
  "direct_fixed_excluded_dow_match_fit_1jun_1nov",
  "direct_fixed_excluded_dow_match_fit_1jun_1nov_match.csv"
)
expected_match <- c(0.272, 0.838, 0.490, 0.000, 0.873, 0.999, 1.318, 2.584)
for (idx in seq_along(expected_match)) {
  check_close(
    paste("match beta", idx),
    match$beta_match[idx],
    expected_match[[idx]],
    0.001
  )
}

dow_forward <- read_result(
  "dow_no_dow_forward_1jun_1nov",
  "dow_no_dow_forward_1jun_1nov_summary.csv"
)
check_close("with-DOW cumulative exposure", dow_forward$with_dow_total[1], 118594, 1)
check_close("no-DOW cumulative exposure", dow_forward$no_dow_total[1], 94551, 1)
check_close("cumulative DOW/no-DOW ratio", dow_forward$cumulative_ratio_dow_to_no_dow[1], 1.25, 0.01)
check_close("with-DOW final-day exposure", dow_forward$final_day_with_dow[1], 373.46, 0.01)
check_close("no-DOW final-day exposure", dow_forward$final_day_no_dow[1], 255.49, 0.01)
check_close("final-day DOW/no-DOW ratio", dow_forward$final_day_ratio_dow_to_no_dow[1], 1.46, 0.01)

no_match <- read_result("no_match", "no_match_summary.csv")
check_close("with-match total", no_match$with_match_total[1], 118594, 1)
check_close("no-match total", no_match$no_match_total[1], 45767, 1)
check_close("match counterfactual difference", no_match$difference[1], 72827, 1)
check_close("difference percent of with-match", no_match$difference_percent_of_with_match[1], 61.4, 0.1)

renewal <- read_result(
  "renewal_rt_from_beta_growth_1jun_1jul",
  "renewal_rt_from_beta_growth_1jun_1jul_summary.csv"
)
check_close("renewal r no DOW", renewal$r_no_dow[1], 0.11181, 0.00001)
check_close("renewal r with DOW", renewal$r_with_dow[1], 0.11446, 0.00001)
check_close("renewal delta r", renewal$delta_r[1], 0.00264, 0.00001)
check_close("renewal projected ratio", renewal$projected_final_day_ratio_dow_to_no_dow[1], 1.50, 0.01)

resonance <- read_result(
  "generation_time_resonance_search_beta_direct_1jun_1jul",
  "generation_time_resonance_search_beta_direct_best.csv"
)
check_close("max-resonance mean days", resonance$mean_days[1], 7.25, 0.001)
check_close("max-resonance sd days", resonance$sd_days[1], 0.25, 0.001)
check_close("max-resonance peak mass", resonance$peak_mass[1], 0.840, 0.001)
check_close("max-resonance r no DOW", resonance$r_no_dow[1], 0.08197, 0.00001)
check_close("max-resonance r with DOW", resonance$r_with_dow[1], 0.09595, 0.00001)
check_close("max-resonance delta r", resonance$delta_r[1], 0.01398, 0.00001)

randomisation <- read_result("no_match", "randomisation_no_bootstrap_cumexposure_summary.csv")
check_close("randomisation n schedules", randomisation$n_randomised_schedules[1], 7315, 0)
check_close("randomisation empirical cumulative exposure", randomisation$empirical_cumulative_exposure[1], 45288.24, 0.01)
check_close("randomisation mean", randomisation$randomisation_mean[1], 43491.82, 0.01)
check_close("randomisation q05", randomisation$q05[1], 39791.30, 0.01)
check_close("randomisation q95", randomisation$q95[1], 46590.98, 0.01)
check_close("randomisation empirical percentile", randomisation$empirical_percentile[1], 76.80, 0.01)

cat("All report-output checks passed.\n")
