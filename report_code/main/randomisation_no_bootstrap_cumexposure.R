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
    "Run main/direct_fixed_excluded_dow_match_fit_1jun_1nov.R before ",
    "the no-bootstrap randomisation.",
    call. = FALSE
  )
}

beta_dat <- read_csv_dates(final_fit_path, "date")
beta_dat <- beta_dat[beta_dat$date >= analysis_start & beta_dat$date <= as.Date("2021-07-18"), ]
beta_dat <- beta_dat[order(beta_dat$date), ]

fixed_first_date <- as.Date("2021-06-18")
fixed_last_date <- as.Date("2021-07-11")
random_window_dates <- seq(fixed_first_date + 1, fixed_last_date - 1, by = "day")
randomised_match_dates <- as.Date(c(
  "2021-06-22", "2021-06-29", "2021-07-03", "2021-07-07"
))
cumulative_start <- fixed_first_date
cumulative_end <- as.Date("2021-07-18")

date_index <- function(dates) {
  idx <- match(dates, beta_dat$date)
  if (anyNA(idx)) {
    stop("Missing dates in final fit: ", paste(dates[is.na(idx)], collapse = ", "), call. = FALSE)
  }
  idx
}

fixed_first_index <- date_index(fixed_first_date)
fixed_last_index <- date_index(fixed_last_date)
randomised_match_indices <- date_index(randomised_match_dates)
random_window_indices <- date_index(random_window_dates)
cumulative_indices <- which(beta_dat$date >= cumulative_start & beta_dat$date <= cumulative_end)

fixed_first_addition <- beta_dat$beta_match[fixed_first_index]
fixed_last_addition <- beta_dat$beta_match[fixed_last_index]
randomised_additions <- beta_dat$beta_match[randomised_match_indices]

if (any(!is.finite(randomised_additions)) || any(randomised_additions <= 0)) {
  stop("Randomised additions must be positive fitted match additions.", call. = FALSE)
}

all_random_indices <- combn(random_window_indices, length(randomised_additions))
n_simulations <- ncol(all_random_indices)

state0 <- read_initial_state()
N_eff <- sum(state0)

S <- rep(state0[["S"]], n_simulations)
E1 <- rep(state0[["E1"]], n_simulations)
E2 <- rep(state0[["E2"]], n_simulations)
E3 <- rep(state0[["E3"]], n_simulations)
E4 <- rep(state0[["E4"]], n_simulations)
I <- rep(state0[["I"]], n_simulations)
R <- rep(state0[["R"]], n_simulations)

p_E <- 1 - exp(-n_exposed * gamma_fixed * fine_dt)
p_I <- 1 - exp(-delta_fixed * fine_dt)
cumulative_exposure <- rep(0, n_simulations)

for (day in seq_along(beta_dat$date)) {
  beta_values <- rep(beta_dat$beta_baseline[day], n_simulations)

  if (day == fixed_first_index) {
    beta_values <- beta_values + fixed_first_addition
  }
  if (day == fixed_last_index) {
    beta_values <- beta_values + fixed_last_addition
  }
  for (addition_id in seq_along(randomised_additions)) {
    beta_values <- beta_values +
      randomised_additions[addition_id] *
        (all_random_indices[addition_id, ] == day)
  }

  day_exposure <- rep(0, n_simulations)
  for (step in seq_len(fine_steps_per_day)) {
    exposure <- beta_values * S * I / N_eff * fine_dt
    exposure <- pmax(pmin(exposure, S), 0)

    move_E1 <- p_E * E1
    move_E2 <- p_E * E2
    move_E3 <- p_E * E3
    move_E4 <- p_E * E4
    move_I <- p_I * I

    S_next <- S - exposure
    E1_next <- E1 + exposure - move_E1
    E2_next <- E2 + move_E1 - move_E2
    E3_next <- E3 + move_E2 - move_E3
    E4_next <- E4 + move_E3 - move_E4
    I_next <- I + move_E4 - move_I
    R_next <- R + move_I

    S <- S_next
    E1 <- E1_next
    E2 <- E2_next
    E3 <- E3_next
    E4 <- E4_next
    I <- I_next
    R <- R_next

    day_exposure <- day_exposure + exposure
  }

  if (day %in% cumulative_indices) {
    cumulative_exposure <- cumulative_exposure + day_exposure
  }
}

random_dates <- matrix(beta_dat$date[all_random_indices], nrow = nrow(all_random_indices))
random_dates <- as.data.frame(t(random_dates))
names(random_dates) <- paste0("random_date_", seq_len(ncol(random_dates)))
for (date_column in names(random_dates)) {
  random_dates[[date_column]] <- as.Date(random_dates[[date_column]], origin = "1970-01-01")
}

all_cases <- data.frame(
  simulation = seq_len(n_simulations),
  fixed_first_date = fixed_first_date,
  random_dates,
  fixed_last_date = fixed_last_date,
  cumulative_exposure = cumulative_exposure
)
all_cases <- all_cases[order(all_cases$cumulative_exposure), ]
all_cases$rank_by_cumulative_exposure <- seq_len(nrow(all_cases))
all_cases <- all_cases[
  c(
    "simulation",
    "rank_by_cumulative_exposure",
    "fixed_first_date",
    "random_date_1",
    "random_date_2",
    "random_date_3",
    "random_date_4",
    "fixed_last_date",
    "cumulative_exposure"
  )
]

empirical_cumulative_exposure <- sum(beta_dat$expected_observed[cumulative_indices])

summary_output <- data.frame(
  n_randomised_schedules = n_simulations,
  empirical_cumulative_exposure = empirical_cumulative_exposure,
  randomisation_mean = mean(cumulative_exposure),
  randomisation_median = median(cumulative_exposure),
  randomisation_min = min(cumulative_exposure),
  randomisation_max = max(cumulative_exposure),
  q05 = as.numeric(quantile(cumulative_exposure, 0.05, names = FALSE)),
  q95 = as.numeric(quantile(cumulative_exposure, 0.95, names = FALSE)),
  empirical_percentile = 100 * mean(cumulative_exposure <= empirical_cumulative_exposure),
  percent_randomised_equal_or_higher =
    100 * mean(cumulative_exposure >= empirical_cumulative_exposure)
)

design_output <- data.frame(
  quantity = c(
    "fixed_first_date",
    "fixed_last_date",
    "random_window_start",
    "random_window_end",
    "n_random_window_dates",
    "n_randomised_positive_additions",
    "cumulative_window_start",
    "cumulative_window_end",
    "zero_addition_not_randomised"
  ),
  value = c(
    as.character(fixed_first_date),
    as.character(fixed_last_date),
    as.character(min(random_window_dates)),
    as.character(max(random_window_dates)),
    length(random_window_dates),
    length(randomised_additions),
    as.character(cumulative_start),
    as.character(cumulative_end),
    "2021-06-26 beta_match = 0; excluding it does not change exposure curves"
  )
)

write_csv_result(
  all_cases,
  no_match_dir,
  "randomisation_no_bootstrap_cumexposure_all_cases.csv"
)
write_csv_result(
  summary_output,
  no_match_dir,
  "randomisation_no_bootstrap_cumexposure_summary.csv"
)
write_csv_result(
  design_output,
  no_match_dir,
  "randomisation_no_bootstrap_cumexposure_design.csv"
)

print(summary_output)
