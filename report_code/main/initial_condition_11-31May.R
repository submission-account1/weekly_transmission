source(if (file.exists(file.path("R", "config.R"))) file.path("R", "config.R") else file.path("report_code", "R", "config.R"))
source(if (file.exists(file.path("R", "seeeeir_fine_step.R"))) file.path("R", "seeeeir_fine_step.R") else file.path("report_code", "R", "seeeeir_fine_step.R"))
source(if (file.exists(file.path("R", "io.R"))) file.path("R", "io.R") else file.path("report_code", "R", "io.R"))

dir.create(results_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(beta_decomposition_dir, recursive = TRUE, showWarnings = FALSE)

init_start <- as.Date("2021-05-11")
init_end <- analysis_start - 1L

N_eff <- 13823112
beta_init <- 0.4
gamma <- gamma_fixed
delta <- delta_fixed
sigma_obs <- 0.35

raw <- read.csv(raw_data_path, stringsAsFactors = FALSE)
raw$date <- as.Date(raw$date_exposure)
dat <- aggregate(number_of_transmissions ~ date, data = raw, sum)
names(dat)[2] <- "daily_transmissions"
dat <- dat[order(dat$date), ]

init_dat <- dat[dat$date >= init_start & dat$date <= init_end, ]
fit_dat <- dat[dat$date >= analysis_start & dat$date <= analysis_end, ]
init_dat$observed <- pmax(init_dat$daily_transmissions, 1e-9)
fit_dat$observed <- pmax(fit_dat$daily_transmissions, 1e-9)

simulate_initialisation <- function(log_E_total_0, log_I_0) {
  E_total_0 <- as.numeric(exp(log_E_total_0))
  I_0 <- as.numeric(exp(log_I_0))
  state <- c(
    S = N_eff - E_total_0 - I_0,
    E1 = E_total_0 / 4,
    E2 = E_total_0 / 4,
    E3 = E_total_0 / 4,
    E4 = E_total_0 / 4,
    I = I_0,
    R = 0
  )

  rows <- vector("list", nrow(init_dat))
  for (tt in seq_len(nrow(init_dat))) {
    day <- simulate_seeeeir_day(
      state = state,
      beta = beta_init,
      N_eff = N_eff,
      gamma = gamma,
      delta = delta
    )
    expected_exposure <- max(day$exposure, 1e-9)

    rows[[tt]] <- data.frame(
      date = init_dat$date[tt],
      observed = init_dat$observed[tt],
      expected_observed = expected_exposure,
      true_exposure_events = expected_exposure,
      beta_t = beta_init,
      S = state[["S"]],
      E1 = state[["E1"]],
      E2 = state[["E2"]],
      E3 = state[["E3"]],
      E4 = state[["E4"]],
      I = state[["I"]],
      R = state[["R"]]
    )

    state <- day$state
  }

  list(curve = do.call(rbind, rows), final_state = state)
}

initialisation_loss <- function(par) {
  sim <- simulate_initialisation(par[1], par[2])
  -sum(dlnorm(
    init_dat$observed,
    meanlog = log(sim$curve$expected_observed),
    sdlog = sigma_obs,
    log = TRUE
  ))
}

first_week_mean <- mean(head(init_dat$observed, 7))
fit <- optim(
  par = log(c(E_total_0 = 4 * first_week_mean, I_0 = first_week_mean)),
  fn = initialisation_loss,
  method = "L-BFGS-B",
  lower = log(c(E_total_0 = 1, I_0 = 1)),
  upper = log(c(E_total_0 = 0.25 * N_eff, I_0 = 0.25 * N_eff))
)

init_fit <- simulate_initialisation(fit$par[1], fit$par[2])
state <- init_fit$final_state

initial_state <- data.frame(
  compartment = names(state),
  value = as.numeric(state),
  date = analysis_start
)

daily_rows <- vector("list", nrow(fit_dat))
for (tt in seq_len(nrow(fit_dat))) {
  exposure <- fit_dat$observed[tt]
  beta_hint <- exposure * N_eff / pmax(state[["S"]] * state[["I"]], 1e-9)
  beta_t <- solve_beta_for_daily_exposure(
    state = state,
    observed = exposure,
    N_eff = N_eff,
    gamma = gamma,
    delta = delta,
    beta_hint = beta_hint
  )

  daily_rows[[tt]] <- data.frame(
    date = fit_dat$date[tt],
    observed = exposure,
    expected_observed = exposure,
    true_exposure_events = exposure,
    beta_t = beta_t,
    gamma = gamma,
    delta = delta,
    S = state[["S"]],
    E1 = state[["E1"]],
    E2 = state[["E2"]],
    E3 = state[["E3"]],
    E4 = state[["E4"]],
    I = state[["I"]],
    R = state[["R"]]
  )

  state <- simulate_seeeeir_day(
    state = state,
    beta = beta_t,
    N_eff = N_eff,
    gamma = gamma,
    delta = delta
  )$state
}

daily_beta <- do.call(rbind, daily_rows)

parameters <- rbind(
  data.frame(parameter = "N_eff_fixed", date = as.Date(NA), value = N_eff),
  data.frame(parameter = "beta_initialisation_fixed", date = as.Date(NA), value = beta_init),
  data.frame(parameter = "gamma_fixed", date = as.Date(NA), value = gamma),
  data.frame(parameter = "delta_fixed", date = as.Date(NA), value = delta),
  data.frame(parameter = "fine_dt_days", date = as.Date(NA), value = fine_dt),
  data.frame(parameter = "fine_steps_per_day", date = as.Date(NA), value = fine_steps_per_day),
  data.frame(parameter = "sigma_obs_fixed", date = as.Date(NA), value = sigma_obs),
  data.frame(parameter = "fitted_initialisation_E_total_0", date = init_start, value = exp(fit$par[1])),
  data.frame(parameter = "fitted_initialisation_I_0", date = init_start, value = exp(fit$par[2]))
)

diagnostics <- data.frame(
  initialisation_start = init_start,
  initialisation_end = init_end,
  analysis_start = analysis_start,
  analysis_end = analysis_end,
  initialisation_convergence_code = fit$convergence,
  initialisation_negative_log_likelihood = fit$value,
  daily_beta_method = "fine_step_root_solved",
  beta_min = min(daily_beta$beta_t),
  beta_max = max(daily_beta$beta_t)
)

write_csv_result(initial_state, results_dir, "initial_condition_2021_06_01.csv")
write_csv_result(init_fit$curve, results_dir, "initialisation_fit_curve.csv")
write_csv_result(parameters, results_dir, "initial_condition_parameters.csv")
write_csv_result(diagnostics, results_dir, "initial_condition_diagnostics.csv")
