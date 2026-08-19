source(if (file.exists(file.path("R", "io.R"))) file.path("R", "io.R") else file.path("report_code", "R", "io.R"))

renewal_matrix_dir <- file.path(results_dir, "renewal_matrix_resonance")
dir.create(renewal_matrix_dir, recursive = TRUE, showWarnings = FALSE)

growth_start <- as.Date("2021-06-01")
growth_end <- as.Date("2021-07-01")
n_week_grid <- c(1, 2, 4, 8, 16, 32, 64, 128, 256, 512)

geometric_mean <- function(x) {
  exp(mean(log(x)))
}

normalise_to_geometric_mean_one <- function(x) {
  x / geometric_mean(x)
}

daily_empirical_transmissions <- function() {
  raw <- read.csv(raw_data_path, stringsAsFactors = FALSE)
  raw$date <- as.Date(raw$date_exposure)
  daily <- aggregate(number_of_transmissions ~ date, data = raw, sum)
  names(daily)[2] <- "daily_transmissions"
  daily[order(daily$date), ]
}

estimate_growth_rate <- function(empirical) {
  dat <- empirical[empirical$date >= growth_start & empirical$date <= growth_end, ]
  dat <- dat[order(dat$date), ]
  dat$t_index <- as.integer(dat$date - min(dat$date))
  dat$dow_num <- as.integer(strftime(dat$date, "%u"))
  dat$daily_transmissions <- pmax(dat$daily_transmissions, 1e-9)

  fit <- lm(log(daily_transmissions) ~ t_index + factor(dow_num), data = dat)
  unname(coef(fit)[["t_index"]])
}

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

gamma_kernel <- function(max_lag, mean_days, sd_days) {
  tau <- seq_len(max_lag)
  shape <- (mean_days / sd_days)^2
  rate <- mean_days / sd_days^2
  g <- pgamma(tau, shape, rate = rate) - pgamma(tau - 1, shape, rate = rate)
  g / sum(g)
}

make_day_matrix <- function(beta_d, R0, g) {
  A <- matrix(0, nrow = length(g), ncol = length(g))
  A[1, ] <- R0 * beta_d * g
  for (i in 2:length(g)) {
    A[i, i - 1] <- 1
  }
  A
}

make_week_matrix <- function(beta_dow, R0, g) {
  P <- diag(length(g))
  for (d in seq_len(7)) {
    P <- make_day_matrix(beta_dow[d], R0, g) %*% P
  }
  P
}

dominant_growth_rate <- function(P) {
  values <- eigen(P, only.values = TRUE)$values
  log(max(Mod(values))) / 7
}

matrix_power <- function(P, n) {
  Pn <- diag(nrow(P))
  for (i in seq_len(n)) {
    Pn <- P %*% Pn
  }
  Pn
}

vector_growth_rate_from_power <- function(P, n_weeks, v = NULL) {
  if (is.null(v)) {
    v <- rep(1, nrow(P))
  }
  Pn_v <- matrix_power(P, n_weeks) %*% v
  daily_log_growth_by_component <- log(as.numeric(Pn_v) / v) / (7 * n_weeks)
  data.frame(
    n_weeks = n_weeks,
    min_component_r = min(daily_log_growth_by_component),
    mean_component_r = mean(daily_log_growth_by_component),
    max_component_r = max(daily_log_growth_by_component),
    component_spread = max(daily_log_growth_by_component) -
      min(daily_log_growth_by_component)
  )
}

run_resonance_calculation <- function(generation_label, g, beta_label, beta_dow,
                                      r_empirical, kernel_mean = NA_real_,
                                      kernel_sd = NA_real_) {
  R0 <- 1 / sum(g * exp(-r_empirical * seq_along(g)))
  P_no_dow <- make_week_matrix(rep(1, 7), R0, g)
  P_dow <- make_week_matrix(beta_dow, R0, g)
  r_no_dow <- dominant_growth_rate(P_no_dow)
  r_dow <- dominant_growth_rate(P_dow)

  vector_power <- do.call(
    rbind,
    lapply(n_week_grid, function(n_weeks) {
      no_dow <- vector_growth_rate_from_power(P_no_dow, n_weeks)
      dow <- vector_growth_rate_from_power(P_dow, n_weeks)
      rbind(
        data.frame(
          generation_label = generation_label,
          beta_label = beta_label,
          scenario = "No DOW",
          no_dow,
          delta_mean_from_eigen_r = no_dow$mean_component_r - r_no_dow
        ),
        data.frame(
          generation_label = generation_label,
          beta_label = beta_label,
          scenario = "DOW",
          dow,
          delta_mean_from_eigen_r = dow$mean_component_r - r_dow
        )
      )
    })
  )

  list(
    summary = data.frame(
      generation_label = generation_label,
      beta_label = beta_label,
      K = length(g),
      mean_days = kernel_mean,
      sd_days = kernel_sd,
      peak_tau = which.max(g),
      peak_mass = max(g),
      r_empirical = r_empirical,
      R0 = R0,
      r_no_dow = r_no_dow,
      r_dow = r_dow,
      delta_r = r_dow - r_no_dow,
      percent_change_in_r = 100 * (r_dow - r_no_dow) / abs(r_no_dow)
    ),
    vector_power = vector_power
  )
}

generation_fit <- read.csv(file.path(results_dir, "generation_time_fit_parameters.csv"))
empirical <- daily_empirical_transmissions()

final_dow_path <- file.path(
  results_dir,
  "direct_fixed_excluded_dow_match_fit_1jun_1nov",
  "direct_fixed_excluded_dow_match_fit_1jun_1nov_dow.csv"
)
if (!file.exists(final_dow_path)) {
  stop(
    "Run main/direct_fixed_excluded_dow_match_fit_1jun_1nov.R before renewal_matrix_resonance.R.",
    call. = FALSE
  )
}
beta_dow_table <- read.csv(final_dow_path, stringsAsFactors = FALSE)
beta_dow_table <- beta_dow_table[order(beta_dow_table$dow_num), ]
beta_dow_gm <- normalise_to_geometric_mean_one(beta_dow_table$beta_dow_multiplier)
r_empirical <- estimate_growth_rate(empirical)

seeeeir_fit <- generation_fit[generation_fit$model == "SEEEEIR", ]
if (nrow(seeeeir_fit) != 1) {
  stop("Expected one SEEEEIR row in generation_time_fit_parameters.csv.", call. = FALSE)
}
fitted_kernel <- se4ir_kernel(
  max_lag = 30,
  gamma = gamma_fixed,
  delta = delta_fixed,
  n_stages = n_exposed
)

resonance_kernel <- data.frame(
  tau = seq_len(60),
  g_tau = gamma_kernel(max_lag = 60, mean_days = 6.5, sd_days = 0.25),
  mean_days = 6.5,
  sd_days = 0.25
)

fitted <- run_resonance_calculation(
  generation_label = "Fitted SE4IR generation time",
  g = fitted_kernel,
  beta_label = "Final two-stage direct-fit beta_d, GM = 1",
  beta_dow = beta_dow_gm,
  r_empirical = r_empirical,
  kernel_mean = sum(seq_along(fitted_kernel) * fitted_kernel),
  kernel_sd = sqrt(sum(
    (seq_along(fitted_kernel) -
      sum(seq_along(fitted_kernel) * fitted_kernel))^2 * fitted_kernel
  ))
)
resonant_gm <- run_resonance_calculation(
  generation_label = "Resonant generation time",
  g = resonance_kernel$g_tau,
  beta_label = "Final two-stage direct-fit beta_d, GM = 1",
  beta_dow = beta_dow_gm,
  r_empirical = r_empirical,
  kernel_mean = resonance_kernel$mean_days[1],
  kernel_sd = resonance_kernel$sd_days[1]
)
summary_output <- rbind(fitted$summary, resonant_gm$summary)
vector_power_output <- rbind(
  fitted$vector_power,
  resonant_gm$vector_power
)

kernel_output <- rbind(
  data.frame(
    generation_label = "Fitted SE4IR generation time",
    tau = seq_along(fitted_kernel),
    g_tau = fitted_kernel
  ),
  data.frame(
    generation_label = "Resonant generation time",
    tau = resonance_kernel$tau,
    g_tau = resonance_kernel$g_tau
  )
)

beta_output <- data.frame(
  dow_num = seq_len(7),
  day_of_week = dow_names,
  beta_dow = beta_dow_gm
)

write_csv_result(summary_output, renewal_matrix_dir, "renewal_matrix_summary.csv")
write_csv_result(
  vector_power_output,
  renewal_matrix_dir,
  "renewal_matrix_vector_power_check.csv"
)
write_csv_result(
  kernel_output,
  renewal_matrix_dir,
  "renewal_matrix_generation_kernels.csv"
)
write_csv_result(beta_output, renewal_matrix_dir, "renewal_matrix_beta_dow.csv")

print(summary_output)
