source(if (file.exists(file.path("R", "io.R"))) file.path("R", "io.R") else file.path("report_code", "R", "io.R"))

weibull_shape <- 2.826
weibull_scale <- 5.665
n_exposed_stages <- 4

t <- seq(0, 20, by = 0.05)
dt <- t[2] - t[1]
weibull_generation_time_density <- dweibull(t, shape = weibull_shape, scale = weibull_scale)
weibull_generation_time_density <- weibull_generation_time_density /
  sum(weibull_generation_time_density * dt)

seeeeir_generation_time_density <- function(gamma, delta) {
  exposed_stage_rate <- n_exposed_stages * gamma
  a <- exposed_stage_rate - delta

  if (abs(a) < 1e-4) {
    generation_time_density <- dgamma(t, shape = n_exposed_stages + 1, rate = delta)
  } else {
    upper <- a * t
    lower_gamma_shape4 <- factorial(n_exposed_stages - 1) *
      (1 - exp(-upper) * (
        1 + upper + upper^2 / 2 + upper^3 / factorial(3)
      ))
    generation_time_density <- delta / factorial(n_exposed_stages - 1) *
      (exposed_stage_rate / a)^n_exposed_stages *
      exp(-delta * t) *
      lower_gamma_shape4
  }
  generation_time_density <- pmax(generation_time_density, 0)
  generation_time_density / sum(generation_time_density * dt)
}

seir_generation_time_density <- function(gamma, delta) {
  if (abs(gamma - delta) < 1e-8) {
    fitted <- dgamma(t, shape = 2, rate = gamma)
  } else {
    fitted <- gamma * delta / (gamma - delta) *
      (exp(-delta * t) - exp(-gamma * t))
  }
  fitted <- pmax(fitted, 0)
  fitted / sum(fitted * dt)
}

gamma_grid <- seq(0.22, 0.245, by = 0.0005)
delta_grid <- seq(0.90, 0.96, by = 0.0005)
seir_gamma_grid <- seq(0.20, 1.20, by = 0.005)
seir_delta_grid <- seq(0.20, 1.20, by = 0.005)

best_error <- Inf
best_gamma <- NA_real_
best_delta <- NA_real_
best_generation_time_density <- NULL
best_seir_error <- Inf
best_seir_gamma <- NA_real_
best_seir_delta <- NA_real_
best_seir_generation_time_density <- NULL

for (gamma in gamma_grid) {
  for (delta in delta_grid) {
    generation_time_density <- seeeeir_generation_time_density(gamma, delta)
    error <- sum((generation_time_density - weibull_generation_time_density)^2) * dt
    if (error < best_error) {
      best_error <- error
      best_gamma <- gamma
      best_delta <- delta
      best_generation_time_density <- generation_time_density
    }
  }
}

for (gamma in seir_gamma_grid) {
  for (delta in seir_delta_grid) {
    seir_generation_time_density_values <- seir_generation_time_density(gamma, delta)
    seir_error <- sum(
      (seir_generation_time_density_values - weibull_generation_time_density)^2
    ) * dt
    if (seir_error < best_seir_error) {
      best_seir_error <- seir_error
      best_seir_gamma <- gamma
      best_seir_delta <- delta
      best_seir_generation_time_density <- seir_generation_time_density_values
    }
  }
}

cat("Best SEEEEIR gamma:", best_gamma, "\n")
cat("Best SEEEEIR delta:", best_delta, "\n")
cat("SEEEEIR grid-search error:", best_error, "\n")
cat("Best SEIR gamma:", best_seir_gamma, "\n")
cat("Best SEIR delta:", best_seir_delta, "\n")
cat("SEIR grid-search error:", best_seir_error, "\n")

generation_time_curves <- rbind(
  data.frame(days = t, density = weibull_generation_time_density, curve = "Weibull"),
  data.frame(days = t, density = best_generation_time_density, curve = "SEEEEIR fitted"),
  data.frame(days = t, density = best_seir_generation_time_density, curve = "SEIR fitted")
)

write_csv_result(
 data.frame(
    model = c("SEEEEIR", "SEIR"),
    gamma = c(best_gamma, best_seir_gamma),
    exposed_stage_rate = c(n_exposed_stages * best_gamma, NA_real_),
    delta = c(best_delta, best_seir_delta),
    grid_error = c(best_error, best_seir_error),
    weibull_shape = weibull_shape,
    weibull_scale = weibull_scale
  ),
  results_dir,
  "generation_time_fit_parameters.csv"
)
write_csv_result(
  generation_time_curves,
  results_dir,
  "generation_time_fit_curves.csv"
)
