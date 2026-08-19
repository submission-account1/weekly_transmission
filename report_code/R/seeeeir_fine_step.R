fine_dt <- 0.01
fine_steps_per_day <- as.integer(round(1 / fine_dt))
stopifnot(abs(fine_steps_per_day * fine_dt - 1) < 1e-12)

advance_seeeeir_substep <- function(state, beta, N_eff,
                                    gamma = gamma_fixed,
                                    delta = delta_fixed,
                                    n_exposed_stages = n_exposed,
                                    dt = fine_dt) {
  p_E <- 1 - exp(-n_exposed_stages * gamma * dt)
  p_I <- 1 - exp(-delta * dt)

  exposure <- beta * state[["S"]] * state[["I"]] / N_eff * dt
  exposure <- max(min(exposure, state[["S"]]), 0)

  move_E1 <- p_E * state[["E1"]]
  move_E2 <- p_E * state[["E2"]]
  move_E3 <- p_E * state[["E3"]]
  move_E4 <- p_E * state[["E4"]]
  move_I <- p_I * state[["I"]]

  list(
    state = c(
      S = state[["S"]] - exposure,
      E1 = state[["E1"]] + exposure - move_E1,
      E2 = state[["E2"]] + move_E1 - move_E2,
      E3 = state[["E3"]] + move_E2 - move_E3,
      E4 = state[["E4"]] + move_E3 - move_E4,
      I = state[["I"]] + move_E4 - move_I,
      R = state[["R"]] + move_I
    ),
    exposure = exposure,
    I_inflow = move_E4
  )
}

simulate_seeeeir_day <- function(state, beta, N_eff,
                                 gamma = gamma_fixed,
                                 delta = delta_fixed,
                                 n_exposed_stages = n_exposed,
                                 dt = fine_dt,
                                 steps_per_day = fine_steps_per_day) {
  total_exposure <- 0
  total_I_inflow <- 0

  for (step in seq_len(steps_per_day)) {
    update <- advance_seeeeir_substep(
      state = state,
      beta = beta,
      N_eff = N_eff,
      gamma = gamma,
      delta = delta,
      n_exposed_stages = n_exposed_stages,
      dt = dt
    )
    state <- update$state
    total_exposure <- total_exposure + update$exposure
    total_I_inflow <- total_I_inflow + update$I_inflow
  }

  list(
    state = state,
    exposure = total_exposure,
    I_inflow = total_I_inflow
  )
}

solve_beta_for_daily_exposure <- function(state, observed, N_eff,
                                          gamma = gamma_fixed,
                                          delta = delta_fixed,
                                          n_exposed_stages = n_exposed,
                                          dt = fine_dt,
                                          steps_per_day = fine_steps_per_day,
                                          beta_hint = NULL) {
  observed <- max(observed, 0)
  exposure_for_beta <- function(beta) {
    simulate_seeeeir_day(
      state = state,
      beta = beta,
      N_eff = N_eff,
      gamma = gamma,
      delta = delta,
      n_exposed_stages = n_exposed_stages,
      dt = dt,
      steps_per_day = steps_per_day
    )$exposure
  }

  if (observed <= 0) {
    return(0)
  }

  lower <- 0
  upper <- max(
    1e-8,
    if (is.null(beta_hint)) {
      observed * N_eff / pmax(state[["S"]] * state[["I"]], 1e-9)
    } else {
      beta_hint
    }
  )
  f_upper <- exposure_for_beta(upper) - observed
  while (f_upper < 0 && upper < 1e6) {
    upper <- upper * 2
    f_upper <- exposure_for_beta(upper) - observed
  }
  if (f_upper < 0) {
    stop("Could not bracket beta for daily exposure.", call. = FALSE)
  }

  uniroot(
    function(beta) exposure_for_beta(beta) - observed,
    interval = c(lower, upper),
    tol = 1e-10
  )$root
}
