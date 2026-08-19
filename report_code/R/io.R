io_file <- local({
  frames <- sys.frames()
  for (i in rev(seq_along(frames))) {
    file <- frames[[i]]$ofile
    if (!is.null(file) && basename(file) == "io.R") {
      return(normalizePath(file, mustWork = TRUE))
    }
  }
  normalizePath(file.path("R", "io.R"), mustWork = TRUE)
})

source(file.path(dirname(io_file), "config.R"))

read_csv_dates <- function(path, date_columns = character()) {
  x <- read.csv(path, stringsAsFactors = FALSE)
  for (column in date_columns) {
    if (column %in% names(x)) {
      x[[column]] <- as.Date(x[[column]])
    }
  }
  x
}

read_initial_state <- function() {
  x <- read_csv_dates(
    file.path(results_dir, "initial_condition_2021_06_01.csv"),
    "date"
  )
  setNames(x$value, x$compartment)
}

add_calendar_fields <- function(x) {
  x <- x[order(x$date), ]
  x$dow_num <- as.integer(strftime(x$date, "%u"))
  x$day_of_week <- dow_names[x$dow_num]
  x$week_id <- as.integer(factor(strftime(x$date, "%G-%V")))
  x
}

write_csv_result <- function(x, directory, filename) {
  write.csv(x, file.path(directory, filename), row.names = FALSE)
}

read_beta_daily <- function(model = "additive") {
  x <- read_csv_dates(
    file.path(beta_decomposition_dir, "beta_decomposition_daily.csv"),
    "date"
  )
  x[x$model == model, ]
}

read_beta_week <- function(model = "additive") {
  x <- read_csv_dates(
    file.path(beta_decomposition_dir, "beta_decomposition_week.csv"),
    "week_start"
  )
  x[x$model == model, ]
}

coordinate_refine <- function(par, objective, lower, upper, tolerance,
                              cycles, message_prefix = "Coordinate refinement") {
  current <- par
  current_value <- objective(current)

  for (cycle in seq_len(cycles)) {
    for (idx in seq_along(current)) {
      objective_1d <- function(value) {
        candidate <- current
        candidate[idx] <- value
        objective(candidate)
      }
      one_dim_fit <- optimize(
        objective_1d,
        interval = c(lower[idx], upper[idx]),
        tol = tolerance(idx)
      )
      if (one_dim_fit$objective < current_value) {
        current[idx] <- one_dim_fit$minimum
        current_value <- one_dim_fit$objective
      }
    }
    message(message_prefix, " cycle ", cycle,
            " objective = ", signif(current_value, 6))
  }

  list(par = current, value = current_value, convergence = 0)
}

read_beta_dow <- function(model = "additive") {
  x <- read.csv(
    file.path(beta_decomposition_dir, "beta_decomposition_dow.csv"),
    stringsAsFactors = FALSE
  )
  x[x$model == model, ]
}

read_beta_match <- function(model = "additive") {
  x <- read_csv_dates(
    file.path(beta_decomposition_dir, "beta_decomposition_match.csv"),
    "match_date"
  )
  x[x$model == model, ]
}
