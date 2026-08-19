config_file <- local({
  frames <- sys.frames()
  for (i in rev(seq_along(frames))) {
    file <- frames[[i]]$ofile
    if (!is.null(file) && basename(file) == "config.R") {
      return(normalizePath(file, mustWork = TRUE))
    }
  }
  normalizePath(file.path("R", "config.R"), mustWork = TRUE)
})

report_root <- dirname(dirname(config_file))
report_path <- function(...) file.path(report_root, ...)

source_report <- function(...) {
  source(report_path(...), local = parent.frame())
}

results_dir <- report_path("results")
plots_dir <- report_path("plots")
data_dir <- report_path("data")

beta_decomposition_dir <- file.path(results_dir, "beta_decomposition")
no_match_dir <- file.path(results_dir, "no_match")

raw_data_path <- file.path(data_dir, "science_adm8103_data_s2.csv")

analysis_start <- as.Date("2021-06-01")
analysis_end <- as.Date("2021-11-01")
short_end <- as.Date("2021-07-30")

gamma_fixed <- 0.232428630390477
delta_fixed <- 0.929720435497548
n_exposed <- 4

dow_names <- c("Monday", "Tuesday", "Wednesday", "Thursday", "Friday", "Saturday", "Sunday")

match_dates <- as.Date(c(
  "2021-06-13", "2021-06-18", "2021-06-22", "2021-06-26",
  "2021-06-29", "2021-07-03", "2021-07-07", "2021-07-11"
))
match_labels <- c(
  "England vs Croatia",
  "England vs Scotland",
  "Czech Republic vs England",
  "Wales vs Denmark",
  "England vs Germany",
  "Ukraine vs England",
  "England vs Denmark",
  "Italy vs England"
)
