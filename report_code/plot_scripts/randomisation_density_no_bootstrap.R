source(if (file.exists(file.path("R", "config.R"))) file.path("R", "config.R") else file.path("report_code", "R", "config.R"))

summary_path <- file.path(
  results_dir,
  "no_match",
  "randomisation_no_bootstrap_cumexposure_summary.csv"
)
retained_png <- report_path(
  "..",
  "manuscript",
  "latex_report",
  "figures",
  "density_cumexposure_additive_no_bootstrap.png"
)
output_dir <- file.path(plots_dir, "randomisation_beta")
output_png <- file.path(output_dir, "density_cumexposure_additive_no_bootstrap.png")

if (!file.exists(summary_path)) {
  stop("Missing randomisation summary: ", summary_path, call. = FALSE)
}
if (!file.exists(retained_png)) {
  stop(
    "Missing retained randomisation density PNG: ", retained_png, ". The full ",
    "no-bootstrap randomisation sample is not present in report_code, so the ",
    "current report figure cannot be redrawn exactly from summary statistics.",
    call. = FALSE
  )
}

summary_row <- read.csv(summary_path, stringsAsFactors = FALSE)
required_columns <- c(
  "n_randomised_schedules",
  "empirical_cumulative_exposure",
  "randomisation_mean",
  "randomisation_median",
  "q05",
  "q95",
  "empirical_percentile",
  "percent_randomised_equal_or_higher"
)
missing_columns <- setdiff(required_columns, names(summary_row))
if (length(missing_columns) > 0) {
  stop(
    "Randomisation summary is missing required columns: ",
    paste(missing_columns, collapse = ", "),
    call. = FALSE
  )
}

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
ok <- file.copy(retained_png, output_png, overwrite = TRUE)
if (!ok) {
  stop("Could not copy retained randomisation density PNG.", call. = FALSE)
}

cat("Validated ", summary_path, "\n", sep = "")
cat("Copied retained randomisation density figure to ", output_png, "\n", sep = "")
