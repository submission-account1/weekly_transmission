suppressPackageStartupMessages(library(ggplot2))

source(if (file.exists(file.path("R", "config.R"))) file.path("R", "config.R") else file.path("report_code", "R", "config.R"))

all_cases_path <- file.path(no_match_dir, "randomisation_no_bootstrap_cumexposure_all_cases.csv")
summary_path <- file.path(no_match_dir, "randomisation_no_bootstrap_cumexposure_summary.csv")
output_dir <- file.path(plots_dir, "randomisation_beta")
output_png <- file.path(output_dir, "density_cumexposure_additive_no_bootstrap.png")

if (!file.exists(all_cases_path)) {
  stop("Missing full randomisation sample: ", all_cases_path, call. = FALSE)
}
if (!file.exists(summary_path)) {
  stop("Missing randomisation summary: ", summary_path, call. = FALSE)
}

all_cases <- read.csv(all_cases_path, stringsAsFactors = FALSE)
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
if (!"cumulative_exposure" %in% names(all_cases)) {
  stop("Full randomisation sample is missing cumulative_exposure.", call. = FALSE)
}
if (nrow(all_cases) != summary_row$n_randomised_schedules[1]) {
  stop("Full randomisation sample row count does not match summary.", call. = FALSE)
}

density_data <- data.frame(cumulative_exposure = all_cases$cumulative_exposure)

p <- ggplot(density_data, aes(cumulative_exposure)) +
  geom_density(fill = "#56B4E9", colour = "#0072B2", alpha = 0.32, linewidth = 0.8) +
  geom_vline(
    xintercept = summary_row$empirical_cumulative_exposure[1],
    colour = "black",
    linetype = "dashed",
    linewidth = 0.8
  ) +
  labs(
    x = "Cumulative exposure count, 18 Jun to 18 Jul 2021",
    y = "Probability density"
  ) +
  theme_minimal(base_size = 13) +
  theme(panel.grid.minor = element_blank())

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
ggsave(output_png, p, width = 9, height = 4.8, dpi = 180)

cat("Wrote ", output_png, " from ", all_cases_path, "\n", sep = "")
