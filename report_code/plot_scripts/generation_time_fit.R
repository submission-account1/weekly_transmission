suppressPackageStartupMessages(library(ggplot2))

source(if (file.exists(file.path("R", "config.R"))) file.path("R", "config.R") else file.path("report_code", "R", "config.R"))

plot_generation_time_fit <- function(generation_time_curves, plots_dir) {
  p <- ggplot(generation_time_curves, aes(days, density, colour = curve)) +
    geom_line(linewidth = 1) +
    scale_colour_manual(values = c(
      "Weibull" = "#0072B2",
      "SEEEEIR fitted" = "#D55E00",
      "SEIR fitted" = "#009E73"
    )) +
    labs(
      x = "Days after infection",
      y = "Density",
      colour = NULL
    ) +
    theme_minimal(base_size = 13)

  ggsave(file.path(plots_dir, "generation_time.png"), p, width = 9, height = 5.5, dpi = 180)
}

generation_time_curves <- read.csv(file.path(results_dir, "generation_time_fit_curves.csv"))
plot_generation_time_fit(generation_time_curves, plots_dir)
