suppressPackageStartupMessages(library(ggplot2))

source(if (file.exists(file.path("R", "config.R"))) file.path("R", "config.R") else file.path("report_code", "R", "config.R"))

input_path <- file.path(results_dir, "hart_delta_vs_weibull_generation_time.csv")
output_png <- file.path(plots_dir, "hart_delta_vs_weibull_generation_time.png")

if (!file.exists(input_path)) {
  stop(
    "Missing ", input_path, ". The Hart/Delta comparison curve data must be ",
    "present to regenerate hart_delta_vs_weibull_generation_time.png.",
    call. = FALSE
  )
}

curves <- read.csv(input_path, stringsAsFactors = FALSE)
curves$curve <- factor(
  curves$curve,
  levels = c("Current Weibull target", "Hart et al. Delta intrinsic")
)

p <- ggplot(curves, aes(days, density, colour = curve)) +
  geom_line(linewidth = 1) +
  scale_colour_manual(values = c(
    "Current Weibull target" = "#0072B2",
    "Hart et al. Delta intrinsic" = "#D55E00"
  )) +
  labs(
    x = "Days after infection",
    y = "Density",
    colour = NULL
  ) +
  theme_minimal(base_size = 13) +
  theme(
    legend.position = "bottom",
    panel.grid.minor = element_blank()
  )

ggsave(output_png, p, width = 7.2, height = 4.6, dpi = 300)
cat("Wrote ", output_png, "\n", sep = "")
