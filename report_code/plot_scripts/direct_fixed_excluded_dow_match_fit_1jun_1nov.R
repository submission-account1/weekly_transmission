suppressPackageStartupMessages({
  library(ggplot2)
})

source(if (file.exists(file.path("R", "config.R"))) file.path("R", "config.R") else file.path("report_code", "R", "config.R"))

input_path <- file.path(
  results_dir,
  "direct_fixed_excluded_dow_match_fit_1jun_1nov",
  "direct_fixed_excluded_dow_match_fit_1jun_1nov_daily.csv"
)
output_png <- file.path(
  plots_dir,
  "direct_fixed_excluded_dow_match_fit_empirical_vs_simulation_1Jun_1Nov.png"
)

daily <- read.csv(input_path, stringsAsFactors = FALSE)
daily$date <- as.Date(daily$date)
daily <- daily[order(daily$date), ]

plot_dat <- rbind(
  data.frame(
    date = daily$date,
    transmission = daily$observed_exposure,
    series = "Empirical observed exposure"
  ),
  data.frame(
    date = daily$date,
    transmission = daily$expected_observed,
    series = "Final two-stage direct-fit simulation"
  )
)
plot_dat$series <- factor(
  plot_dat$series,
  levels = c("Empirical observed exposure", "Final two-stage direct-fit simulation")
)

match_dates_plot <- data.frame(
  date = match_dates[match_dates >= min(daily$date) & match_dates <= max(daily$date)]
)

p <- ggplot(plot_dat, aes(date, transmission)) +
  geom_vline(
    data = match_dates_plot,
    aes(xintercept = date),
    colour = "#D55E00",
    linewidth = 0.3,
    linetype = "dotted",
    alpha = 0.45
  ) +
  geom_line(
    data = plot_dat[plot_dat$series == "Empirical observed exposure", ],
    aes(colour = series),
    linewidth = 0.45,
    alpha = 0.55
  ) +
  geom_point(
    data = plot_dat[plot_dat$series == "Empirical observed exposure", ],
    aes(colour = series),
    size = 1.1,
    alpha = 0.65
  ) +
  geom_line(
    data = plot_dat[plot_dat$series == "Final two-stage direct-fit simulation", ],
    aes(colour = series),
    linewidth = 1
  ) +
  scale_colour_manual(
    values = c(
      "Empirical observed exposure" = "#4D4D4D",
      "Final two-stage direct-fit simulation" = "#0072B2"
    )
  ) +
  scale_x_date(
    breaks = seq(analysis_start, analysis_end, by = "2 weeks"),
    date_labels = "%d %b",
    limits = c(analysis_start - 1, analysis_end + 1),
    expand = expansion(mult = c(0.002, 0.002))
  ) +
  scale_y_continuous(labels = scales::label_comma()) +
  labs(
    title = "Empirical transmission events and final two-stage direct fit",
    subtitle = "DOW estimated with 22 and 29 June excluded from the likelihood; match effects refit with all match dates included",
    x = NULL,
    y = "Daily exposure/transmission events",
    colour = NULL
  ) +
  theme_minimal(base_size = 13) +
  theme(
    legend.position = "bottom",
    panel.grid.minor = element_blank(),
    axis.text.x = element_text(angle = 45, hjust = 1),
    plot.title = element_text(face = "bold"),
    plot.subtitle = element_text(colour = "grey30")
  )

ggsave(output_png, p, width = 12, height = 5.8, dpi = 200)

cat("Wrote ", output_png, "\n", sep = "")
