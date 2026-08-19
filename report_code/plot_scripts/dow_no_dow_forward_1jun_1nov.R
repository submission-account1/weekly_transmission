suppressPackageStartupMessages({
  library(ggplot2)
})

source(if (file.exists(file.path("R", "config.R"))) file.path("R", "config.R") else file.path("report_code", "R", "config.R"))

input_path <- file.path(
  results_dir,
  "dow_no_dow_forward_1jun_1nov",
  "dow_no_dow_forward_1jun_1nov_daily.csv"
)
output_png <- file.path(plots_dir, "dow_no_dow_forward_1jun_1nov.png")

daily <- read.csv(input_path, stringsAsFactors = FALSE)
daily$date <- as.Date(daily$date)
daily <- daily[order(daily$date), ]

plot_dat <- rbind(
  data.frame(
    date = daily$date,
    exposure = daily$observed_exposure,
    series = "Empirical observed exposure"
  ),
  data.frame(
    date = daily$date,
    exposure = daily$with_dow_exposure,
    series = "With DOW"
  ),
  data.frame(
    date = daily$date,
    exposure = daily$no_dow_exposure,
    series = "No DOW"
  )
)
plot_dat$series <- factor(
  plot_dat$series,
  levels = c("Empirical observed exposure", "With DOW", "No DOW")
)

match_dates_plot <- data.frame(
  date = match_dates[match_dates >= min(daily$date) & match_dates <= max(daily$date)]
)

p <- ggplot(plot_dat, aes(date, exposure)) +
  geom_vline(
    data = match_dates_plot,
    aes(xintercept = date),
    colour = "#D55E00",
    linewidth = 0.3,
    linetype = "dotted",
    alpha = 0.35
  ) +
  geom_line(
    data = plot_dat[plot_dat$series == "Empirical observed exposure", ],
    aes(colour = series),
    linewidth = 0.55,
    alpha = 0.35
  ) +
  geom_point(
    data = plot_dat[plot_dat$series == "Empirical observed exposure", ],
    aes(colour = series),
    size = 0.9,
    alpha = 0.28,
    show.legend = FALSE
  ) +
  geom_line(
    data = plot_dat[plot_dat$series != "Empirical observed exposure", ],
    aes(colour = series, linetype = series),
    linewidth = 1
  ) +
  scale_colour_manual(
    breaks = c("Empirical observed exposure", "With DOW", "No DOW"),
    values = c(
      "Empirical observed exposure" = "#666666",
      "With DOW" = "#0072B2",
      "No DOW" = "#D55E00"
    )
  ) +
  scale_linetype_manual(
    values = c("With DOW" = "solid", "No DOW" = "longdash"),
    guide = "none"
  ) +
  scale_x_date(
    breaks = seq(analysis_start, analysis_end, by = "2 weeks"),
    date_labels = "%d %b",
    limits = c(analysis_start - 1, analysis_end + 1),
    expand = expansion(mult = c(0.002, 0.002))
  ) +
  scale_y_continuous(labels = scales::label_comma()) +
  labs(
    x = NULL,
    y = "Daily exposure/transmission events",
    colour = NULL
  ) +
  guides(
    colour = guide_legend(
      override.aes = list(
        linetype = c("solid", "solid", "longdash"),
        linewidth = c(0.55, 1, 1),
        alpha = c(0.35, 1, 1)
      )
    )
  ) +
  theme_minimal(base_size = 13) +
  theme(
    legend.position = "bottom",
    panel.grid.minor = element_blank(),
    axis.text.x = element_text(angle = 45, hjust = 1)
  )

ggsave(output_png, p, width = 12, height = 5.8, dpi = 200)

cat("Wrote ", output_png, "\n", sep = "")
