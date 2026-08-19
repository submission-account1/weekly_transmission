suppressPackageStartupMessages({
  library(ggplot2)
})

source(if (file.exists(file.path("R", "config.R"))) file.path("R", "config.R") else file.path("report_code", "R", "config.R"))

match_dat <- data.frame(
  date = match_dates,
  label = match_labels,
  opponent_code = c("CRO", "SCO", "CZE", "DEN", "GER", "UKR", "DEN", "ITA")
)
flag_by_code <- c(
  CRO = "\U0001F1ED\U0001F1F7",
  SCO = "\U0001F3F4\U000E0067\U000E0062\U000E0073\U000E0063\U000E0074\U000E007F",
  CZE = "\U0001F1E8\U0001F1FF",
  DEN = "\U0001F1E9\U0001F1F0",
  GER = "\U0001F1E9\U0001F1EA",
  UKR = "\U0001F1FA\U0001F1E6",
  ITA = "\U0001F1EE\U0001F1F9"
)
match_dat$flag <- unname(flag_by_code[match_dat$opponent_code])

beta_background <- function(dat, metric_levels, beta_scale) {
  baseline <- data.frame(
    date = rep(dat$date, length(metric_levels)),
    beta_y = rep(dat$beta_baseline_dow * beta_scale, length(metric_levels)),
    metric = rep(metric_levels, each = nrow(dat)),
    component = "Baseline x DOW beta"
  )
  match <- data.frame(
    xmin = rep(dat$date - 0.45, length(metric_levels)),
    xmax = rep(dat$date + 0.45, length(metric_levels)),
    ymin = rep(dat$beta_baseline_dow * beta_scale, length(metric_levels)),
    ymax = rep((dat$beta_baseline_dow + dat$beta_match_removed) * beta_scale, length(metric_levels)),
    metric = rep(metric_levels, each = nrow(dat)),
    component = "Match-day beta"
  )
  baseline$metric <- factor(baseline$metric, levels = metric_levels)
  match$metric <- factor(match$metric, levels = metric_levels)
  list(baseline = baseline, match = match)
}

plot_fitted_profile <- function(dat, output_path) {
  plot_dat <- rbind(
    data.frame(
      date = dat$date,
      value = dat$transmission_with_matches,
      metric = "Transmission events",
      scenario = "With match additions"
    ),
    data.frame(
      date = dat$date,
      value = dat$transmission_no_matches,
      metric = "Transmission events",
      scenario = "No-match counterfactual"
    ),
    data.frame(
      date = dat$date,
      value = dat$infectious_prevalence_with_matches,
      metric = "Infectious prevalence",
      scenario = "With match additions"
    ),
    data.frame(
      date = dat$date,
      value = dat$infectious_prevalence_no_matches,
      metric = "Infectious prevalence",
      scenario = "No-match counterfactual"
    )
  )
  plot_dat$metric <- factor(
    plot_dat$metric,
      levels = c("Transmission events", "Infectious prevalence")
  )
  plot_dat$scenario <- factor(
    plot_dat$scenario,
    levels = c("With match additions", "No-match counterfactual")
  )
  metric_levels <- levels(plot_dat$metric)
  beta_scale <- max(plot_dat$value, na.rm = TRUE) / max(dat$beta_with_matches, na.rm = TRUE)
  beta_layers <- beta_background(dat, metric_levels, beta_scale)
  match_rows <- match_dat[match_dat$date %in% dat$date, ]
  match_annotations <- rbind(
    data.frame(
      date = match_rows$date,
      y = dat$transmission_with_matches[match(match_rows$date, dat$date)],
      flag = match_rows$flag,
      metric = "Transmission events"
    ),
    data.frame(
      date = match_rows$date,
      y = dat$infectious_prevalence_with_matches[match(match_rows$date, dat$date)],
      flag = match_rows$flag,
      metric = "Infectious prevalence"
    )
  )
  match_annotations$metric <- factor(
    match_annotations$metric,
    levels = c("Transmission events", "Infectious prevalence")
  )

  p <- ggplot(plot_dat, aes(date, value)) +
    geom_col(
      data = beta_layers$baseline,
      aes(date, beta_y),
      inherit.aes = FALSE,
      fill = "#4C78A8",
      alpha = 0.10,
      width = 0.9
    ) +
    geom_rect(
      data = beta_layers$match,
      aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
      inherit.aes = FALSE,
      fill = "#D62728",
      alpha = 0.16
    ) +
    geom_line(aes(colour = scenario, linetype = scenario), linewidth = 0.9) +
    geom_segment(
      data = match_annotations,
      aes(x = date, xend = date, y = 0, yend = y),
      inherit.aes = FALSE,
      colour = "#D62728",
      linetype = "dotted",
      linewidth = 0.45
    ) +
    geom_point(
      data = match_annotations,
      aes(date, y),
      inherit.aes = FALSE,
      colour = "#D62728",
      size = 2.2
    ) +
    geom_text(
      data = match_annotations,
      aes(date, y, label = flag),
      inherit.aes = FALSE,
      colour = "#D62728",
      vjust = -0.8,
      size = 4.3
    ) +
    facet_wrap(~metric, ncol = 1, scales = "free_y") +
    scale_x_date(date_breaks = "2 weeks", date_labels = "%d %b") +
    scale_y_continuous(
      labels = scales::label_comma(),
      sec.axis = sec_axis(~ . / beta_scale, name = "Daily beta")
    ) +
    scale_colour_manual(
      values = c("With match additions" = "#0072B2", "No-match counterfactual" = "#D55E00")
    ) +
    scale_linetype_manual(
      values = c("With match additions" = "solid", "No-match counterfactual" = "longdash")
    ) +
    labs(
      x = NULL,
      y = "Daily count",
      colour = NULL,
      linetype = NULL,
      title = "Transmission events and infectious prevalence with and without match additions, 1 June to 1 November"
    ) +
    theme_minimal(base_size = 13) +
    theme(
      panel.grid.minor = element_blank(),
      axis.text.x = element_text(angle = 45, hjust = 1),
      strip.text = element_text(face = "bold"),
      legend.position = "top"
    )

  ggsave(output_path, p, width = 13, height = 9, dpi = 200)
}

no_match_plots_dir <- file.path(plots_dir, "no_match")
dir.create(no_match_plots_dir, recursive = TRUE, showWarnings = FALSE)

comparison <- read.csv(file.path(no_match_dir, "daily_beta_EI_profile_nomatch.csv"))
comparison$date <- as.Date(comparison$date)

plot_fitted_profile(
  comparison,
  file.path(no_match_plots_dir, "fitted_transmission_prevalence_1Jun_1Nov.png")
)
