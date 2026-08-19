suppressPackageStartupMessages(library(ggplot2))

source(if (file.exists(file.path("R", "io.R"))) file.path("R", "io.R") else file.path("report_code", "R", "io.R"))

input_path <- file.path(
  results_dir,
  "direct_fixed_excluded_dow_match_fit_1jun_1nov",
  "direct_fixed_excluded_dow_match_fit_1jun_1nov_dow.csv"
)
output_png <- file.path(plots_dir, "discrete_additive_matchbeta_dow.png")

if (!file.exists(input_path)) {
  stop(
    "Run main/direct_fixed_excluded_dow_match_fit_1jun_1nov.R before ",
    "plot_scripts/direct_fixed_dow_bars.R.",
    call. = FALSE
  )
}

dow_table <- read.csv(input_path, stringsAsFactors = FALSE)
dow_table$day_of_week <- factor(dow_table$day_of_week, levels = dow_names)
dow_table <- dow_table[order(dow_table$day_of_week), ]

p <- ggplot(dow_table, aes(day_of_week, beta_dow_multiplier)) +
  geom_col(fill = "#2C6FB7", width = 0.7) +
  geom_hline(yintercept = 1, linetype = "dashed", colour = "grey35") +
  scale_x_discrete(limits = dow_names) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.08))) +
  labs(x = NULL, y = "Beta DOW multiplier") +
  theme_minimal(base_size = 13) +
  theme(
    panel.grid.minor = element_blank(),
    axis.text.x = element_text(angle = 35, hjust = 1)
  )

ggsave(output_png, p, width = 8, height = 5, dpi = 180)
cat("Wrote ", output_png, "\n", sep = "")
