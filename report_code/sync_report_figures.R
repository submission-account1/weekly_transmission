source(if (file.exists(file.path("R", "config.R"))) file.path("R", "config.R") else file.path("report_code", "R", "config.R"))

report_figures_dir <- report_path("..", "manuscript", "latex_report", "figures")
dir.create(report_figures_dir, recursive = TRUE, showWarnings = FALSE)

figure_map <- c(
  "generation_time.png" = "image2.png",
  "direct_fixed_excluded_dow_match_fit_empirical_vs_simulation_1Jun_1Nov.png" =
    "final_two_stage_direct_fit.png",
  "discrete_additive_matchbeta_dow.png" = "discrete_additive_matchbeta_dow.png",
  "dow_no_dow_forward_1jun_1nov.png" = "dow_no_dow_forward_1jun_1nov.png",
  "no_match/fitted_transmission_prevalence_1Jun_1Nov.png" =
    "no_match_counterfactual.png",
  "randomisation_beta/density_cumexposure_additive_no_bootstrap.png" =
    "density_cumexposure_additive_no_bootstrap.png",
  "hart_delta_vs_weibull_generation_time.png" =
    "hart_delta_vs_weibull_generation_time.png"
)

for (source_name in names(figure_map)) {
  source_path <- file.path(plots_dir, source_name)
  dest_path <- file.path(report_figures_dir, figure_map[[source_name]])
  if (!file.exists(source_path)) {
    stop("Missing generated figure: ", source_path, call. = FALSE)
  }
  ok <- file.copy(source_path, dest_path, overwrite = TRUE)
  if (!ok) {
    stop("Could not sync figure to report: ", dest_path, call. = FALSE)
  }
  cat("Synced ", source_path, " -> ", dest_path, "\n", sep = "")
}
