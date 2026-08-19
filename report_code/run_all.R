script_path <- function() {
  frames <- sys.frames()
  for (i in rev(seq_along(frames))) {
    file <- frames[[i]]$ofile
    if (!is.null(file)) {
      return(normalizePath(file, mustWork = TRUE))
    }
  }

  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- "--file="
  match <- grep(paste0("^", file_arg), args, value = TRUE)
  if (length(match) > 0) {
    return(normalizePath(sub(file_arg, "", match[[1]]), mustWork = TRUE))
  }

  normalizePath("run_all.R", mustWork = TRUE)
}

report_root <- dirname(script_path())
old_wd <- getwd()
setwd(report_root)
on.exit(setwd(old_wd), add = TRUE)

source(file.path(report_root, "R", "config.R"))

dir.create(results_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(plots_dir, recursive = TRUE, showWarnings = FALSE)

run_script <- function(path) {
  message("Running ", path)
  source(report_path(path), local = new.env(parent = globalenv()))
}

analysis_scripts <- c(
  "main/initial_condition_11-31May.R",
  "main/generation_time_fit.R",
  "main/discrete_additive_matchbeta.R",
  "main/direct_exposure_fit_exclude_tuesday_matches.R",
  "main/direct_fixed_excluded_dow_match_fit_1jun_1nov.R",
  "main/dow_no_dow_forward_1jun_1nov.R",
  "main/no_match.R",
  "main/renewal_rt_from_beta_growth_1jun_1jul.R",
  "main/generation_time_resonance_search_beta_direct_1jun_1jul.R"
)

plot_scripts <- c(
  "plot_scripts/generation_time_fit.R",
  "plot_scripts/E_I_prev_no_match.R",
  "plot_scripts/direct_fixed_excluded_dow_match_fit_1jun_1nov.R",
  "plot_scripts/direct_fixed_dow_bars.R",
  "plot_scripts/dow_no_dow_forward_1jun_1nov.R",
  "plot_scripts/randomisation_density_no_bootstrap.R",
  "plot_scripts/hart_delta_generation_time.R"
)

invisible(lapply(analysis_scripts, run_script))
invisible(lapply(plot_scripts, run_script))
run_script("sync_report_figures.R")
run_script("verify_report_outputs.R")
