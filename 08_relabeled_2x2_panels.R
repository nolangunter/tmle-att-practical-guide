# ==============================================================================
# 08_relabeled_2x2_panels.R
# ==============================================================================
# Redraws the 2x2 results panels from the replicate-level RData saved by
# 04_recommended_pipelines_evaluation.R (all pipelines) and
# 05_stage_decomposition_evaluation.R (one panel per stage). Refits nothing.
# Panels show absolute bias, MSE, coverage and runtime, with Naive/Moderate/
# Extensive relabeled Pipeline A/B/C as in the paper.
#
# Usage:
#   Rscript 08_relabeled_2x2_panels.R [data_dir] [out_dir]
# data_dir defaults to sim_output/plasmode/; the most recent
# recommended_pipelines_B*.RData and decomposition_<stage>_B*.RData files in
# it are used. Figures are written to out_dir (default <data_dir>/relabeled/).
# ==============================================================================

library(ggplot2)
library(dplyr)
library(patchwork)

args     <- commandArgs(trailingOnly = TRUE)
data_dir <- if (length(args) >= 1) args[1] else "sim_output/plasmode/"
out_dir  <- if (length(args) >= 2) args[2] else file.path(data_dir, "relabeled")

# Most recent file in data_dir matching a pattern (file names end in a date).
latest_file <- function(pattern) {
  f <- sort(list.files(data_dir, pattern = pattern, full.names = TRUE))
  if (length(f) == 0) NA_character_ else tail(f, 1)
}
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

# ==============================================================================
# Relabeling
# ==============================================================================
TIER_RELABEL     <- c(Naive = "Pipeline A", Moderate = "Pipeline B", Extensive = "Pipeline C")
TIER_LEVELS_NEW  <- unname(TIER_RELABEL[c("Naive", "Moderate", "Extensive")])

# Decomposition stages whose arms are labeled by stage (e.g. Q-A/Q-B/Q-C)
# instead of Pipeline A/B/C: each arm is Pipeline B with that one stage swapped
# for Pipeline A/B/C's choice. Stages not listed keep the Pipeline A/B/C labels.
STAGE_ARM_PREFIX <- c(Q = "Q", g = "g", Targeting = "T", Inference = "V")

#' Recode a Naive/Moderate/Extensive column (factor or character) to an
#' ordered Pipeline A/B/C factor, or <arm_prefix>-A/B/C if arm_prefix is given.
#' The recommended-pipelines file calls the middle tier "Efficient" rather
#' than "Moderate"; both map to B. Any other label is an error, so a tier
#' can't silently drop out of a figure as NA.
relabel_tier <- function(x, arm_prefix = NULL) {
  x <- as.character(x)
  x[x == "Efficient"] <- "Moderate"
  unknown <- setdiff(unique(x), names(TIER_RELABEL))
  if (length(unknown) > 0) {
    stop(sprintf("Unrecognized tier label(s): %s. Expected Naive, Moderate/Efficient, or Extensive.",
                 paste(unknown, collapse = ", ")))
  }
  labels <- TIER_RELABEL
  if (!is.null(arm_prefix)) labels[] <- paste0(arm_prefix, "-", c("A", "B", "C"))
  factor(unname(labels[x]), levels = unname(labels[c("Naive", "Moderate", "Extensive")]))
}

# ==============================================================================
# Panel builder -- same 4-panel layout and styling as generate_recommended_
# pipeline_plots() / generate_decomposition_core_plots(), with the bias panel
# swapped for absolute bias and tiers relabeled.
# ==============================================================================

#' @param summary_table Must contain N_samples, a tier column (name given by
#'   `tier_col`), Empirical_Bias, Empirical_MSE, Empirical_Coverage,
#'   Avg_Runtime_Sec.
#' @param tier_col Name of the column holding Naive/Moderate/Extensive --
#'   "Pipeline" for the recommended-pipelines summary_table, "Tier" for each
#'   decomposition-stage summary_table.
#' @param title_prefix Text prepended to each panel/overall title (e.g. "" for
#'   the overall comparison, "Q-stage: " for the Q-stage decomposition).
#' @param arm_prefix NULL for Pipeline A/B/C labels, or a stage prefix (e.g.
#'   "Q") to label arms Q-A/Q-B/Q-C.
#' @return list(p_abs_bias, p_mse, p_coverage, p_runtime, combined).
build_relabeled_panel <- function(summary_table, tier_col, title_prefix = "", arm_prefix = NULL) {
  plot_df <- summary_table
  plot_df$Tier_Relabeled <- relabel_tier(plot_df[[tier_col]], arm_prefix)
  legend_title <- if (is.null(arm_prefix)) "Pipeline" else "Arm"
  overall_title <- if (is.null(arm_prefix)) {
    "Pipeline A / B / C: Performance vs. Sample Size"
  } else {
    sprintf("%s-A / %s-B / %s-C (other stages at Pipeline B): Performance vs. Sample Size",
            arm_prefix, arm_prefix, arm_prefix)
  }
  plot_df$Absolute_Bias  <- abs(plot_df$Empirical_Bias)

  p_abs_bias <- ggplot(plot_df, aes(x = N_samples, y = Absolute_Bias,
                                     shape = Tier_Relabeled, linetype = Tier_Relabeled)) +
    geom_hline(yintercept = 0, linetype = "dotted", color = "black") +
    geom_point(size = 2.2, color = "black") + geom_line(color = "black") +
    labs(title = paste0(title_prefix, "Absolute bias vs. sample size"),
         x = "n", y = "|Bias| (years)", shape = legend_title, linetype = legend_title) +
    theme_classic(base_size = 11) +
    theme(legend.position = "bottom", plot.title = element_text(face = "bold", hjust = 0.5))

  p_mse <- ggplot(plot_df, aes(x = N_samples, y = Empirical_MSE,
                                shape = Tier_Relabeled, linetype = Tier_Relabeled)) +
    geom_point(size = 2.2, color = "black") + geom_line(color = "black") +
    scale_y_log10() +
    labs(title = paste0(title_prefix, "MSE vs. sample size"),
         x = "n", y = "MSE (years², log scale)", shape = legend_title, linetype = legend_title) +
    theme_classic(base_size = 11) +
    theme(legend.position = "bottom", plot.title = element_text(face = "bold", hjust = 0.5))

  p_coverage <- ggplot(plot_df, aes(x = N_samples, y = Empirical_Coverage,
                                     shape = Tier_Relabeled, linetype = Tier_Relabeled)) +
    geom_hline(yintercept = 0.95, linetype = "dotted", color = "black") +
    geom_point(size = 2.2, color = "black") + geom_line(color = "black") +
    scale_y_continuous(limits = c(0, 1)) +
    labs(title = paste0(title_prefix, "95% CI coverage vs. sample size"),
         x = "n", y = "Empirical coverage", shape = legend_title, linetype = legend_title) +
    theme_classic(base_size = 11) +
    theme(legend.position = "bottom", plot.title = element_text(face = "bold", hjust = 0.5))

  p_runtime <- ggplot(plot_df, aes(x = N_samples, y = Avg_Runtime_Sec,
                                    shape = Tier_Relabeled, linetype = Tier_Relabeled)) +
    geom_point(size = 2.2, color = "black") + geom_line(color = "black") +
    scale_y_log10() +
    labs(title = paste0(title_prefix, "Runtime vs. sample size"),
         x = "n", y = "Avg. runtime per replicate (sec, log scale)", shape = legend_title, linetype = legend_title) +
    theme_classic(base_size = 11) +
    theme(legend.position = "bottom", plot.title = element_text(face = "bold", hjust = 0.5))

  combined <- (p_abs_bias | p_mse) / (p_coverage | p_runtime) +
    patchwork::plot_annotation(
      title = paste0(title_prefix, overall_title),
      theme = theme(plot.title = element_text(face = "bold", hjust = 0.5))
    )

  list(p_abs_bias = p_abs_bias, p_mse = p_mse, p_coverage = p_coverage,
       p_runtime = p_runtime, combined = combined)
}

#' Save all 5 figures (4 individual panels + the combined 2x2) for one
#' dataset, using `fname_prefix` for the individual-panel filenames.
save_relabeled_panel_set <- function(plots, fname_prefix) {
  ggsave(file.path(out_dir, paste0(fname_prefix, "_abs_bias_by_n_relabeled.png")),
         plot = plots$p_abs_bias, width = 11.8, height = 8.4, dpi = 300)
  ggsave(file.path(out_dir, paste0(fname_prefix, "_mse_by_n_relabeled.png")),
         plot = plots$p_mse, width = 11.8, height = 8.4, dpi = 300)
  ggsave(file.path(out_dir, paste0(fname_prefix, "_coverage_by_n_relabeled.png")),
         plot = plots$p_coverage, width = 11.8, height = 8.4, dpi = 300)
  ggsave(file.path(out_dir, paste0(fname_prefix, "_runtime_by_n_relabeled.png")),
         plot = plots$p_runtime, width = 11.8, height = 8.4, dpi = 300)
  ggsave(file.path(out_dir, paste0(fname_prefix, "_panel_relabeled.png")),
         plot = plots$combined, width = 11.8, height = 8.4, dpi = 300)
}

#' Redraw the stage-specific diagnostic figure that the paper's appendix uses
#' (same plot as generate_stage_specific_plots() in
#' 05_stage_decomposition_evaluation.R, with tiers relabeled). Saved under the
#' original filename, so the LaTeX \includegraphics paths don't change. Q has
#' no diagnostic figure in the paper, so nothing is drawn for it.
save_relabeled_stage_diagnostic <- function(stage, summary_table, arm_prefix = NULL) {
  plot_df <- summary_table
  plot_df$Tier_Relabeled <- relabel_tier(plot_df$Tier, arm_prefix)
  legend_title <- if (is.null(arm_prefix)) "Pipeline" else "Arm"
  base_theme <- list(
    theme_classic(base_size = 11),
    theme(legend.position = "bottom", plot.title = element_text(face = "bold", hjust = 0.5))
  )

  if (stage == "g") {
    g_range_long <- plot_df %>%
      dplyr::select(N_samples, Tier_Relabeled, Avg_Min_g1, Avg_Max_g1) %>%
      tidyr::pivot_longer(cols = c(Avg_Min_g1, Avg_Max_g1), names_to = "Bound", values_to = "g1_value") %>%
      dplyr::mutate(Bound = ifelse(Bound == "Avg_Min_g1", "Min", "Max"))
    p <- ggplot(g_range_long, aes(x = N_samples, y = g1_value, shape = Tier_Relabeled, linetype = Bound)) +
      geom_point(size = 2.2, color = "black") + geom_line(color = "black") +
      labs(title = "g-stage: realized propensity range vs. n", subtitle = "Narrower range = more aggressive truncation/selection",
           x = "n", y = expression(hat(g)(1*"|"*W)~bound), shape = legend_title) +
      base_theme
    fname <- "decomposition_g_g1_range_by_n.png"
  } else if (stage == "Targeting") {
    p <- ggplot(plot_df, aes(x = N_samples, y = Avg_Var_IC_Ratio, shape = Tier_Relabeled, linetype = Tier_Relabeled)) +
      geom_hline(yintercept = 1, linetype = "dotted", color = "black") +
      geom_point(size = 2.2, color = "black") + geom_line(color = "black") +
      labs(title = "Targeting-stage: var(IC) shrinkage from the update",
           subtitle = "Ratio = Var(IC) after / before targeting -- values below 1 mean the update shrank apparent variance",
           x = "n", y = "Var(IC) ratio (updated / initial)", shape = legend_title, linetype = legend_title) +
      base_theme
    fname <- "decomposition_targeting_var_ic_ratio_by_n.png"
  } else if (stage == "Inference") {
    p <- ggplot(plot_df, aes(x = N_samples, y = SE_Ratio, shape = Tier_Relabeled, linetype = Tier_Relabeled)) +
      geom_hline(yintercept = 1, linetype = "dotted", color = "black") +
      geom_point(size = 2.2, color = "black") + geom_line(color = "black") +
      labs(title = "Inference-stage: estimated SE / true empirical SE vs. n",
           subtitle = "1 = well-calibrated; below 1 means the method understates the true sampling variability",
           x = "n", y = "SE ratio (estimated / empirical)", shape = legend_title, linetype = legend_title) +
      base_theme
    fname <- "decomposition_inference_se_ratio_by_n.png"
  } else {
    return(invisible(NULL))
  }
  ggsave(file.path(out_dir, fname), plot = p, width = 11.8, height = 8.4, dpi = 300)
  invisible(p)
}

# ==============================================================================
# 1. Entire-simulation panel (04_recommended_pipelines_evaluation.R's output).
#    Tier column there is named "Pipeline".
# ==============================================================================
recommended_file <- latest_file("^recommended_pipelines_B[0-9]+_.*\\.RData$")
if (is.na(recommended_file)) {
  warning(sprintf("No recommended_pipelines_B*.RData in %s -- skipping the all-pipelines panel.", data_dir))
} else {
  load(recommended_file)                  # brings in raw_by_n, summary_table
  recommended_summary <- summary_table    # copy before the next load() overwrites it
  rm(raw_by_n, summary_table)

  recommended_plots <- build_relabeled_panel(recommended_summary, tier_col = "Pipeline", title_prefix = "")
  print(recommended_plots$combined)
  save_relabeled_panel_set(recommended_plots, fname_prefix = "recommended")
}

# ==============================================================================
# 2. Decomposition-step panels (05_stage_decomposition_evaluation.R's output),
#    one per stage: Q, g, Targeting, Inference. Tier column there is "Tier".
# ==============================================================================
DECOMP_STAGES <- c("Q", "g", "Targeting", "Inference")
decomposition_plots <- list()

for (stage in DECOMP_STAGES) {
  stage_file <- latest_file(sprintf("^decomposition_%s_B[0-9]+_.*\\.RData$", stage))
  if (is.na(stage_file)) {
    warning(sprintf("No decomposition_%s_B*.RData in %s -- skipping this stage.", stage, data_dir))
    next
  }
  load(stage_file)                # brings in raw_by_n, summary_table
  stage_summary <- summary_table
  rm(raw_by_n, summary_table)

  arm_prefix <- if (stage %in% names(STAGE_ARM_PREFIX)) STAGE_ARM_PREFIX[[stage]] else NULL
  stage_plots <- build_relabeled_panel(stage_summary, tier_col = "Tier",
                                        title_prefix = sprintf("%s-stage: ", stage),
                                        arm_prefix = arm_prefix)
  print(stage_plots$combined)
  save_relabeled_panel_set(stage_plots, fname_prefix = paste0("decomposition_", tolower(stage)))
  save_relabeled_stage_diagnostic(stage, stage_summary, arm_prefix)

  decomposition_plots[[stage]] <- stage_plots
}

cat(sprintf("\nDone. Relabeled panels saved to: %s\n", out_dir))
