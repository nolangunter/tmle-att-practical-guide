# ==============================================================================
# 09_pipelineC_cvtmle_figures.R
# ==============================================================================
# Redraws the paper's main-results and inference-appendix figures with the
# CV-TMLE pipeline from 07_pipelineD_cvtmle.R taking the Pipeline C slot.
# Refits nothing; reads summary CSVs only.
#
#   Main results:  Pipeline A / B from the B = 1000 pipeline run
#                  (recommended_pipelines_summary_aug2026.csv, Naive /
#                  Moderate rows),
#                  Pipeline C = the "D" rows of pipelineD_summary.csv.
#   Inference:     V-A / V-B from inference_decomp_summary.csv (script 07's
#                  rerun), V-C = that file's CVTMLE arm. The fixed-nuisance
#                  bootstrap arm is dropped.
#
# Panel styling comes from 08_relabeled_2x2_panels.R: its function definitions
# are evaluated here without running its driver code.
#
# Usage:
#   Rscript 09_pipelineC_cvtmle_figures.R [data_dir]
# data_dir defaults to results/, which holds the summary CSVs behind the
# paper. Figures are written to <data_dir>/figures/.
#
# Outputs (filenames match the figures in the paper):
#   recommended_2x2_panel.png
#   decomposition_inference_panel_relabeled.png
#   decomposition_inference_se_ratio_by_n.png
#   tables_draft.tex  (rows for tab:recommended_pipelines, tab:decomp_inference)
# ==============================================================================

library(ggplot2)
library(dplyr)
library(patchwork)

# Under a C locale R mangles non-ASCII axis labels ("years\u00b2", "n \u00d7 MSE").
invisible(Sys.setlocale("LC_CTYPE", "en_US.UTF-8"))
png_dev <- if (requireNamespace("ragg", quietly = TRUE)) ragg::agg_png else "png"

args     <- commandArgs(trailingOnly = TRUE)
data_dir <- if (length(args) >= 1) args[1] else "results/"
out_dir  <- file.path(data_dir, "figures")
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

# Constants script 08's functions rely on.
TIER_RELABEL     <- c(Naive = "Pipeline A", Moderate = "Pipeline B", Extensive = "Pipeline C")
TIER_LEVELS_NEW  <- unname(TIER_RELABEL[c("Naive", "Moderate", "Extensive")])
STAGE_ARM_PREFIX <- c(Q = "Q", g = "g", Targeting = "T", Inference = "V")

# Evaluate only the `name <- function(...)` definitions from script 08.
for (e in parse("08_relabeled_2x2_panels.R", encoding = "UTF-8")) {
  if (is.call(e) && identical(e[[1]], as.name("<-")) &&
      is.call(e[[3]]) && identical(e[[3]][[1]], as.name("function"))) {
    eval(e)
  }
}

# Script 08 draws MSE on a log scale. MSE_STYLE replaces that panel:
#   "linear": MSE on a linear axis
#   "scaled": n x MSE on a linear axis, which puts every n on a comparable scale
#   "log":    script 08's original panel
# Both non-log versions are also saved with a _mse_linear / _mse_scaled suffix
# for side-by-side comparison.
MSE_STYLE <- "linear"

restyle_mse_panel <- function(plots, mse_style, overall_title, title_prefix = "") {
  if (mse_style == "log") return(plots$combined)
  p_mse <- if (mse_style == "linear") {
    plots$p_mse + scale_y_continuous() +
      labs(y = "MSE (years\u00b2)")
  } else {
    plots$p_mse + aes(y = N_samples * Empirical_MSE) + scale_y_continuous() +
      labs(title = paste0(title_prefix, "n \u00d7 MSE vs. sample size"), y = "n \u00d7 MSE (years\u00b2)")
  }
  (plots$p_abs_bias | p_mse) / (plots$p_coverage | plots$p_runtime) +
    patchwork::plot_annotation(
      title = overall_title,
      theme = theme(plot.title = element_text(face = "bold", hjust = 0.5))
    )
}

save_panel_variants <- function(plots, fname, overall_title, title_prefix = "") {
  for (style in c("linear", "scaled")) {
    ggsave(file.path(out_dir, sub("\\.png$", sprintf("_mse_%s.png", style), fname)),
           plot = restyle_mse_panel(plots, style, overall_title, title_prefix),
           width = 11.8, height = 8.4, dpi = 300, device = png_dev)
  }
  ggsave(file.path(out_dir, fname),
         plot = restyle_mse_panel(plots, MSE_STYLE, overall_title, title_prefix),
         width = 11.8, height = 8.4, dpi = 300, device = png_dev)
}

# ==============================================================================
# 1. Main results: A, B (August) + C (CV-TMLE)
# ==============================================================================
aug <- read.csv(file.path(data_dir, "recommended_pipelines_summary_aug2026.csv"), stringsAsFactors = FALSE)
cvt <- read.csv(file.path(data_dir, "pipelineD_summary.csv"), stringsAsFactors = FALSE)

main_cols <- c("N_samples", "Pipeline", "Empirical_Bias", "Empirical_Variance", "Empirical_MSE",
               "Empirical_Coverage", "Avg_CI_Width", "Avg_Runtime_Sec", "N_Successful")
main_summary <- bind_rows(
  aug %>% filter(Pipeline %in% c("Naive", "Efficient")) %>% select(all_of(main_cols)),
  cvt %>% filter(Pipeline == "D") %>% select(all_of(main_cols)) %>% mutate(Pipeline = "Extensive")
) %>% arrange(N_samples, match(Pipeline, c("Naive", "Efficient", "Extensive")))

main_plots <- build_relabeled_panel(main_summary, tier_col = "Pipeline", title_prefix = "")
save_panel_variants(main_plots, "recommended_2x2_panel.png",
                    "Pipeline A / B / C: Performance vs. Sample Size")

# ==============================================================================
# 2. Inference decomposition: V-A, V-B, V-C (= CV-TMLE)
# ==============================================================================
inf <- read.csv(file.path(data_dir, "inference_decomp_summary.csv"), stringsAsFactors = FALSE)
inf_summary <- inf %>%
  filter(Tier %in% c("Naive", "Moderate", "CVTMLE")) %>%
  mutate(Tier = ifelse(Tier == "CVTMLE", "Extensive", Tier)) %>%
  arrange(N_samples, match(Tier, c("Naive", "Moderate", "Extensive")))

inf_plots <- build_relabeled_panel(inf_summary, tier_col = "Tier",
                                   title_prefix = "Inference-stage: ", arm_prefix = "V")
save_panel_variants(inf_plots, "decomposition_inference_panel_relabeled.png",
                    "Inference-stage: V-A / V-B / V-C (other stages at Pipeline B): Performance vs. Sample Size",
                    title_prefix = "Inference-stage: ")
save_relabeled_stage_diagnostic("Inference", inf_summary, arm_prefix = "V")  # writes to out_dir

# ==============================================================================
# 3. Table rows in the paper's existing format
# ==============================================================================
fmt_pct <- function(x) sprintf("%.1f\\%%", 100 * x)

main_rows <- sprintf("%d & %s & %.4f & %.4f & %.4f & %s & %.2f \\\\",
                     main_summary$N_samples, relabel_tier(main_summary$Pipeline),
                     abs(main_summary$Empirical_Bias), main_summary$Empirical_Variance,
                     main_summary$Empirical_MSE, fmt_pct(main_summary$Empirical_Coverage),
                     main_summary$Avg_Runtime_Sec)

inf_rows <- sprintf("%d & %s & %.4f & %.5f & %.5f & %s & %.2f & %.1f \\\\",
                    inf_summary$N_samples, relabel_tier(inf_summary$Tier, "V"),
                    abs(inf_summary$Empirical_Bias), inf_summary$Empirical_Variance,
                    inf_summary$Empirical_MSE, fmt_pct(inf_summary$Empirical_Coverage),
                    inf_summary$SE_Ratio, inf_summary$Avg_Runtime_Sec)

# MCSEs quoted in the two captions: bias sqrt(Var/B) per n, coverage range.
mcse_line <- function(df) {
  by_n <- df %>% group_by(N_samples) %>%
    summarise(bias = mean(sqrt(Empirical_Variance / N_Successful)), .groups = "drop")
  cov_mcse <- with(df, sqrt(Empirical_Coverage * (1 - Empirical_Coverage) / N_Successful))
  sprintf("%% MCSE bias by n (%s): %s; MCSE coverage range: %.1f to %.1f pp",
          paste(by_n$N_samples, collapse = "/"), paste(sprintf("%.3f", by_n$bias), collapse = ", "),
          100 * min(cov_mcse), 100 * max(cov_mcse))
}

writeLines(c("% --- tab:recommended_pipelines rows ---", mcse_line(main_summary), main_rows, "",
             "% --- tab:decomp_inference rows ---", mcse_line(inf_summary), inf_rows),
           file.path(out_dir, "tables_draft.tex"))

cat(sprintf("Saved figures and table rows to %s\n", out_dir))
