# ==============================================================================
# 05_stage_decomposition_evaluation.R
# ==============================================================================
# Stage decompositions (paper appendix). For each stage in turn (Q-model,
# g-model, targeting, inference), sweeps the three arm choices that define
# Naive/Moderate/Extensive at that stage while holding the other three stages
# at their Moderate (Pipeline B) specification, so differences in ATT
# performance are attributable to that stage alone. Moderate is used as the
# anchor because it represents a reasonable analysis for every other stage.
# Arm values are taken from RECOMMENDED_PIPELINE_SPECS in
# 04_recommended_pipelines_evaluation.R.
#
# Each replicate row records: ATT_Estimate, Bias, SE, CI bounds and width,
# Covered, Runtime_Sec, HAL_Weight, N_Selected_Vars, Steps (targeting
# iterations), Var_IC_Initial / Var_IC_Updated / Var_IC_Ratio (variance of the
# influence curve before and after targeting), EIF_Mean_Initial /
# EIF_Mean_PostTargeting (convergence check), and Min_g1 / Max_g1.
#
# Source order: 01_generate_fake_data.R OR 00_plasmode_setup.R
#             -> 02_pipeline_lib.R -> 03_reference_pipeline.R
#             -> 04_recommended_pipelines_evaluation.R -> this file
# Then call run_stage_decomposition() for one stage or
# run_all_stage_decompositions() for all four (06_run_simulation.R does this).
# ==============================================================================

if (!exists("fit_Q_superlearner", mode = "function")) source("02_pipeline_lib.R")
if (!exists("run_full_tmle_pipeline", mode = "function")) {
  .skip_example_execution_prev <- if (exists("skip_example_execution")) skip_example_execution else NULL
  skip_example_execution <- TRUE
  source("03_reference_pipeline.R")
  if (is.null(.skip_example_execution_prev)) rm(skip_example_execution) else skip_example_execution <- .skip_example_execution_prev
}
if (!exists("RECOMMENDED_PIPELINE_SPECS")) {
  .skip_example_execution_prev2 <- if (exists("skip_example_execution")) skip_example_execution else NULL
  skip_example_execution <- TRUE
  source("04_recommended_pipelines_evaluation.R")
  if (is.null(.skip_example_execution_prev2)) rm(skip_example_execution) else skip_example_execution <- .skip_example_execution_prev2
}
# Packages needed by this file in addition to those loaded above.
if (!requireNamespace("patchwork", quietly = TRUE)) {
  stop("Package 'patchwork' is required. Install via install.packages('patchwork').")
}
library(patchwork)
if (!requireNamespace("tidyr", quietly = TRUE)) {
  stop("Package 'tidyr' is required (used for pivot_longer in the g/targeting diagnostic plots). Install via install.packages('tidyr').")
}

# ==============================================================================
# Per-stage arm sets and the Moderate anchor, taken from
# RECOMMENDED_PIPELINE_SPECS (04).
# ==============================================================================
STAGE_ARM_VALUES <- list(
  Q         = sapply(RECOMMENDED_PIPELINE_SPECS, `[[`, "Q"),
  g         = sapply(RECOMMENDED_PIPELINE_SPECS, `[[`, "g"),
  Targeting = sapply(RECOMMENDED_PIPELINE_SPECS, `[[`, "targeting"),
  Inference = sapply(RECOMMENDED_PIPELINE_SPECS, `[[`, "inference")
)
# Maps a stage label to the corresponding key inside a pipeline spec list
# (RECOMMENDED_PIPELINE_SPECS$Moderate$Q, $g, $targeting, $inference).
STAGE_SPEC_KEY <- c(Q = "Q", g = "g", Targeting = "targeting", Inference = "inference")

MODERATE_SPEC <- RECOMMENDED_PIPELINE_SPECS$Moderate

.empty_decomposition_row <- function() {
  row <- .empty_pipeline_row()
  row$Runtime_Sec <- NA_real_
  row
}

#' Sweep ONE stage's 3 arm choices across a sample-size grid, holding the
#' other 3 stages fixed at Moderate.
#'
#' @param stage One of "Q", "g", "Targeting", "Inference".
#' @param B Replicate count PER sample size.
#' @param orig_df,true_fit_Q,sd_error As in evaluate_Q() etc.
#' @param sl_lib_Q,sl_lib_g,inf_lib_Q,inf_lib_g As in evaluate_recommended_pipelines().
#' @param true_att,a_outcome,b_outcome As elsewhere.
#' @param n_seq Sample-size grid (default 100/250/500/1000).
#' @param num_cores,V_folds,B_boot,iter_cap As in evaluate_recommended_pipelines().
#' @return list(raw_data, summary_table) -- summary_table has one row per
#'   (N_samples, Tier), Tier in {Naive, Moderate, Extensive}.
run_stage_decomposition <- function(stage, B, orig_df, true_fit_Q, sd_error,
                                     sl_lib_Q, sl_lib_g, true_att,
                                     a_outcome, b_outcome,
                                     n_seq = c(100, 250, 500, 1000),
                                     num_cores = 4, V_folds = 5,
                                     B_boot = 500, iter_cap = 5,
                                     inf_lib_Q = sl_lib_Q, inf_lib_g = sl_lib_g) {
  stage <- match.arg(stage, c("Q", "g", "Targeting", "Inference"))
  scale_range <- b_outcome - a_outcome
  arm_values  <- STAGE_ARM_VALUES[[stage]]      # named: Naive/Moderate/Extensive -> arm string
  spec_key    <- STAGE_SPEC_KEY[[stage]]

  cat(sprintf("\n%s-stage decomposition arms: %s\n", stage,
              paste(sprintf("%s=%s", names(arm_values), arm_values), collapse = ", ")))

  old_plan <- future::plan()
  if (future::nbrOfWorkers() <= 1) {
    future::plan(future::multisession, workers = num_cores)
    on.exit(future::plan(old_plan), add = TRUE)
  }

  run_one_rep <- function(sim_id, N_samples) {
    # One simulated data set per replicate, shared by the three arms. If
    # data generation fails, record empty rows for this replicate.
    sim_data <- tryCatch(
      generate_sim_data(orig_data = orig_df, N_samples = N_samples, fit_Q = true_fit_Q, sd_error = sd_error),
      error = function(e) {
        cat(sprintf("generate_sim_data() failed for replicate %d (n=%d, stage=%s): %s\n",
                     sim_id, N_samples, stage, conditionMessage(e)))
        NULL
      }
    )
    if (is.null(sim_data)) {
      return(purrr::map_dfr(names(arm_values), function(tier) {
        row <- .empty_decomposition_row()
        row$Tier      <- tier
        row$Arm_Value <- arm_values[[tier]]
        row$N_samples <- N_samples
        cbind(Iteration = sim_id, row)
      }))
    }
    purrr::map_dfr(names(arm_values), function(tier) {
      spec <- MODERATE_SPEC
      spec[[spec_key]] <- arm_values[[tier]]   # swap in this stage's arm

      elapsed <- system.time({
        row <- tryCatch(
          run_full_tmle_pipeline(sim_data, spec$Q, spec$g, spec$targeting, spec$inference,
                                  true_att, sl_lib_Q, sl_lib_g, inf_lib_Q, inf_lib_g,
                                  V_folds = V_folds, scale_range = scale_range,
                                  iter_cap = iter_cap, B_boot = B_boot),
          error = function(e) .empty_pipeline_row()
        )
      })["elapsed"]
      row$Runtime_Sec <- unname(elapsed)
      row$Tier        <- tier
      row$Arm_Value   <- arm_values[[tier]]
      row$N_samples   <- N_samples
      cbind(Iteration = sim_id, row)
    })
  }

  raw_by_n <- purrr::map_dfr(n_seq, function(n_val) {
    cat(sprintf("\n########## %s-stage decomposition: N_samples = %d ##########\n", stage, n_val))
    do.call(rbind, future.apply::future_lapply(
      seq_len(B), function(sim_id) run_one_rep(sim_id, n_val), future.seed = TRUE
    ))
  })

  n_failed <- sum(!raw_by_n$Fit_OK)
  if (n_failed > 0) {
    cat(sprintf("\nNote: %d of %d rows failed to fit for the %s-stage decomposition (see raw_data$Fit_OK).\n",
                n_failed, nrow(raw_by_n), stage))
  }

  summary_table <- raw_by_n %>%
    dplyr::filter(Fit_OK) %>%
    dplyr::group_by(N_samples, Tier) %>%
    dplyr::summarize(
      Arm_Value                  = dplyr::first(Arm_Value),
      Empirical_Bias             = mean(Bias),
      # Denominator B, so Bias^2 + Variance == MSE exactly (as in 04).
      Empirical_Variance         = mean((ATT_Estimate - mean(ATT_Estimate))^2),
      Empirical_MSE              = mean(Bias^2),
      Bias_Squared               = Empirical_Bias^2,
      Decomposition_Check        = (Bias_Squared + Empirical_Variance) - Empirical_MSE,
      Empirical_Coverage         = mean(Covered),
      Avg_CI_Width               = mean(CI_Width),
      # Mean estimated SE against the Monte Carlo SD of the estimates.
      Mean_Estimated_SE          = mean(SE),
      True_Empirical_SE          = sd(ATT_Estimate),
      SE_Ratio                   = Mean_Estimated_SE / True_Empirical_SE,
      Avg_Runtime_Sec            = mean(Runtime_Sec, na.rm = TRUE),
      Avg_HAL_Weight             = mean(HAL_Weight, na.rm = TRUE),
      Avg_N_Selected_Vars        = mean(N_Selected_Vars, na.rm = TRUE),
      Avg_Steps                  = mean(Steps, na.rm = TRUE),
      Avg_Var_IC_Initial         = mean(Var_IC_Initial, na.rm = TRUE),
      Avg_Var_IC_Updated         = mean(Var_IC_Updated, na.rm = TRUE),
      Avg_Var_IC_Ratio           = mean(Var_IC_Ratio, na.rm = TRUE),
      Avg_EIF_Mean_Initial       = mean(EIF_Mean_Initial, na.rm = TRUE),
      Avg_EIF_Mean_PostTargeting = mean(EIF_Mean_PostTargeting, na.rm = TRUE),
      Avg_Min_g1                 = mean(Min_g1, na.rm = TRUE),
      Avg_Max_g1                 = mean(Max_g1, na.rm = TRUE),
      N_Successful               = dplyr::n(),
      .groups = "drop"
    ) %>%
    dplyr::mutate(Tier = factor(Tier, levels = c("Naive", "Moderate", "Extensive"))) %>%
    dplyr::arrange(N_samples, Tier)

  target_dir <- getOption("sim_target_dir", default = "./sim_output/")
  if (!dir.exists(target_dir)) dir.create(target_dir, recursive = TRUE)
  current_date <- format(Sys.Date(), "%Y_%m_%d")
  save(raw_by_n, summary_table,
       file = sprintf("%sdecomposition_%s_B%d_%s.RData", target_dir, stage, B, current_date))
  write.csv(summary_table, paste0(target_dir, sprintf("decomposition_%s_summary.csv", stage)), row.names = FALSE)

  list(raw_data = raw_by_n, summary_table = summary_table)
}

# ==============================================================================
# PLOTS
# ==============================================================================
#' The 4 "core" panels every stage gets: bias, MSE, coverage, runtime vs. n.
generate_decomposition_core_plots <- function(summary_table, stage_label, save_plots = TRUE) {
  target_dir <- getOption("sim_target_dir", default = "./sim_output/")
  plot_df <- summary_table %>% dplyr::mutate(Tier = factor(Tier, levels = c("Naive", "Moderate", "Extensive")))
  fname_prefix <- paste0("decomposition_", tolower(stage_label))

  p_bias <- ggplot(plot_df, aes(x = N_samples, y = Empirical_Bias, shape = Tier, linetype = Tier)) +
    geom_hline(yintercept = 0, linetype = "dotted", color = "black") +
    geom_point(size = 2.2, color = "black") + geom_line(color = "black") +
    labs(title = sprintf("%s-stage: Bias vs. n", stage_label), x = "n", y = "Bias (years)") +
    theme_classic(base_size = 11) +
    theme(legend.position = "bottom", plot.title = element_text(face = "bold", hjust = 0.5))

  p_mse <- ggplot(plot_df, aes(x = N_samples, y = Empirical_MSE, shape = Tier, linetype = Tier)) +
    geom_point(size = 2.2, color = "black") + geom_line(color = "black") +
    scale_y_log10() +
    labs(title = sprintf("%s-stage: MSE vs. n", stage_label), x = "n", y = "MSE (years², log scale)") +
    theme_classic(base_size = 11) +
    theme(legend.position = "bottom", plot.title = element_text(face = "bold", hjust = 0.5))

  p_coverage <- ggplot(plot_df, aes(x = N_samples, y = Empirical_Coverage, shape = Tier, linetype = Tier)) +
    geom_hline(yintercept = 0.95, linetype = "dotted", color = "black") +
    geom_point(size = 2.2, color = "black") + geom_line(color = "black") +
    scale_y_continuous(limits = c(0, 1)) +
    labs(title = sprintf("%s-stage: 95%% CI coverage vs. n", stage_label), x = "n", y = "Empirical coverage") +
    theme_classic(base_size = 11) +
    theme(legend.position = "bottom", plot.title = element_text(face = "bold", hjust = 0.5))

  p_runtime <- ggplot(plot_df, aes(x = N_samples, y = Avg_Runtime_Sec, shape = Tier, linetype = Tier)) +
    geom_point(size = 2.2, color = "black") + geom_line(color = "black") +
    scale_y_log10() +
    labs(title = sprintf("%s-stage: Runtime vs. n", stage_label), x = "n", y = "Avg. runtime per replicate (sec, log scale)") +
    theme_classic(base_size = 11) +
    theme(legend.position = "bottom", plot.title = element_text(face = "bold", hjust = 0.5))

  combined <- (p_bias | p_mse) / (p_coverage | p_runtime) +
    patchwork::plot_annotation(
      title = sprintf("%s-stage decomposition: Performance vs. Sample Size", stage_label),
      theme = theme(plot.title = element_text(face = "bold", hjust = 0.5))
    )

  print(combined)
  if (save_plots) {
    if (!dir.exists(target_dir)) dir.create(target_dir, recursive = TRUE)
    ggsave(paste0(target_dir, fname_prefix, "_bias_by_n.png"),     plot = p_bias,     width = 11.8, height = 8.4, dpi = 300)
    ggsave(paste0(target_dir, fname_prefix, "_mse_by_n.png"),      plot = p_mse,      width = 11.8, height = 8.4, dpi = 300)
    ggsave(paste0(target_dir, fname_prefix, "_coverage_by_n.png"), plot = p_coverage, width = 11.8, height = 8.4, dpi = 300)
    ggsave(paste0(target_dir, fname_prefix, "_runtime_by_n.png"),  plot = p_runtime,  width = 11.8, height = 8.4, dpi = 300)
    ggsave(paste0(target_dir, fname_prefix, "_panel.png"),         plot = combined,   width = 11.8, height = 8.4, dpi = 300)
  }
  list(p_bias = p_bias, p_mse = p_mse, p_coverage = p_coverage, p_runtime = p_runtime, combined = combined)
}

#' Stage-specific diagnostic figure(s), on top of the 4 core panels above.
generate_stage_specific_plots <- function(stage, summary_table, save_plots = TRUE) {
  stage <- match.arg(stage, c("Q", "g", "Targeting", "Inference"))
  target_dir <- getOption("sim_target_dir", default = "./sim_output/")
  plot_df <- summary_table %>% dplyr::mutate(Tier = factor(Tier, levels = c("Naive", "Moderate", "Extensive")))
  fname_prefix <- paste0("decomposition_", tolower(stage))
  plots <- list()

  if (stage == "Q") {
    plots$hal_weight <- ggplot(plot_df, aes(x = N_samples, y = Avg_HAL_Weight, shape = Tier, linetype = Tier)) +
      geom_point(size = 2.2, color = "black") + geom_line(color = "black") +
      labs(title = "Q-stage: HAL ensemble weight vs. n", subtitle = "0/NaN for the two non-HAL tiers",
           x = "n", y = "Avg. SuperLearner weight on HAL") +
      theme_classic(base_size = 11) +
      theme(legend.position = "bottom", plot.title = element_text(face = "bold", hjust = 0.5))
    if (save_plots) ggsave(paste0(target_dir, fname_prefix, "_hal_weight_by_n.png"), plot = plots$hal_weight, width = 11.8, height = 8.4, dpi = 300)
  }

  if (stage == "g") {
    g_range_long <- plot_df %>%
      dplyr::select(N_samples, Tier, Avg_Min_g1, Avg_Max_g1) %>%
      tidyr::pivot_longer(cols = c(Avg_Min_g1, Avg_Max_g1), names_to = "Bound", values_to = "g1_value") %>%
      dplyr::mutate(Bound = ifelse(Bound == "Avg_Min_g1", "Min", "Max"))
    plots$g_range <- ggplot(g_range_long, aes(x = N_samples, y = g1_value, shape = Tier, linetype = Bound)) +
      geom_point(size = 2.2, color = "black") + geom_line(color = "black") +
      labs(title = "g-stage: realized propensity range vs. n", subtitle = "Narrower range = more aggressive truncation/selection",
           x = "n", y = expression(hat(g)(1*"|"*W)~bound)) +
      theme_classic(base_size = 11) +
      theme(legend.position = "bottom", plot.title = element_text(face = "bold", hjust = 0.5))

    plots$n_selected <- ggplot(plot_df, aes(x = N_samples, y = Avg_N_Selected_Vars, shape = Tier, linetype = Tier)) +
      geom_point(size = 2.2, color = "black") + geom_line(color = "black") +
      labs(title = "g-stage: covariates selected by C-TMLE vs. n", subtitle = "NaN for the two non-CTMLE tiers",
           x = "n", y = "Avg. number of covariates selected") +
      theme_classic(base_size = 11) +
      theme(legend.position = "bottom", plot.title = element_text(face = "bold", hjust = 0.5))

    if (save_plots) {
      ggsave(paste0(target_dir, fname_prefix, "_g1_range_by_n.png"), plot = plots$g_range, width = 11.8, height = 8.4, dpi = 300)
      ggsave(paste0(target_dir, fname_prefix, "_n_selected_by_n.png"), plot = plots$n_selected, width = 11.8, height = 8.4, dpi = 300)
    }
  }

  if (stage == "Targeting") {
    plots$steps <- ggplot(plot_df, aes(x = N_samples, y = Avg_Steps, shape = Tier, linetype = Tier)) +
      geom_point(size = 2.2, color = "black") + geom_line(color = "black") +
      scale_y_log10() +
      labs(title = "Targeting-stage: iterations used vs. n", subtitle = "Naive is always 1 (single fluctuation, no iteration)",
           x = "n", y = "Avg. iterations to stop (log scale)") +
      theme_classic(base_size = 11) +
      theme(legend.position = "bottom", plot.title = element_text(face = "bold", hjust = 0.5))

    # Var(IC) before and after the targeting step.
    var_ic_long <- plot_df %>%
      dplyr::select(N_samples, Tier, Avg_Var_IC_Initial, Avg_Var_IC_Updated) %>%
      tidyr::pivot_longer(cols = c(Avg_Var_IC_Initial, Avg_Var_IC_Updated), names_to = "When", values_to = "Var_IC") %>%
      dplyr::mutate(When = ifelse(When == "Avg_Var_IC_Initial", "Before targeting (initial Q/g)", "After targeting (updated Q/g)"))
    plots$var_ic <- ggplot(var_ic_long, aes(x = N_samples, y = Var_IC, shape = Tier, linetype = When)) +
      geom_point(size = 2.2, color = "black") + geom_line(color = "black") +
      scale_y_log10() +
      labs(title = "Targeting-stage: var(IC) before vs. after the targeting update",
           x = "n", y = "Var(IC), log scale") +
      theme_classic(base_size = 11) +
      theme(legend.position = "bottom", plot.title = element_text(face = "bold", hjust = 0.5)) +
      guides(shape = guide_legend(nrow = 2), linetype = guide_legend(nrow = 2))

    plots$var_ic_ratio <- ggplot(plot_df, aes(x = N_samples, y = Avg_Var_IC_Ratio, shape = Tier, linetype = Tier)) +
      geom_hline(yintercept = 1, linetype = "dotted", color = "black") +
      geom_point(size = 2.2, color = "black") + geom_line(color = "black") +
      labs(title = "Targeting-stage: var(IC) shrinkage from the update",
           subtitle = "Ratio = Var(IC) after / before targeting -- values below 1 mean the update shrank apparent variance",
           x = "n", y = "Var(IC) ratio (updated / initial)") +
      theme_classic(base_size = 11) +
      theme(legend.position = "bottom", plot.title = element_text(face = "bold", hjust = 0.5))

    if (save_plots) {
      ggsave(paste0(target_dir, fname_prefix, "_steps_by_n.png"), plot = plots$steps, width = 11.8, height = 8.4, dpi = 300)
      ggsave(paste0(target_dir, fname_prefix, "_var_ic_by_n.png"), plot = plots$var_ic, width = 11.8, height = 8.4, dpi = 300)
      ggsave(paste0(target_dir, fname_prefix, "_var_ic_ratio_by_n.png"), plot = plots$var_ic_ratio, width = 11.8, height = 8.4, dpi = 300)
    }
  }

  if (stage == "Inference") {
    plots$se_ratio <- ggplot(plot_df, aes(x = N_samples, y = SE_Ratio, shape = Tier, linetype = Tier)) +
      geom_hline(yintercept = 1, linetype = "dotted", color = "black") +
      geom_point(size = 2.2, color = "black") + geom_line(color = "black") +
      labs(title = "Inference-stage: estimated SE / true empirical SE vs. n",
           subtitle = "1 = well-calibrated; below 1 means the method understates the true sampling variability",
           x = "n", y = "SE ratio (estimated / empirical)") +
      theme_classic(base_size = 11) +
      theme(legend.position = "bottom", plot.title = element_text(face = "bold", hjust = 0.5))
    if (save_plots) ggsave(paste0(target_dir, fname_prefix, "_se_ratio_by_n.png"), plot = plots$se_ratio, width = 11.8, height = 8.4, dpi = 300)
  }

  invisible(plots)
}

# ==============================================================================
# Run all 4 stage decompositions in one call
# ==============================================================================
run_all_stage_decompositions <- function(B, orig_df, true_fit_Q, sd_error,
                                          sl_lib_Q, sl_lib_g, true_att,
                                          a_outcome, b_outcome,
                                          n_seq = c(100, 250, 500, 1000),
                                          num_cores = 4, V_folds = 5,
                                          B_boot = 500, iter_cap = 5,
                                          inf_lib_Q = sl_lib_Q, inf_lib_g = sl_lib_g) {
  results <- list()
  for (stage in c("Q", "g", "Targeting", "Inference")) {
    cat(sprintf("\n\n################ STAGE DECOMPOSITION: %s ################\n\n", stage))
    out <- run_stage_decomposition(
      stage = stage, B = B, orig_df = orig_df, true_fit_Q = true_fit_Q, sd_error = sd_error,
      sl_lib_Q = sl_lib_Q, sl_lib_g = sl_lib_g, true_att = true_att,
      a_outcome = a_outcome, b_outcome = b_outcome, n_seq = n_seq,
      num_cores = num_cores, V_folds = V_folds, B_boot = B_boot, iter_cap = iter_cap,
      inf_lib_Q = inf_lib_Q, inf_lib_g = inf_lib_g
    )
    print(as.data.frame(out$summary_table))
    generate_decomposition_core_plots(out$summary_table, stage_label = stage, save_plots = TRUE)
    generate_stage_specific_plots(stage, out$summary_table, save_plots = TRUE)
    results[[stage]] <- out
  }
  cat("\n\nAll 4 stage decompositions finished. CSVs/RData/figures saved under: ",
      getOption("sim_target_dir", default = "./sim_output/"), "\n", sep = "")
  results
}

# ==============================================================================
# EXAMPLE EXECUTION -- smoke test with small B and 2 sample sizes before
# committing to the full B/n_seq run.
# ==============================================================================
if (!exists("skip_example_execution") || !isTRUE(skip_example_execution)) {
  prod_sl_lib_Q <- c("SL.glm", "SL.gam", "SL.bayesglm", "SL.mean")
  prod_sl_lib_g <- c("SL.glm", "SL.gam", "SL.glmnet", "SL.mean")
  B_smoke     <- 5
  cores_smoke <- 4

  decomposition_results <- run_all_stage_decompositions(
    B = B_smoke, orig_df = observed_df, true_fit_Q = fit_Q, sd_error = sd_residual,
    sl_lib_Q = prod_sl_lib_Q, sl_lib_g = prod_sl_lib_g,
    true_att = true_ATT_years, a_outcome = a_outcome, b_outcome = b_outcome,
    n_seq = c(100, 250), num_cores = cores_smoke, B_boot = 200
  )
}
