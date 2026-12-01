# ==============================================================================
# 04_recommended_pipelines_evaluation.R
# ==============================================================================
# Evaluates the three complete pipeline specifications compared in the paper
# across a sample-size grid, reporting bias, variance, MSE, 95% CI coverage,
# CI width and per-replicate runtime. In the code the pipelines are named
# Naive, Moderate and Extensive; in the paper they are Pipelines A, B and C.
#
#              Q-model            g-model              Targeting                    Inference
#   Naive (A)  5-fold SL, no HAL  No truncation        One-step (C1+C2 jointly),    Standard plug-in
#                                                       no iteration                 variance
#   Moderate  10-fold SL, no HAL  Data-adaptive        C1+C2 jointly, bounded       Cross-fit
#   (B)                           truncation           iteration cap (iter_cap)     variance
#   Extensive 20-fold SL + HAL    C-TMLE               C1+C2 jointly, iterate       Targeted bootstrap
#   (C)                                                to convergence               (Coyle & van der
#                                                                                    Laan 2018)
#
# In the final paper, Pipeline C is the full CV-TMLE version of Extensive,
# run by 07_pipelineD_cvtmle.R ("Pipeline D" in that script).
#
# For each (n, replicate), one simulated data set is drawn and reused across
# all three pipelines (common random numbers), so differences between
# pipelines reflect the specification rather than sampling noise.
#
# Source order: 01_generate_fake_data.R OR 00_plasmode_setup.R
#             -> 02_pipeline_lib.R -> 03_reference_pipeline.R -> this file
# The Extensive pipeline (C-TMLE, HAL, targeted bootstrap) is much slower
# than the others; smoke-test with small B before a full run.
# ==============================================================================

if (!exists("fit_Q_superlearner", mode = "function")) source("02_pipeline_lib.R")
if (!exists("run_full_tmle_pipeline", mode = "function")) {
  .skip_example_execution_prev <- if (exists("skip_example_execution")) skip_example_execution else NULL
  skip_example_execution <- TRUE
  source("03_reference_pipeline.R")
  if (is.null(.skip_example_execution_prev)) rm(skip_example_execution) else skip_example_execution <- .skip_example_execution_prev
}

# ==============================================================================
# The three named pipeline specs
# ==============================================================================
RECOMMENDED_PIPELINE_SPECS <- list(
  Naive     = list(Q = "5F_noHAL",  g = "None",         targeting = "OneStep_C1C2",         inference = "Standard"),
  Moderate  = list(Q = "10F_noHAL", g = "DataAdaptive", targeting = "Iterative_Capped",      inference = "CrossFit"),
  Extensive = list(Q = "20F_HAL",   g = "CTMLE",         targeting = "Iterative_Converge",    inference = "TargetedBootstrap")
)

.empty_recommended_row <- function() {
  row <- .empty_pipeline_row()
  row$Runtime_Sec <- NA_real_
  row
}

#' Evaluate the Naive/Moderate/Extensive pipelines across a sample-size grid.
#'
#' @param B Replicate count PER sample size (so total replicates run =
#'   B * length(n_seq) * 3 pipelines).
#' @param orig_df,true_fit_Q,sd_error As in evaluate_Q() etc.
#' @param sl_lib_Q,sl_lib_g Base SuperLearner libraries shared by all three
#'   pipelines; the Q arms differ in folds and HAL (Q_SPECS).
#' @param inf_lib_Q,inf_lib_g Libraries used inside CrossFit's per-fold
#'   refitting specifically (defaults to sl_lib_Q/sl_lib_g).
#' @param true_att,a_outcome,b_outcome As elsewhere.
#' @param n_seq Sample-size grid (default 100/250/500/1000).
#' @param num_cores,V_folds As elsewhere.
#' @param B_boot Bootstrap resample count for the Extensive pipeline's
#'   targeted-bootstrap inference arm (see 02_pipeline_lib.R).
#' @param iter_cap Iteration budget for the Moderate pipeline's targeting
#'   arm (default 5).
#' @return list(raw_data = one row per (n, replicate, Pipeline), summary_table
#'   = one row per (n, Pipeline) with Empirical_Bias/Variance/MSE/Coverage/
#'   CI width/Runtime).
evaluate_recommended_pipelines <- function(B, orig_df, true_fit_Q, sd_error,
                                            sl_lib_Q, sl_lib_g, true_att,
                                            a_outcome, b_outcome,
                                            n_seq = c(100, 250, 500, 1000),
                                            num_cores = 4, V_folds = 5,
                                            B_boot = 500, iter_cap = 5,
                                            inf_lib_Q = sl_lib_Q, inf_lib_g = sl_lib_g) {
  scale_range <- b_outcome - a_outcome

  # Start workers only if no parallel plan is active, so a driver script can
  # reuse one worker pool for a whole run.
  old_plan <- future::plan()
  if (future::nbrOfWorkers() <= 1) {
    future::plan(future::multisession, workers = num_cores)
    on.exit(future::plan(old_plan), add = TRUE)
  }

  run_one_rep <- function(sim_id, N_samples) {
    # If data generation fails, record empty rows for this replicate.
    sim_data <- tryCatch(
      generate_sim_data(orig_data = orig_df, N_samples = N_samples, fit_Q = true_fit_Q, sd_error = sd_error),
      error = function(e) {
        cat(sprintf("generate_sim_data() failed for replicate %d (n=%d): %s\n", sim_id, N_samples, conditionMessage(e)))
        NULL
      }
    )
    if (is.null(sim_data)) {
      return(purrr::map_dfr(names(RECOMMENDED_PIPELINE_SPECS), function(nm) {
        row <- .empty_recommended_row()
        row$Pipeline  <- nm
        row$N_samples <- N_samples
        cbind(Iteration = sim_id, row)
      }))
    }
    purrr::map_dfr(names(RECOMMENDED_PIPELINE_SPECS), function(nm) {
      spec <- RECOMMENDED_PIPELINE_SPECS[[nm]]
      row  <- NULL
      elapsed <- system.time({
        row <- tryCatch(
          run_full_tmle_pipeline(sim_data, spec$Q, spec$g, spec$targeting, spec$inference,
                                  true_att, sl_lib_Q, sl_lib_g, inf_lib_Q, inf_lib_g,
                                  V_folds = V_folds, scale_range = scale_range,
                                  iter_cap = iter_cap, B_boot = B_boot),
          error = function(e) .empty_recommended_row()
        )
      })["elapsed"]
      row$Runtime_Sec <- unname(elapsed)
      row$Pipeline    <- nm
      row$N_samples   <- N_samples
      cbind(Iteration = sim_id, row)
    })
  }

  raw_by_n <- purrr::map_dfr(n_seq, function(n_val) {
    cat(sprintf("\n########## Recommended pipelines: N_samples = %d ##########\n", n_val))
    do.call(rbind, future.apply::future_lapply(
      seq_len(B), function(sim_id) run_one_rep(sim_id, n_val), future.seed = TRUE
    ))
  })

  n_failed <- sum(!raw_by_n$Fit_OK)
  if (n_failed > 0) {
    cat(sprintf("\nNote: %d of %d (n x replicate x pipeline) rows failed to fit and were excluded from the summary (see raw_data$Fit_OK).\n",
                n_failed, nrow(raw_by_n)))
  }

  summary_table <- raw_by_n %>%
    dplyr::filter(Fit_OK) %>%
    dplyr::group_by(N_samples, Pipeline) %>%
    dplyr::summarize(
      Empirical_Bias      = mean(Bias),
      # Denominator B rather than B - 1, so that
      # Bias_Squared + Empirical_Variance == Empirical_MSE exactly.
      Empirical_Variance  = mean((ATT_Estimate - mean(ATT_Estimate))^2),
      Empirical_MSE       = mean(Bias^2),
      Bias_Squared        = Empirical_Bias^2,
      Decomposition_Check = (Bias_Squared + Empirical_Variance) - Empirical_MSE,
      Empirical_Coverage  = mean(Covered),
      Avg_CI_Width        = mean(CI_Width),
      Avg_Runtime_Sec     = mean(Runtime_Sec, na.rm = TRUE),
      N_Successful        = dplyr::n(),
      .groups = "drop"
    ) %>%
    dplyr::mutate(Pipeline = factor(Pipeline, levels = c("Naive", "Moderate", "Extensive"))) %>%
    dplyr::arrange(N_samples, Pipeline)

  target_dir <- getOption("sim_target_dir", default = "./sim_output/")
  if (!dir.exists(target_dir)) dir.create(target_dir, recursive = TRUE)
  current_date <- format(Sys.Date(), "%Y_%m_%d")
  save(raw_by_n, summary_table,
       file = sprintf("%srecommended_pipelines_B%d_%s.RData", target_dir, B, current_date))
  # Summary table as CSV alongside the .RData.
  write.csv(summary_table, paste0(target_dir, "recommended_pipelines_summary.csv"), row.names = FALSE)

  list(raw_data = raw_by_n, summary_table = summary_table)
}

# ==============================================================================
# LATEX TABLE GENERATOR
# ==============================================================================
generate_latex_table_recommended <- function(summary_table, B_sims) {
  cat("\n% --- COPY AND PASTE THIS LATEX TABLE INTO MANUSCRIPT ---\n")
  cat("\\begin{table}[htbp]\n\\centering\n")
  cat(sprintf("\\caption{Empirical bias, variance, MSE, 95%% CI coverage/width, and average per-replicate runtime for the Naive, Moderate, and Extensive pipelines, across sample size ($B = %d$ replicates per cell).}\n", B_sims))
  cat("\\label{tab:recommended_pipelines}\n")
  cat("\\begin{tabular}{rlccccc}\n\\hline\\hline\n")
  cat("$n$ & Pipeline & Bias & Variance & MSE & Coverage & Runtime (s) \\\\\n\\hline\n")
  for (i in seq_len(nrow(summary_table))) {
    cat(sprintf("%d & %s & %.4f & %.4f & %.4f & %.1f\\%% & %.2f \\\\\n",
                summary_table$N_samples[i], summary_table$Pipeline[i],
                summary_table$Empirical_Bias[i], summary_table$Empirical_Variance[i],
                summary_table$Empirical_MSE[i], summary_table$Empirical_Coverage[i] * 100,
                summary_table$Avg_Runtime_Sec[i]))
  }
  cat("\\hline\\hline\n\\end{tabular}\n\\end{table}\n%\n")
}

# ==============================================================================
# PLOTS
# ==============================================================================
#' Bias, MSE, coverage and runtime against n (separately and as a 2x2 panel),
#' plus MSE against runtime.
generate_recommended_pipeline_plots <- function(summary_table, save_plots = TRUE) {
  target_dir <- getOption("sim_target_dir", default = "./sim_output/")
  plot_df <- summary_table %>% dplyr::mutate(Pipeline = factor(Pipeline, levels = c("Naive", "Moderate", "Extensive")))

  p_bias <- ggplot(plot_df, aes(x = N_samples, y = Empirical_Bias, shape = Pipeline, linetype = Pipeline)) +
    geom_hline(yintercept = 0, linetype = "dotted", color = "black") +
    geom_point(size = 2.2, color = "black") + geom_line(color = "black") +
    labs(title = "Bias vs. sample size", x = "n", y = "Bias (years)") +
    theme_classic(base_size = 11) +
    theme(legend.position = "bottom", plot.title = element_text(face = "bold", hjust = 0.5))

  p_mse <- ggplot(plot_df, aes(x = N_samples, y = Empirical_MSE, shape = Pipeline, linetype = Pipeline)) +
    geom_point(size = 2.2, color = "black") + geom_line(color = "black") +
    scale_y_log10() +
    labs(title = "MSE vs. sample size", x = "n", y = "MSE (years\u00b2, log scale)") +
    theme_classic(base_size = 11) +
    theme(legend.position = "bottom", plot.title = element_text(face = "bold", hjust = 0.5))

  p_coverage <- ggplot(plot_df, aes(x = N_samples, y = Empirical_Coverage, shape = Pipeline, linetype = Pipeline)) +
    geom_hline(yintercept = 0.95, linetype = "dotted", color = "black") +
    geom_point(size = 2.2, color = "black") + geom_line(color = "black") +
    scale_y_continuous(limits = c(0, 1)) +
    labs(title = "95% CI coverage vs. sample size", x = "n", y = "Empirical coverage") +
    theme_classic(base_size = 11) +
    theme(legend.position = "bottom", plot.title = element_text(face = "bold", hjust = 0.5))

  p_runtime <- ggplot(plot_df, aes(x = N_samples, y = Avg_Runtime_Sec, shape = Pipeline, linetype = Pipeline)) +
    geom_point(size = 2.2, color = "black") + geom_line(color = "black") +
    scale_y_log10() +
    labs(title = "Runtime vs. sample size", x = "n", y = "Avg. runtime per replicate (sec, log scale)") +
    theme_classic(base_size = 11) +
    theme(legend.position = "bottom", plot.title = element_text(face = "bold", hjust = 0.5))

  combined <- (p_bias | p_mse) / (p_coverage | p_runtime) +
    patchwork::plot_annotation(
      title = "Naive / Moderate / Extensive: Performance vs. Sample Size",
      theme = theme(plot.title = element_text(face = "bold", hjust = 0.5))
    )

  # MSE against runtime, one point per (Pipeline, n).

  p_frontier <- ggplot(plot_df, aes(x = Empirical_MSE, y = Avg_Runtime_Sec, shape = Pipeline)) +
    geom_point(size = 3, color = "black") +
    ggrepel::geom_text_repel(aes(label = N_samples), size = 3, color = "black") +
    scale_x_log10() + scale_y_log10() +
    scale_shape_manual(values = c(Naive = 21, Moderate = 22, Extensive = 24)) +
    labs(
      title = "Accuracy vs. Computational Cost",
      subtitle = "Point labels = sample size n",
      x = "MSE (years\u00b2, log scale)", y = "Avg. runtime per replicate (sec, log scale)"
    ) +
    theme_classic(base_size = 11) +
    theme(legend.position = "bottom", plot.title = element_text(face = "bold", hjust = 0.5))

  print(combined)
  print(p_frontier)

  if (save_plots) {
    if (!dir.exists(target_dir)) dir.create(target_dir, recursive = TRUE)
    ggsave(paste0(target_dir, "recommended_bias_by_n.png"),        plot = p_bias,     width = 11.8, height = 8.4, dpi = 300)
    ggsave(paste0(target_dir, "recommended_mse_by_n.png"),         plot = p_mse,      width = 11.8, height = 8.4, dpi = 300)
    ggsave(paste0(target_dir, "recommended_coverage_by_n.png"),    plot = p_coverage, width = 11.8, height = 8.4, dpi = 300)
    ggsave(paste0(target_dir, "recommended_runtime_by_n.png"),     plot = p_runtime,  width = 11.8, height = 8.4, dpi = 300)
    ggsave(paste0(target_dir, "recommended_2x2_panel.png"),        plot = combined,   width = 11.8, height = 8.4, dpi = 300)
    ggsave(paste0(target_dir, "recommended_efficiency_frontier.png"), plot = p_frontier, width = 11.8, height = 8.4, dpi = 300)
  }

  list(p_bias = p_bias, p_mse = p_mse, p_coverage = p_coverage, p_runtime = p_runtime,
       combined = combined, frontier = p_frontier)
}

# ==============================================================================
# EXAMPLE EXECUTION (uncomment / smoke-test before a full run)
# ==============================================================================
if (!exists("skip_example_execution") || !isTRUE(skip_example_execution)) {
  prod_sl_lib_Q <- c("SL.glm", "SL.gam", "SL.bayesglm", "SL.mean")
  prod_sl_lib_g <- c("SL.glm", "SL.gam", "SL.glmnet", "SL.mean")
  B_smoke     <- 5
  cores_smoke <- 4

  results <- evaluate_recommended_pipelines(
    B = B_smoke, orig_df = observed_df, true_fit_Q = fit_Q, sd_error = sd_residual,
    sl_lib_Q = prod_sl_lib_Q, sl_lib_g = prod_sl_lib_g,
    true_att = true_ATT_years, a_outcome = a_outcome, b_outcome = b_outcome,
    n_seq = c(100, 250), num_cores = cores_smoke, B_boot = 200
  )
  print(as.data.frame(results$summary_table))
  generate_latex_table_recommended(results$summary_table, B_sims = B_smoke)
  generate_recommended_pipeline_plots(results$summary_table, save_plots = TRUE)
}
