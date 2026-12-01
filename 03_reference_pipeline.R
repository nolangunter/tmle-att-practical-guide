# ==============================================================================
# 03_reference_pipeline.R
# ==============================================================================
# Defines run_full_tmle_pipeline(), a single parameterized TMLE pipeline for
# the ATT, together with the named arm specifications for each stage
# (Q_SPECS, G_SPECS, TARGETING_SPECS, INFERENCE_SPECS and their *_EXTRA
# variants). Every stage choice evaluated in the paper is one of these arms.
#
# Source order: 01_generate_fake_data.R OR 00_plasmode_setup.R
#             -> 02_pipeline_lib.R (sourced automatically below if needed)
#             -> this file
# ==============================================================================

if (!exists("fit_Q_superlearner", mode = "function")) source("02_pipeline_lib.R")

# ==============================================================================
# SPECS: named arms for each of the four stages
# ==============================================================================
Q_SPECS <- list(
  "5F_noHAL"  = list(folds = 5,  use_hal = FALSE),
  "10F_noHAL" = list(folds = 10, use_hal = FALSE),
  "20F_noHAL" = list(folds = 20, use_hal = FALSE),
  "5F_HAL"    = list(folds = 5,  use_hal = TRUE),
  "10F_HAL"   = list(folds = 10, use_hal = TRUE),
  "20F_HAL"   = list(folds = 20, use_hal = TRUE)
)
G_SPECS <- c("None", "Arbitrary", "DataAdaptive", "CTMLE")
TARGETING_SPECS <- c("OneStep_C1", "OneStep_C1C2", "Iterative")
INFERENCE_SPECS <- c("Standard", "SecondMoment", "CrossFit")

# Additional arms used by the Naive/Moderate/Extensive comparison
# (04_recommended_pipelines_evaluation.R):
#   - "Iterative_Capped" / "Iterative_Converge": the same alternating C1/C2
#     fluctuation as "Iterative", stopped after `iter_cap` iterations or run
#     to convergence.
#   - "TargetedBootstrap": fixed-nuisance bootstrap (Coyle & van der Laan
#     2018; see targeted_bootstrap_variance() in 02_pipeline_lib.R) with a
#     Wald interval.
#   - "TargetedBootstrap_Percentile": the same bootstrap with a percentile
#     interval.
TARGETING_SPECS_EXTRA <- c("Iterative_Capped", "Iterative_Converge")
INFERENCE_SPECS_EXTRA <- c("TargetedBootstrap", "TargetedBootstrap_Percentile")

# Reference pipeline for the single-stage sweeps below.
REFERENCE_SPEC <- list(Q = "10F_HAL", g = "DataAdaptive", targeting = "Iterative", inference = "CrossFit")

# Default choices: no HAL, no truncation, one fluctuation step, plug-in
# variance.
NAIVE_SPEC <- list(Q = "5F_noHAL", g = "None", targeting = "OneStep_C1", inference = "Standard")

# Base libraries for the Q, g and targeting sweeps. Q_SPECS' use_hal flag adds
# HAL to the Q library.
BASE_SL_LIB_Q <- c("SL.glm", "SL.gam", "SL.bayesglm", "SL.mean")
BASE_SL_LIB_G <- c("SL.glm", "SL.gam", "SL.mean")

# Libraries for the inference-stage sweep only. They add a random forest
# (SL.ranger_reg, 02_pipeline_lib.R) that overfits at small n, which is the
# setting where plug-in and cross-fit variance estimates differ.
INF_SL_LIB_Q <- c("SL.glm", "SL.gam", "SL.ranger_reg", "SL.mean")
INF_SL_LIB_G <- c("SL.glm", "SL.gam", "SL.ranger_reg", "SL.mean")

# ==============================================================================
# run_full_tmle_pipeline(): ONE full replicate, given one arm choice per stage
# ==============================================================================
#' @param sim_data One simulated draw (data.frame with columns Y, A, W...).
#' @param Q_arm,g_arm,targeting_arm,inference_arm Names into the *_SPECS lists.
#' @param true_att True (already-scaled) ATT benchmark.
#' @param sl_lib_Q,sl_lib_g Libraries for the main Q/g fits (Q_arm's use_hal
#'   flag adds HAL on top of sl_lib_Q when requested).
#' @param inf_lib_Q,inf_lib_g Libraries used specifically inside cross-fit
#'   variance estimation (only relevant when inference_arm == "CrossFit").
#' @param V_folds Cross-fitting fold count.
#' @param scale_range b_outcome - a_outcome (scales [0,1] estimates back to
#'   original units).
#' @return One-row data.frame of ATT-level metrics + mechanism diagnostics.
#' @param iter_cap Max iterations for the "Iterative_Capped" targeting arm
#'   only (ignored otherwise). Default 5 -- a small, fixed computational
#'   budget, as opposed to "Iterative"/"Iterative_Converge" which iterate to
#'   convergence (max_iter = 100 inside fluctuate_iterative()).
#' @param B_boot Number of bootstrap resamples for the "TargetedBootstrap"
#'   inference arm only (ignored otherwise). See targeted_bootstrap_variance()
#'   in 02_pipeline_lib.R.
run_full_tmle_pipeline <- function(sim_data, Q_arm, g_arm, targeting_arm, inference_arm,
                                    true_att, sl_lib_Q, sl_lib_g, inf_lib_Q, inf_lib_g,
                                    V_folds = 5, eps_bound = 1e-4, scale_range,
                                    iter_cap = 5, B_boot = 500) {
  W_df  <- sim_data |> dplyr::select(-c(Y, A))
  A_vec <- sim_data$A
  Y_vec <- sim_data$Y
  n     <- nrow(sim_data)
  p_A1  <- mean(A_vec)
  z_crit <- qnorm(0.975)

  # --- Stage 1: Q-model ---
  Qspec <- Q_SPECS[[Q_arm]]
  fit_Q_work <- fit_Q_superlearner(Y_vec, cbind(A = A_vec, W_df), sl_lib_Q, Qspec$folds, Qspec$use_hal)
  Q1_init <- pmin(pmax(predict(fit_Q_work, newdata = cbind(A = 1, W_df))$pred, eps_bound), 1 - eps_bound)
  Q0_init <- pmin(pmax(predict(fit_Q_work, newdata = cbind(A = 0, W_df))$pred, eps_bound), 1 - eps_bound)
  hal_weight <- if (Qspec$use_hal) {
    hal_coef_idx <- grep("hal", names(fit_Q_work$coef), ignore.case = TRUE)
    if (length(hal_coef_idx) > 0) sum(fit_Q_work$coef[hal_coef_idx]) else 0
  } else {
    NA_real_
  }

  # --- Stage 2: g-model / truncation ---
  g_fit <- SuperLearner(Y = A_vec, X = W_df, SL.library = sl_lib_g, family = binomial(),
                         cvControl = list(V = 10, stratifyCV = TRUE))
  g1w_raw <- predict(g_fit, newdata = W_df)$pred
  QA_init <- ifelse(A_vec == 1, Q1_init, Q0_init)
  g_out <- bound_g_arm(g1w_raw, g_arm, n, Y = Y_vec, A = A_vec, W_df = W_df, Q0_pred = QA_init)
  g1_bounded <- g_out$g1w

  adaptive_lower <- data_adaptive_bound(n)

  # --- Stage 3: targeting ---
  target_out <- switch(targeting_arm,
    OneStep_C1   = fluctuate_onestep_c1(Y_vec, A_vec, Q1_init, Q0_init, g1_bounded),
    OneStep_C1C2 = fluctuate_onestep_c1c2(Y_vec, A_vec, Q1_init, Q0_init, g1_bounded),
    Iterative    = fluctuate_iterative(Y_vec, A_vec, Q1_init, Q0_init, g1_bounded, adaptive_lower, p_A1),
    # Same algorithm as "Iterative" with a different iteration limit.
    Iterative_Capped   = fluctuate_iterative(Y_vec, A_vec, Q1_init, Q0_init, g1_bounded, adaptive_lower, p_A1, max_iter = iter_cap),
    Iterative_Converge = fluctuate_iterative(Y_vec, A_vec, Q1_init, Q0_init, g1_bounded, adaptive_lower, p_A1, max_iter = 100),
    stop("Unknown targeting arm: ", targeting_arm)
  )
  Q1_star <- target_out$Q1
  Q0_star <- target_out$Q0
  g1_star <- if (!is.null(target_out$g1)) target_out$g1 else g1_bounded
  steps   <- if (!is.null(target_out$steps)) target_out$steps else 1L

  att_raw    <- mean(Q1_star[A_vec == 1] - Q0_star[A_vec == 1])
  att_scaled <- att_raw * scale_range

  eif_full <- compute_att_eif(A_vec, Y_vec, Q1_star, Q0_star, g1_star, att_raw, p_A1) * scale_range

  # --- Diagnostics: variance and mean of the EIF before and after targeting.
  # Targeting fits Q and g to the same data the EIF is evaluated on, which
  # can shrink the estimated variance; Var_IC_Ratio shows how much.
  att_initial_raw <- mean(Q1_init[A_vec == 1] - Q0_init[A_vec == 1])
  eif_initial <- compute_att_eif(A_vec, Y_vec, Q1_init, Q0_init, g1_bounded, att_initial_raw, p_A1) * scale_range
  var_ic_initial <- mean((eif_initial - mean(eif_initial))^2)
  var_ic_updated <- mean((eif_full - mean(eif_full))^2)

  # --- Stage 4: inference / variance ---
  var_out <- switch(inference_arm,
    Standard     = variance_standard(eif_full, n),
    SecondMoment = variance_second_moment(eif_full, n),
    CrossFit     = crossfit_variance(Y_vec, A_vec, W_df, inf_lib_Q, inf_lib_g, V_folds, adaptive_lower, eps_bound, scale_range),
    # Fixed-nuisance bootstrap; the two arms differ only in the CI below.
    TargetedBootstrap = targeted_bootstrap_variance(Y_vec, A_vec, Q1_init, Q0_init, g1_bounded, B_boot = B_boot, scale_range = scale_range),
    TargetedBootstrap_Percentile = targeted_bootstrap_variance(Y_vec, A_vec, Q1_init, Q0_init, g1_bounded, B_boot = B_boot, scale_range = scale_range),
    stop("Unknown inference arm: ", inference_arm)
  )
  se <- var_out$se
  if (inference_arm == "TargetedBootstrap_Percentile") {
    # Percentile CI from the bootstrap ATT distribution.
    ci_lower <- var_out$ci_lower_pct
    ci_upper <- var_out$ci_upper_pct
  } else {
    ci_lower <- att_scaled - z_crit * se
    ci_upper <- att_scaled + z_crit * se
  }
  covered  <- as.numeric(true_att >= ci_lower & true_att <= ci_upper)

  data.frame(
    ATT_Estimate    = att_scaled,
    Bias            = att_scaled - true_att,
    SE              = se,
    CI_Lower        = ci_lower,
    CI_Upper        = ci_upper,
    CI_Width        = ci_upper - ci_lower,
    Covered         = covered,
    HAL_Weight      = hal_weight,
    N_Selected_Vars = if (g_arm == "CTMLE") length(g_out$selected_vars) else NA_integer_,
    Steps           = steps,
    # EIF variance and mean before and after targeting
    Var_IC_Initial         = var_ic_initial,
    Var_IC_Updated         = var_ic_updated,
    Var_IC_Ratio           = var_ic_updated / var_ic_initial,
    EIF_Mean_Initial       = mean(eif_initial),
    EIF_Mean_PostTargeting = mean(eif_full),
    # Range of the propensity after this g-arm's truncation or selection
    # (positivity diagnostic)

    Min_g1          = min(g1_bounded),
    Max_g1          = max(g1_bounded),
    Fit_OK          = TRUE,
    stringsAsFactors = FALSE
  )
}

.empty_pipeline_row <- function() {
  data.frame(
    ATT_Estimate = NA_real_, Bias = NA_real_, SE = NA_real_,
    CI_Lower = NA_real_, CI_Upper = NA_real_, CI_Width = NA_real_, Covered = NA_real_,
    HAL_Weight = NA_real_, N_Selected_Vars = NA_integer_, Steps = NA_integer_,
    Var_IC_Initial = NA_real_, Var_IC_Updated = NA_real_, Var_IC_Ratio = NA_real_,
    EIF_Mean_Initial = NA_real_, EIF_Mean_PostTargeting = NA_real_,
    Min_g1 = NA_real_, Max_g1 = NA_real_,
    Fit_OK = FALSE, stringsAsFactors = FALSE
  )
}

# ==============================================================================
# Stage sweeps: hold the other three stages at REFERENCE_SPEC, vary one
# ==============================================================================
.run_stage_sweep <- function(B, orig_df, true_fit_Q, sd_error, arm_names, arm_col,
                              build_call, N_samples, num_cores, sweep_name) {
  # Start workers only if no parallel plan is active, so a driver script can
  # reuse one worker pool for a whole run.
  old_plan <- future::plan()
  if (future::nbrOfWorkers() <= 1) {
    future::plan(future::multisession, workers = num_cores)
    on.exit(future::plan(old_plan), add = TRUE)
  }

  run_one_rep <- function(sim_id) {
    # If data generation fails, record empty rows for this replicate rather
    # than stopping the sweep.
    sim_data <- tryCatch(
      generate_sim_data(orig_data = orig_df, N_samples = N_samples, fit_Q = true_fit_Q, sd_error = sd_error),
      error = function(e) {
        cat(sprintf("generate_sim_data() failed for replicate %d: %s\n", sim_id, conditionMessage(e)))
        NULL
      }
    )
    if (is.null(sim_data)) {
      return(purrr::map_dfr(arm_names, function(arm) {
        row <- .empty_pipeline_row()
        row[[arm_col]] <- arm
        cbind(Iteration = sim_id, row)
      }))
    }
    purrr::map_dfr(arm_names, function(arm) {
      row <- tryCatch(build_call(sim_data, arm), error = function(e) .empty_pipeline_row())
      row[[arm_col]] <- arm
      cbind(Iteration = sim_id, row)
    })
  }
  raw <- do.call(rbind, future.apply::future_lapply(seq_len(B), run_one_rep, future.seed = TRUE))

  target_dir <- getOption("sim_target_dir", default = "./sim_output/")
  if (!dir.exists(target_dir)) dir.create(target_dir, recursive = TRUE)
  current_date <- format(Sys.Date(), "%Y_%m_%d")
  save(raw, file = sprintf("%s%s_sweep_B%d_%s.RData", target_dir, sweep_name, B, current_date))

  raw
}

.summarize_sweep <- function(raw, arm_col) {
  raw %>%
    dplyr::filter(Fit_OK) %>%
    dplyr::group_by(.data[[arm_col]]) %>%
    dplyr::summarize(
      Avg_Bias           = mean(Bias),
      Avg_MSE            = mean(Bias^2),
      Empirical_Coverage = mean(Covered),
      Avg_CI_Width       = mean(CI_Width),
      Avg_HAL_Weight     = mean(HAL_Weight, na.rm = TRUE),
      Avg_N_Selected     = mean(N_Selected_Vars, na.rm = TRUE),
      Avg_Steps          = mean(Steps),
      N_Successful       = dplyr::n(),
      .groups = "drop"
    )
}

#' Downstream ATT sweep across the 6 Q-arms, holding g/targeting/inference at
#' REFERENCE_SPEC.
sweep_Q_stage <- function(B, orig_df, true_fit_Q, sd_error, true_att, a_outcome, b_outcome,
                           N_samples = 100, num_cores = 4, V_folds = 5) {
  scale_range <- b_outcome - a_outcome
  build_call <- function(sim_data, arm) {
    run_full_tmle_pipeline(sim_data, arm, REFERENCE_SPEC$g, REFERENCE_SPEC$targeting, REFERENCE_SPEC$inference,
                            true_att, BASE_SL_LIB_Q, BASE_SL_LIB_G, BASE_SL_LIB_Q, BASE_SL_LIB_G,
                            V_folds, scale_range = scale_range)
  }
  raw <- .run_stage_sweep(B, orig_df, true_fit_Q, sd_error, names(Q_SPECS), "Q_Arm", build_call, N_samples, num_cores, "Q")
  list(raw_data = raw, summary_table = .summarize_sweep(raw, "Q_Arm"))
}

#' Downstream ATT sweep across the 4 g-arms, holding Q/targeting/inference at
#' REFERENCE_SPEC.
sweep_g_stage <- function(B, orig_df, true_fit_Q, sd_error, true_att, a_outcome, b_outcome,
                          N_samples = 100, num_cores = 4, V_folds = 5) {
  scale_range <- b_outcome - a_outcome
  build_call <- function(sim_data, arm) {
    run_full_tmle_pipeline(sim_data, REFERENCE_SPEC$Q, arm, REFERENCE_SPEC$targeting, REFERENCE_SPEC$inference,
                            true_att, BASE_SL_LIB_Q, BASE_SL_LIB_G, BASE_SL_LIB_Q, BASE_SL_LIB_G,
                            V_folds, scale_range = scale_range)
  }
  raw <- .run_stage_sweep(B, orig_df, true_fit_Q, sd_error, G_SPECS, "G_Arm", build_call, N_samples, num_cores, "g")
  list(raw_data = raw, summary_table = .summarize_sweep(raw, "G_Arm"))
}

#' Downstream ATT sweep across the 3 targeting arms, holding Q/g/inference at
#' REFERENCE_SPEC.
sweep_targeting_stage <- function(B, orig_df, true_fit_Q, sd_error, true_att, a_outcome, b_outcome,
                                   N_samples = 100, num_cores = 4, V_folds = 5) {
  scale_range <- b_outcome - a_outcome
  build_call <- function(sim_data, arm) {
    run_full_tmle_pipeline(sim_data, REFERENCE_SPEC$Q, REFERENCE_SPEC$g, arm, REFERENCE_SPEC$inference,
                            true_att, BASE_SL_LIB_Q, BASE_SL_LIB_G, BASE_SL_LIB_Q, BASE_SL_LIB_G,
                            V_folds, scale_range = scale_range)
  }
  raw <- .run_stage_sweep(B, orig_df, true_fit_Q, sd_error, TARGETING_SPECS, "Targeting_Arm", build_call, N_samples, num_cores, "targeting")
  list(raw_data = raw, summary_table = .summarize_sweep(raw, "Targeting_Arm"))
}

#' Downstream ATT sweep across the 3 inference/variance arms, holding
#' Q/g/targeting at REFERENCE_SPEC. All three arms use the INF_SL_LIB_*
#' libraries, so they share the same nuisance fits.
sweep_inference_stage <- function(B, orig_df, true_fit_Q, sd_error, true_att, a_outcome, b_outcome,
                                   N_samples = 100, num_cores = 4, V_folds = 5) {
  scale_range <- b_outcome - a_outcome
  build_call <- function(sim_data, arm) {
    run_full_tmle_pipeline(sim_data, REFERENCE_SPEC$Q, REFERENCE_SPEC$g, REFERENCE_SPEC$targeting, arm,
                            true_att, INF_SL_LIB_Q, INF_SL_LIB_G, INF_SL_LIB_Q, INF_SL_LIB_G,
                            V_folds, scale_range = scale_range)
  }
  raw <- .run_stage_sweep(B, orig_df, true_fit_Q, sd_error, INFERENCE_SPECS, "Inference_Arm", build_call, N_samples, num_cores, "inference")
  list(raw_data = raw, summary_table = .summarize_sweep(raw, "Inference_Arm"))
}

# ==============================================================================
# Capstone: naive full pipeline vs. recommended full pipeline
# ==============================================================================
#' Same B common draws as the stage sweeps; NAIVE_SPEC vs REFERENCE_SPEC,
#' full ATT bias/MSE/coverage/CI-width comparison.
run_capstone_comparison <- function(B, orig_df, true_fit_Q, sd_error, true_att, a_outcome, b_outcome,
                                     N_samples = 100, num_cores = 4, V_folds = 5) {
  scale_range <- b_outcome - a_outcome
  # Start workers only if no parallel plan is active (see .run_stage_sweep()).
  old_plan <- future::plan()
  if (future::nbrOfWorkers() <= 1) {
    future::plan(future::multisession, workers = num_cores)
    on.exit(future::plan(old_plan), add = TRUE)
  }

  run_one_rep <- function(sim_id) {
    # See .run_stage_sweep() for why data generation is inside tryCatch.
    sim_data <- tryCatch(
      generate_sim_data(orig_data = orig_df, N_samples = N_samples, fit_Q = true_fit_Q, sd_error = sd_error),
      error = function(e) {
        cat(sprintf("generate_sim_data() failed for replicate %d: %s\n", sim_id, conditionMessage(e)))
        NULL
      }
    )
    specs <- list(Naive = NAIVE_SPEC, Recommended = REFERENCE_SPEC)
    if (is.null(sim_data)) {
      return(purrr::map_dfr(names(specs), function(nm) {
        row <- .empty_pipeline_row()
        row$Pipeline <- nm
        cbind(Iteration = sim_id, row)
      }))
    }
    purrr::map_dfr(names(specs), function(nm) {
      spec <- specs[[nm]]
      row <- tryCatch(
        run_full_tmle_pipeline(sim_data, spec$Q, spec$g, spec$targeting, spec$inference,
                                true_att, BASE_SL_LIB_Q, BASE_SL_LIB_G, BASE_SL_LIB_Q, BASE_SL_LIB_G,
                                V_folds, scale_range = scale_range),
        error = function(e) .empty_pipeline_row()
      )
      row$Pipeline <- nm
      cbind(Iteration = sim_id, row)
    })
  }
  raw <- do.call(rbind, future.apply::future_lapply(seq_len(B), run_one_rep, future.seed = TRUE))

  summary_table <- raw %>%
    dplyr::filter(Fit_OK) %>%
    dplyr::group_by(Pipeline) %>%
    dplyr::summarize(
      Avg_Bias           = mean(Bias),
      Avg_MSE            = mean(Bias^2),
      Empirical_Coverage = mean(Covered),
      Avg_CI_Width       = mean(CI_Width),
      N_Successful       = dplyr::n(),
      .groups = "drop"
    ) %>%
    dplyr::arrange(match(Pipeline, c("Naive", "Recommended")))

  target_dir <- getOption("sim_target_dir", default = "./sim_output/")
  if (!dir.exists(target_dir)) dir.create(target_dir, recursive = TRUE)
  current_date <- format(Sys.Date(), "%Y_%m_%d")
  save(raw, summary_table, file = sprintf("%scapstone_evaluation_B%d_%s.RData", target_dir, B, current_date))

  list(raw_data = raw, summary_table = summary_table)
}

#' Density plot of the Naive vs Recommended ATT sampling distributions.
generate_plot_capstone <- function(raw_data, true_val, save_plots = TRUE) {
  target_dir <- getOption("sim_target_dir", default = "./sim_output/")
  plot_data <- raw_data %>% dplyr::filter(Fit_OK) %>%
    dplyr::mutate(Pipeline = factor(Pipeline, levels = c("Naive", "Recommended")))

  p <- ggplot(plot_data, aes(x = ATT_Estimate)) +
    geom_vline(xintercept = true_val, linetype = "dotted", color = "black", linewidth = 0.8) +
    geom_density(aes(linetype = Pipeline), linewidth = 0.8, color = "black") +
    theme_classic() +
    labs(
      title = "Naive vs. Recommended Full TMLE Pipeline",
      subtitle = "Same B simulated draws; only the per-stage specification choices differ",
      x = "Estimated ATT (Chronological Years)", y = "Density", linetype = "Pipeline"
    ) +
    theme(plot.title = element_text(face = "bold", size = 12, hjust = 0.5),
          legend.position = "bottom")

  print(p)
  if (save_plots) {
    if (!dir.exists(target_dir)) dir.create(target_dir, recursive = TRUE)
    ggsave(paste0(target_dir, "capstone_naive_vs_recommended.png"), plot = p, width = 11.8, height = 9.1, dpi = 300)
  }
  p
}

# ==============================================================================
# EXAMPLE EXECUTION
# ==============================================================================
# Runs only when this file is sourced directly. Other scripts set
#   skip_example_execution <- TRUE
# before sourcing it to load the definitions without running the example.

if (!exists("skip_example_execution") || !isTRUE(skip_example_execution)) {
  B_ref     <- 30
  cores_ref <- 4

  cat("\n########## Q-STAGE SWEEP (downstream ATT, reference-held) ##########\n")
  q_sweep <- sweep_Q_stage(B = B_ref, orig_df = observed_df, true_fit_Q = fit_Q, sd_error = sd_residual,
                            true_att = true_ATT_years, a_outcome = a_outcome, b_outcome = b_outcome,
                            N_samples = N_samples, num_cores = cores_ref)
  print(as.data.frame(q_sweep$summary_table))

  cat("\n########## g-STAGE SWEEP (downstream ATT, reference-held) ##########\n")
  g_sweep <- sweep_g_stage(B = B_ref, orig_df = observed_df, true_fit_Q = fit_Q, sd_error = sd_residual,
                            true_att = true_ATT_years, a_outcome = a_outcome, b_outcome = b_outcome,
                            N_samples = N_samples, num_cores = cores_ref)
  print(as.data.frame(g_sweep$summary_table))

  cat("\n########## TARGETING-STAGE SWEEP (downstream ATT, reference-held) ##########\n")
  targeting_sweep <- sweep_targeting_stage(B = B_ref, orig_df = observed_df, true_fit_Q = fit_Q, sd_error = sd_residual,
                                            true_att = true_ATT_years, a_outcome = a_outcome, b_outcome = b_outcome,
                                            N_samples = N_samples, num_cores = cores_ref)
  print(as.data.frame(targeting_sweep$summary_table))

  cat("\n########## INFERENCE-STAGE SWEEP (downstream ATT, reference-held) ##########\n")
  inference_sweep <- sweep_inference_stage(B = B_ref, orig_df = observed_df, true_fit_Q = fit_Q, sd_error = sd_residual,
                                            true_att = true_ATT_years, a_outcome = a_outcome, b_outcome = b_outcome,
                                            N_samples = N_samples, num_cores = cores_ref)
  print(as.data.frame(inference_sweep$summary_table))

  cat("\n########## CAPSTONE: NAIVE vs RECOMMENDED ##########\n")
  capstone <- run_capstone_comparison(B = B_ref, orig_df = observed_df, true_fit_Q = fit_Q, sd_error = sd_residual,
                                       true_att = true_ATT_years, a_outcome = a_outcome, b_outcome = b_outcome,
                                       N_samples = N_samples, num_cores = cores_ref)
  print(as.data.frame(capstone$summary_table))
  generate_plot_capstone(capstone$raw_data, true_val = true_ATT_years, save_plots = TRUE)
}
