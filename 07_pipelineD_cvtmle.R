# ==============================================================================
# 07_pipelineD_cvtmle.R
# ==============================================================================
# Runs two parts:
#
#   1. Pipeline D: a full CV-TMLE (Zheng & van der Laan 2011) built from
#      Pipeline C's ("Extensive") nuisance learners and targeting: 20-fold
#      SuperLearner + HAL for Q, C-TMLE for g, iterate to convergence. Q and g
#      are refit on each of V_cv training splits and predicted on the held-out
#      split; the fluctuation is fit to the pooled out-of-fold predictions; the
#      point estimate and its EIF-based variance both come from those targeted
#      out-of-fold predictions. Run on its own simulated draws (B_D per n).
#      In the paper, this CV-TMLE pipeline is reported as Pipeline C. The
#      Naive/Moderate rows (Pipelines A and B) come from 06_run_simulation.R.
#      On each of D's draws the script also fits
#        C_paired  the non-CV Extensive pipeline, so the two are a paired
#                  comparison, and
#        D_V10     D with 10 CV-TMLE folds, at n = 100 and 250 only.
#      D additionally records the g-weighted plug-in estimate with its
#      coverage, and a fold-averaged CV-TMLE variance with its coverage.
#
#   2. Inference-stage decomposition with a fourth arm. Q, g and targeting
#      are held at Pipeline B ("Moderate"), as in
#      05_stage_decomposition_evaluation.R, and the arms share common draws:
#        V-A  Standard            (run_full_tmle_pipeline)
#        V-B  CrossFit            (run_full_tmle_pipeline)
#        V-C  TargetedBootstrap   (run_full_tmle_pipeline; the fixed-nuisance
#                                  bootstrap in the paper)
#        V-D  CVTMLE              (run_cvtmle_pipeline() below, with Pipeline
#                                  B's Q/g/targeting choices)
#
# The per-stage fitting functions come from 02_pipeline_lib.R; this file adds
# only the CV-TMLE wrapper.
#
# USAGE (from the repo directory):
#   Rscript 07_pipelineD_cvtmle.R <part> <mode> [design]
#     part   = inference | D | both
#     mode   = smoke | full      (smoke: tiny B, 2 sample sizes, 4 workers)
#     design = plasmode (default) | synthetic
#   e.g.
#     Rscript 07_pipelineD_cvtmle.R both smoke              # run first
#     nohup Rscript 07_pipelineD_cvtmle.R inference full > run07_inference.out 2>&1 &
#     nohup Rscript 07_pipelineD_cvtmle.R D full         > run07_D.out 2>&1 &
#   (run the two full parts one after the other, not at the same time -- each
#    uses all `workers` cores)
#
# OUTPUT: <OUT_ROOT>/pipelineD_cvtmle_<mode>/ (OUT_ROOT defaults to
# sim_output/plasmode or sim_output/fully_synthetic; override with the
# environment variable SIM_CVTMLE_OUT_ROOT). One .RData per (part, n) is written as
# soon as that sample size finishes, so a crash at n = 1000 keeps n = 100-500.
# Rerunning the same command skips sample sizes that already have a file
# (after checking the saved CONFIG matches), so a crashed run can be resumed.
# ==============================================================================

args   <- commandArgs(trailingOnly = TRUE)
PART   <- if (length(args) >= 1) args[1] else "both"
MODE   <- if (length(args) >= 2) args[2] else "smoke"
DESIGN <- if (length(args) >= 3) args[3] else "plasmode"
if (!PART %in% c("inference", "D", "both")) stop("part must be one of: inference, D, both")
if (!MODE %in% c("smoke", "full"))          stop("mode must be one of: smoke, full")
if (!DESIGN %in% c("plasmode", "synthetic")) stop("design must be one of: plasmode, synthetic")

# ==============================================================================
# CONFIGURATION. Printed at startup and saved in every output file.
# ==============================================================================
CONFIG <- list(
  # Libraries: identical to 06_run_simulation.R, which produced the B = 1000
  # pipeline run; inf_lib_* default to these too.
  sl_lib_Q   = c("SL.glm", "SL.gam", "SL.bayesglm", "SL.mean"),
  sl_lib_g   = c("SL.glm", "SL.gam", "SL.glmnet", "SL.mean"),
  V_folds    = 5,      # Pipeline B's cross-fit variance folds (V-B)
  V_cv       = 5,      # CV-TMLE outer folds (Pipeline D and V-D), stratified by A
  iter_cap   = 5,      # Pipeline B's targeting iteration cap
  B_boot     = 500,    # fixed-nuisance bootstrap resamples (V-C), as in 06_run_simulation.R
  eps_bound  = 1e-4,   # Q prediction clipping, run_full_tmle_pipeline() default
  n_seq      = c(100, 250, 500, 1000),
  B_D        = 1000,   # Pipeline D replicates per n (matches the A/B/C table)
  # On the same draws as D: Pipeline C refit unchanged ("C_paired"), so C vs D
  # is a paired comparison, and D with 10 CV-TMLE folds ("D_V10") at small n.
  run_paired_C      = TRUE,
  V_cv_sensitivity  = 10,
  n_sensitivity     = c(100, 250),
  B_inference = 250,   # inference-decomposition replicates per n (matches appendix)
  workers    = 60,
  seed_D         = 20261101L,   # L'Ecuyer stream seeds (offset by n below)
  seed_inference = 20261102L,
  # Simulation truth of the CRELES plasmode setup as of Oct 30, 2026. The Aug 2026
  # runs (A/B/C table, all decompositions) used 0.5675985; the same setup file,
  # data and R version now give 0.5684872 because fit_Q refits slightly
  # differently, and the Aug fit_Q was not saved. D, its paired C and the
  # inference decomposition here all use the current fit_Q, which is saved in
  # every output file (FIT_Q) along with sessionInfo() (SESSION_INFO).
  expected_truth = 0.5684872,
  truth_tol      = 1e-6,
  # Check the truth and sample size against the paper's CRELES run. Set
  # SIM_CHECK_PAPER_TRUTH=true to enable; leave off for any other data.
  check_paper_truth = tolower(Sys.getenv("SIM_CHECK_PAPER_TRUTH", "false")) == "true"
)
if (MODE == "smoke") {
  CONFIG$B_D <- 3; CONFIG$B_inference <- 3
  CONFIG$n_seq <- c(100, 250); CONFIG$workers <- 4; CONFIG$B_boot <- 50
}

# Each future worker should use one thread; otherwise BLAS/OpenMP threads
# multiply across 60 workers and oversubscribe the machine. Set before the
# workers are launched so they inherit it.
Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1")
options(future.globals.maxSize = 4 * 1024^3)

# ==============================================================================
# Setup: data, then the shared function libraries (same order as 06_run_simulation.R)
# ==============================================================================
skip_example_execution <- TRUE
if (DESIGN == "plasmode") {
  if (!file.exists("00_plasmode_setup.R")) stop("design = plasmode needs 00_plasmode_setup.R; copy and fill in 00_plasmode_setup_template.R")
  source("00_plasmode_setup.R")
} else source("01_generate_fake_data.R")
source("02_pipeline_lib.R")
source("03_reference_pipeline.R")
source("04_recommended_pipelines_evaluation.R")

out_root <- Sys.getenv("SIM_CVTMLE_OUT_ROOT",
                       if (DESIGN == "plasmode") "sim_output/plasmode" else "sim_output/fully_synthetic")
out_dir <- file.path(out_root, paste0("pipelineD_cvtmle_", MODE))
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

log_file <- file.path(out_dir, paste0("run07_", PART, "_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".txt"))
log_con  <- file(log_file, open = "wt")
sink(log_con, type = "output", split = TRUE)

cat(sprintf("========== 07_pipelineD_cvtmle.R  part=%s  mode=%s  design=%s  started %s ==========\n",
            PART, MODE, DESIGN, format(Sys.time())))
cat("Output directory:", out_dir, "\n\nCONFIG:\n")
str(CONFIG)
src_files <- c(if (DESIGN == "plasmode") "00_plasmode_setup.R" else "01_generate_fake_data.R",
               "02_pipeline_lib.R", "03_reference_pipeline.R", "04_recommended_pipelines_evaluation.R",
               "07_pipelineD_cvtmle.R")
SOURCE_MD5 <- tools::md5sum(src_files)
cat("\nmd5 of sourced files:\n"); print(SOURCE_MD5)
SESSION_INFO <- sessionInfo()
cat("\n"); print(SESSION_INFO)

# ==============================================================================
# Checks run before any replicates.
# ==============================================================================
required <- c("observed_df", "fit_Q", "sd_residual", "a_outcome", "b_outcome",
              "true_ATT_years", "generate_sim_data")
missing_obj <- required[!vapply(required, exists, logical(1))]
if (length(missing_obj) > 0) stop("Setup did not create: ", paste(missing_obj, collapse = ", "))

scale_range <- b_outcome - a_outcome
if (!(is.finite(scale_range) && scale_range > 0)) stop("b_outcome - a_outcome is not positive")

cat(sprintf("\nTruth (true_ATT_years): %.7f\n", true_ATT_years))
if (DESIGN == "plasmode" && CONFIG$check_paper_truth) {
  if (abs(true_ATT_years - CONFIG$expected_truth) > CONFIG$truth_tol) {
    stop(sprintf("Truth is %.7f, expected %.7f. The data-generating setup differs from the one behind the A/B/C table; not running.",
                 true_ATT_years, CONFIG$expected_truth))
  }
  if (nrow(observed_df) != 1081 || sum(observed_df$A) != 206) {
    stop(sprintf("observed_df has %d rows and %d treated; expected 1081 and 206.",
                 nrow(observed_df), sum(observed_df$A)))
  }
}

expected_specs <- list(
  Naive     = list(Q = "5F_noHAL",  g = "None",         targeting = "OneStep_C1C2",       inference = "Standard"),
  Moderate  = list(Q = "10F_noHAL", g = "DataAdaptive", targeting = "Iterative_Capped",   inference = "CrossFit"),
  Extensive = list(Q = "20F_HAL",   g = "CTMLE",        targeting = "Iterative_Converge", inference = "TargetedBootstrap")
)
if (!identical(RECOMMENDED_PIPELINE_SPECS, expected_specs)) {
  stop("RECOMMENDED_PIPELINE_SPECS in 04_recommended_pipelines_evaluation.R no longer matches the specs behind the paper.")
}
SPEC_C <- RECOMMENDED_PIPELINE_SPECS$Extensive
SPEC_B <- RECOMMENDED_PIPELINE_SPECS$Moderate

test_draw <- generate_sim_data(orig_data = observed_df, N_samples = 50, fit_Q = fit_Q, sd_error = sd_residual)
if (!identical(names(test_draw), names(observed_df))) stop("generate_sim_data() returns different columns than observed_df")
if (any(test_draw$Y < 0 | test_draw$Y > 1)) stop("generate_sim_data() returned Y outside [0, 1]")
if (!all(test_draw$A %in% c(0, 1))) stop("generate_sim_data() returned non-binary A")
rm(test_draw)
FIT_Q <- fit_Q   # the data-generating outcome model, saved with every result file

n_avail <- parallelly::availableCores()
cat(sprintf("Cores available: %d | workers requested: %d\n", n_avail, CONFIG$workers))
if (n_avail < CONFIG$workers) {
  warning(sprintf("Only %d cores available but %d workers requested.", n_avail, CONFIG$workers))
}
cat("Pre-flight checks passed.\n")

# ==============================================================================
# CV-TMLE
# ==============================================================================

#' Fold labels 1..V assigned separately within A = 1 and A = 0, so every
#' training split keeps about (V-1)/V of each treatment group.
cvtmle_fold_ids <- function(A_vec, V) {
  folds <- integer(length(A_vec))
  for (a in c(0, 1)) {
    idx <- which(A_vec == a)
    labels <- rep(seq_len(V), length.out = length(idx))
    folds[idx] <- labels[sample.int(length(labels))]
  }
  folds
}

#' Fit Q and g on the training split for fold v and predict on the held-out
#' split. Each step mirrors run_full_tmle_pipeline() (03) stage for stage; the
#' two differences are noted inline.
fit_cvtmle_fold <- function(v, folds, Y_vec, A_vec, W_df, Q_arm, g_arm,
                            sl_lib_Q, sl_lib_g, n_full, eps_bound) {
  tr <- which(folds != v)
  va <- which(folds == v)
  W_tr <- W_df[tr, , drop = FALSE]
  W_va <- W_df[va, , drop = FALSE]
  clip_Q <- function(p) pmin(pmax(as.numeric(p), eps_bound), 1 - eps_bound)

  # --- Q-model (same call as run_full_tmle_pipeline, on the training split) ---
  Qspec <- Q_SPECS[[Q_arm]]
  fit_Q_v <- fit_Q_superlearner(Y_vec[tr], cbind(A = A_vec[tr], W_tr), sl_lib_Q, Qspec$folds, Qspec$use_hal)
  Q1_va <- clip_Q(predict(fit_Q_v, newdata = cbind(A = 1, W_va))$pred)
  Q0_va <- clip_Q(predict(fit_Q_v, newdata = cbind(A = 0, W_va))$pred)
  hal_weight <- if (Qspec$use_hal) {
    hal_coef_idx <- grep("hal", names(fit_Q_v$coef), ignore.case = TRUE)
    if (length(hal_coef_idx) > 0) sum(fit_Q_v$coef[hal_coef_idx]) else 0
  } else {
    NA_real_
  }

  # --- g-model SuperLearner ---
  # Difference 1: run_full_tmle_pipeline() uses a fixed internal V = 10 with
  # stratifyCV = TRUE, which errors when either treatment group has fewer than
  # 10 units. A training split at n = 100 can drop below 10 treated, so the
  # internal fold count is capped at the smaller group's size, as
  # crossfit_variance() in 02_pipeline_lib.R already does. When both groups have
  # at least 10 units this is identical to V = 10.
  n_min_class <- min(table(factor(A_vec[tr], levels = c(0, 1))))
  internal_V  <- max(2, min(10, n_min_class))
  g_fit_v <- SuperLearner(Y = A_vec[tr], X = W_tr, SL.library = sl_lib_g, family = binomial(),
                          cvControl = list(V = internal_V, stratifyCV = TRUE))
  g1_raw_va <- as.numeric(predict(g_fit_v, newdata = W_va)$pred)

  # --- g-arm ---
  n_selected <- NA_integer_
  ctmle_fallback <- NA
  if (g_arm == "CTMLE") {
    # Difference 2: custom_ctmle_att() returns in-sample propensities only. It
    # is run on the training split exactly as run_full_tmle_pipeline() runs it
    # on the full sample (Q0_pred = the Q-fit's prediction at the observed A),
    # and its final logistic regression is refit on the same training rows
    # with the selected covariates to predict the held-out split. That refit is
    # the same model custom_ctmle_att() fits internally. The fallback on error
    # and the clipping match bound_g_arm(..., "CTMLE").
    Q1_tr <- clip_Q(predict(fit_Q_v, newdata = cbind(A = 1, W_tr))$pred)
    Q0_tr <- clip_Q(predict(fit_Q_v, newdata = cbind(A = 0, W_tr))$pred)
    QA_tr <- ifelse(A_vec[tr] == 1, Q1_tr, Q0_tr)
    ct <- tryCatch({
      sel <- custom_ctmle_att(Y_vec[tr], A_vec[tr], W_tr, QA_tr)
      g_form <- if (length(sel$selected_vars) == 0) A ~ 1 else reformulate(sel$selected_vars, response = "A")
      g_glm  <- glm(g_form, data = data.frame(A = A_vec[tr], W_tr), family = binomial())
      g1 <- as.numeric(predict(g_glm, newdata = W_va, type = "response"))
      list(g1 = pmin(pmax(g1, 1e-3), 1 - 1e-3), selected_vars = sel$selected_vars, fallback = FALSE)
    }, error = function(e) list(g1 = g1_raw_va, selected_vars = NA, fallback = TRUE))
    g1_va <- pmin(pmax(ct$g1, 1e-6), 1 - 1e-6)
    n_selected <- if (ct$fallback) NA_integer_ else length(ct$selected_vars)
    ctmle_fallback <- ct$fallback
  } else {
    # None / Arbitrary / DataAdaptive only bound the SuperLearner predictions.
    # The data-adaptive bound uses the full sample size n, as in Pipeline B.
    g1_va <- bound_g_arm(g1_raw_va, g_arm, n_full)$g1w
  }

  list(va = va, Q1 = Q1_va, Q0 = Q0_va, g1 = g1_va, hal_weight = hal_weight,
       n_selected = n_selected, ctmle_fallback = ctmle_fallback, internal_V = internal_V)
}

#' One CV-TMLE replicate. Returns a one-row data.frame with the same columns as
#' run_full_tmle_pipeline() plus Converged / ATT_Plugin_Estimate /
#' CTMLE_Fallbacks / Min_Internal_gV.
run_cvtmle_pipeline <- function(sim_data, Q_arm, g_arm, targeting_arm, true_att,
                                sl_lib_Q, sl_lib_g, V_cv = 5, eps_bound = 1e-4,
                                scale_range, iter_cap = 5) {
  W_df  <- sim_data |> dplyr::select(-c(Y, A))
  A_vec <- sim_data$A
  Y_vec <- sim_data$Y
  n     <- nrow(sim_data)
  p_A1  <- mean(A_vec)
  z_crit <- qnorm(0.975)

  folds <- cvtmle_fold_ids(A_vec, V_cv)
  fold_fits <- lapply(seq_len(V_cv), fit_cvtmle_fold, folds = folds, Y_vec = Y_vec, A_vec = A_vec,
                      W_df = W_df, Q_arm = Q_arm, g_arm = g_arm, sl_lib_Q = sl_lib_Q,
                      sl_lib_g = sl_lib_g, n_full = n, eps_bound = eps_bound)

  Q1_init <- Q0_init <- g1_bounded <- rep(NA_real_, n)
  for (ff in fold_fits) {
    Q1_init[ff$va]    <- ff$Q1
    Q0_init[ff$va]    <- ff$Q0
    g1_bounded[ff$va] <- ff$g1
  }
  if (anyNA(Q1_init) || anyNA(Q0_init) || anyNA(g1_bounded)) {
    stop("Out-of-fold predictions missing for some observations")
  }

  adaptive_lower <- data_adaptive_bound(n)

  # Pooled targeting on the out-of-fold predictions: same switch as
  # run_full_tmle_pipeline().
  target_out <- switch(targeting_arm,
    OneStep_C1   = fluctuate_onestep_c1(Y_vec, A_vec, Q1_init, Q0_init, g1_bounded),
    OneStep_C1C2 = fluctuate_onestep_c1c2(Y_vec, A_vec, Q1_init, Q0_init, g1_bounded),
    Iterative    = fluctuate_iterative(Y_vec, A_vec, Q1_init, Q0_init, g1_bounded, adaptive_lower, p_A1),
    Iterative_Capped   = fluctuate_iterative(Y_vec, A_vec, Q1_init, Q0_init, g1_bounded, adaptive_lower, p_A1, max_iter = iter_cap),
    Iterative_Converge = fluctuate_iterative(Y_vec, A_vec, Q1_init, Q0_init, g1_bounded, adaptive_lower, p_A1, max_iter = 100),
    stop("Unknown targeting arm: ", targeting_arm)
  )
  Q1_star <- target_out$Q1
  Q0_star <- target_out$Q0
  g1_star <- if (!is.null(target_out$g1)) target_out$g1 else g1_bounded
  steps   <- if (!is.null(target_out$steps)) target_out$steps else 1L
  converged <- if (!is.null(target_out$converged)) target_out$converged else NA

  # Point estimate: the treated-sample mean, the same form Pipelines A/B/C report.
  att_raw    <- mean(Q1_star[A_vec == 1] - Q0_star[A_vec == 1])
  att_scaled <- att_raw * scale_range
  # Variance: the EIF at the targeted out-of-fold fits (variance_standard()).
  eif_cv  <- compute_att_eif(A_vec, Y_vec, Q1_star, Q0_star, g1_star, att_raw, p_A1) * scale_range
  var_out <- variance_standard(eif_cv, n)
  se <- var_out$se
  ci_lower <- att_scaled - z_crit * se
  ci_upper <- att_scaled + z_crit * se

  # Diagnostic: the g-weighted plug-in sum(g* tau*) / sum(g*) at the same
  # targeted fits (the representation chosen in the paper), with its own
  # EIF-based Wald interval.
  att_plugin_raw    <- sum(g1_star * (Q1_star - Q0_star)) / sum(g1_star)
  att_plugin_scaled <- att_plugin_raw * scale_range
  eif_plugin <- compute_att_eif(A_vec, Y_vec, Q1_star, Q0_star, g1_star, att_plugin_raw, p_A1) * scale_range
  se_plugin  <- variance_standard(eif_plugin, n)$se
  covered_plugin <- as.numeric(abs(att_plugin_scaled - true_att) <= z_crit * se_plugin)

  # Diagnostic: fold-averaged CV-TMLE variance, the mean over folds of the
  # within-fold variance of the EIF, in place of the pooled variance.
  var_fold <- mean(vapply(seq_len(V_cv), function(v) {
    e <- eif_cv[folds == v]
    mean((e - mean(e))^2)
  }, numeric(1)))
  se_foldvar <- sqrt(var_fold / n)
  covered_foldvar <- as.numeric(abs(att_scaled - true_att) <= z_crit * se_foldvar)

  att_initial_raw <- mean(Q1_init[A_vec == 1] - Q0_init[A_vec == 1])
  eif_initial <- compute_att_eif(A_vec, Y_vec, Q1_init, Q0_init, g1_bounded, att_initial_raw, p_A1) * scale_range
  var_ic_initial <- mean((eif_initial - mean(eif_initial))^2)
  var_ic_updated <- mean((eif_cv - mean(eif_cv))^2)

  n_sel <- vapply(fold_fits, function(ff) as.numeric(ff$n_selected), numeric(1))
  fallbacks <- vapply(fold_fits, function(ff) isTRUE(ff$ctmle_fallback), logical(1))

  data.frame(
    ATT_Estimate    = att_scaled,
    Bias            = att_scaled - true_att,
    SE              = se,
    CI_Lower        = ci_lower,
    CI_Upper        = ci_upper,
    CI_Width        = ci_upper - ci_lower,
    Covered         = as.numeric(true_att >= ci_lower & true_att <= ci_upper),
    HAL_Weight      = mean(vapply(fold_fits, function(ff) ff$hal_weight, numeric(1))),
    N_Selected_Vars = if (g_arm == "CTMLE" && any(!is.na(n_sel))) mean(n_sel, na.rm = TRUE) else NA_real_,
    Steps           = steps,
    Var_IC_Initial         = var_ic_initial,
    Var_IC_Updated         = var_ic_updated,
    Var_IC_Ratio           = var_ic_updated / var_ic_initial,
    EIF_Mean_Initial       = mean(eif_initial),
    EIF_Mean_PostTargeting = mean(eif_cv),
    Min_g1          = min(g1_bounded),
    Max_g1          = max(g1_bounded),
    Fit_OK          = TRUE,
    Converged           = converged,
    ATT_Plugin_Estimate = att_plugin_scaled,
    SE_Plugin           = se_plugin,
    Covered_Plugin      = covered_plugin,
    SE_FoldVar          = se_foldvar,
    Covered_FoldVar     = covered_foldvar,
    CTMLE_Fallbacks     = if (g_arm == "CTMLE") sum(fallbacks) else NA_integer_,
    Min_Internal_gV     = min(vapply(fold_fits, function(ff) ff$internal_V, numeric(1))),
    stringsAsFactors = FALSE
  )
}

# ==============================================================================
# Replicate wrappers. Errors are caught per arm and the message is stored in
# Error_Msg.
# ==============================================================================
EXTRA_COLS <- list(Converged = NA, ATT_Plugin_Estimate = NA_real_, SE_Plugin = NA_real_,
                   Covered_Plugin = NA_real_, SE_FoldVar = NA_real_, Covered_FoldVar = NA_real_,
                   CTMLE_Fallbacks = NA_integer_,
                   Min_Internal_gV = NA_real_, Runtime_Sec = NA_real_, Error_Msg = NA_character_)

with_extra_cols <- function(row) {
  for (nm in names(EXTRA_COLS)) if (!nm %in% names(row)) row[[nm]] <- EXTRA_COLS[[nm]]
  row
}

timed_arm <- function(fit_fn) {
  err <- NA_character_
  elapsed <- system.time({
    row <- tryCatch(fit_fn(), error = function(e) {
      err <<- conditionMessage(e)
      .empty_pipeline_row()
    })
  })["elapsed"]
  row <- with_extra_cols(row)
  row$Runtime_Sec <- unname(elapsed)
  row$Error_Msg   <- err
  row
}

draw_or_error <- function(N_samples, orig_df, true_fit_Q, sd_error) {
  tryCatch(generate_sim_data(orig_data = orig_df, N_samples = N_samples, fit_Q = true_fit_Q, sd_error = sd_error),
           error = function(e) e)
}

#' One simulated dataset per replicate, shared by up to three fits:
#'   "D"        CV-TMLE with Pipeline C's learners, V_cv folds
#'   "C_paired" Pipeline C as in 04 (same run_full_tmle_pipeline() call)
#'   "D_V10"    D with V_cv_sensitivity folds, only for n in n_sensitivity
make_D_rep <- function(orig_df, true_fit_Q, sd_error, true_att, cfg, scale_range, spec) {
  function(sim_id, N_samples) {
    sim_data <- draw_or_error(N_samples, orig_df, true_fit_Q, sd_error)
    fits <- list(D = function(sd) run_cvtmle_pipeline(sd, spec$Q, spec$g, spec$targeting, true_att,
                                                      cfg$sl_lib_Q, cfg$sl_lib_g, V_cv = cfg$V_cv,
                                                      eps_bound = cfg$eps_bound, scale_range = scale_range,
                                                      iter_cap = cfg$iter_cap))
    if (isTRUE(cfg$run_paired_C)) {
      # Same call and arguments as evaluate_recommended_pipelines() in 04.
      fits$C_paired <- function(sd) run_full_tmle_pipeline(sd, spec$Q, spec$g, spec$targeting, spec$inference,
                                                           true_att, cfg$sl_lib_Q, cfg$sl_lib_g, cfg$sl_lib_Q, cfg$sl_lib_g,
                                                           V_folds = cfg$V_folds, scale_range = scale_range,
                                                           iter_cap = cfg$iter_cap, B_boot = cfg$B_boot)
    }
    if (N_samples %in% cfg$n_sensitivity) {
      fits$D_V10 <- function(sd) run_cvtmle_pipeline(sd, spec$Q, spec$g, spec$targeting, true_att,
                                                     cfg$sl_lib_Q, cfg$sl_lib_g, V_cv = cfg$V_cv_sensitivity,
                                                     eps_bound = cfg$eps_bound, scale_range = scale_range,
                                                     iter_cap = cfg$iter_cap)
    }
    rows <- lapply(names(fits), function(nm) {
      if (inherits(sim_data, "error")) {
        row <- with_extra_cols(.empty_pipeline_row())
        row$Error_Msg <- paste("generate_sim_data:", conditionMessage(sim_data))
      } else {
        row <- timed_arm(function() fits[[nm]](sim_data))
      }
      row$Pipeline  <- nm
      row$N_samples <- N_samples
      cbind(Iteration = sim_id, row)
    })
    dplyr::bind_rows(rows)
  }
}

#' Paired differences (arm minus reference) on shared draws, with Monte Carlo
#' SEs of the differences. Uses replicates where both fits succeeded.
paired_differences <- function(raw, arm, ref) {
  ok <- raw[raw$Fit_OK, c("Iteration", "N_samples", "Pipeline", "ATT_Estimate", "Bias", "Covered", "SE")]
  a <- ok[ok$Pipeline == arm, ]
  r <- ok[ok$Pipeline == ref, ]
  m <- merge(a, r, by = c("Iteration", "N_samples"), suffixes = c("_arm", "_ref"))
  if (nrow(m) == 0) return(NULL)
  m |>
    dplyr::group_by(N_samples) |>
    dplyr::summarize(
      Comparison       = paste(arm, "-", ref),
      N_Pairs          = dplyr::n(),
      Diff_Abs_Error   = mean(abs(Bias_arm) - abs(Bias_ref)),
      MCSE_Abs_Error   = sd(abs(Bias_arm) - abs(Bias_ref)) / sqrt(dplyr::n()),
      Diff_Sq_Error    = mean(Bias_arm^2 - Bias_ref^2),
      MCSE_Sq_Error    = sd(Bias_arm^2 - Bias_ref^2) / sqrt(dplyr::n()),
      Diff_Coverage    = mean(Covered_arm - Covered_ref),
      MCSE_Coverage    = sd(Covered_arm - Covered_ref) / sqrt(dplyr::n()),
      Diff_Mean_SE     = mean(SE_arm - SE_ref),
      Cor_Estimates    = if (dplyr::n() > 2) cor(ATT_Estimate_arm, ATT_Estimate_ref) else NA_real_,
      .groups = "drop"
    )
}

INFERENCE_ARMS <- c(Naive = "Standard", Moderate = "CrossFit", Extensive = "TargetedBootstrap", CVTMLE = "CVTMLE")
INFERENCE_TIER_LABELS <- c(Naive = "V-A", Moderate = "V-B", Extensive = "V-C", CVTMLE = "V-D")

make_inference_rep <- function(orig_df, true_fit_Q, sd_error, true_att, cfg, scale_range, spec) {
  function(sim_id, N_samples) {
    sim_data <- draw_or_error(N_samples, orig_df, true_fit_Q, sd_error)
    rows <- lapply(names(INFERENCE_ARMS), function(tier) {
      arm <- INFERENCE_ARMS[[tier]]
      if (inherits(sim_data, "error")) {
        row <- with_extra_cols(.empty_pipeline_row())
        row$Error_Msg <- paste("generate_sim_data:", conditionMessage(sim_data))
      } else if (arm == "CVTMLE") {
        row <- timed_arm(function() {
          run_cvtmle_pipeline(sim_data, spec$Q, spec$g, spec$targeting, true_att,
                              cfg$sl_lib_Q, cfg$sl_lib_g, V_cv = cfg$V_cv, eps_bound = cfg$eps_bound,
                              scale_range = scale_range, iter_cap = cfg$iter_cap)
        })
      } else {
        # Same call and arguments as run_stage_decomposition() in 05.
        row <- timed_arm(function() {
          run_full_tmle_pipeline(sim_data, spec$Q, spec$g, spec$targeting, arm,
                                 true_att, cfg$sl_lib_Q, cfg$sl_lib_g, cfg$sl_lib_Q, cfg$sl_lib_g,
                                 V_folds = cfg$V_folds, scale_range = scale_range,
                                 iter_cap = cfg$iter_cap, B_boot = cfg$B_boot)
        })
      }
      row$Tier      <- tier
      row$Tier_Label <- INFERENCE_TIER_LABELS[[tier]]
      row$Arm_Value <- arm
      row$N_samples <- N_samples
      cbind(Iteration = sim_id, row)
    })
    dplyr::bind_rows(rows)
  }
}

# ==============================================================================
# Run one block (part) across n_seq, saving after each n; resume-safe.
# ==============================================================================
CONFIG_KEYS_FOR_RESUME <- c("sl_lib_Q", "sl_lib_g", "V_folds", "V_cv", "iter_cap", "B_boot",
                            "eps_bound", "seed_D", "seed_inference", "expected_truth",
                            "run_paired_C", "V_cv_sensitivity", "n_sensitivity")

run_block <- function(label, B, rep_fn, seed_base) {
  files <- character(0)
  for (n_val in CONFIG$n_seq) {
    f <- file.path(out_dir, sprintf("%s_n%d_B%d.RData", label, n_val, B))
    files <- c(files, f)
    if (file.exists(f)) {
      prev <- new.env(); load(f, envir = prev)
      if (!identical(prev$CONFIG_RUN[CONFIG_KEYS_FOR_RESUME], CONFIG[CONFIG_KEYS_FOR_RESUME])) {
        stop(sprintf("%s exists but was run with a different CONFIG. Move it aside before rerunning.", f))
      }
      cat(sprintf("[%s] %s n=%d: already done (%s), skipping\n", format(Sys.time()), label, n_val, basename(f)))
      next
    }
    cat(sprintf("\n[%s] %s n=%d: starting %d replicates on %d workers\n",
                format(Sys.time()), label, n_val, B, future::nbrOfWorkers()))
    t0 <- Sys.time()
    raw_n <- dplyr::bind_rows(future.apply::future_lapply(
      seq_len(B), function(sim_id) rep_fn(sim_id, n_val),
      future.seed = as.integer(seed_base + n_val), future.scheduling = 4
    ))
    CONFIG_RUN <- CONFIG
    TRUTH_RUN  <- true_ATT_years
    save(raw_n, CONFIG_RUN, TRUTH_RUN, SOURCE_MD5, SESSION_INFO, FIT_Q, file = f)
    n_fail <- sum(!raw_n$Fit_OK)
    cat(sprintf("[%s] %s n=%d: done in %.1f min; %d of %d arm-fits failed. Saved %s\n",
                format(Sys.time()), label, n_val, as.numeric(difftime(Sys.time(), t0, units = "mins")),
                n_fail, nrow(raw_n), basename(f)))
    if (n_fail > 0) {
      cat("  Failure messages (count):\n")
      print(sort(table(raw_n$Error_Msg[!raw_n$Fit_OK], useNA = "ifany"), decreasing = TRUE))
    }
  }
  dplyr::bind_rows(lapply(files, function(f) { e <- new.env(); load(f, envir = e); e$raw_n }))
}

summarize_block <- function(raw, group_cols) {
  attempted <- raw |>
    dplyr::group_by(dplyr::across(dplyr::all_of(group_cols))) |>
    dplyr::summarize(N_Attempted = dplyr::n(), N_Failed = sum(!Fit_OK), .groups = "drop")
  ok <- raw |>
    dplyr::filter(Fit_OK) |>
    dplyr::group_by(dplyr::across(dplyr::all_of(group_cols))) |>
    dplyr::summarize(
      Empirical_Bias      = mean(Bias),
      Abs_Bias            = abs(mean(Bias)),
      # Population variance (denominator B) so Bias^2 + Variance == MSE, as in 04/05.
      Empirical_Variance  = mean((ATT_Estimate - mean(ATT_Estimate))^2),
      Empirical_MSE       = mean(Bias^2),
      Empirical_Coverage  = mean(Covered),
      Avg_CI_Width        = mean(CI_Width),
      Mean_Estimated_SE   = mean(SE),
      True_Empirical_SE   = sd(ATT_Estimate),
      SE_Ratio            = Mean_Estimated_SE / True_Empirical_SE,
      Avg_Runtime_Sec     = mean(Runtime_Sec, na.rm = TRUE),
      Avg_HAL_Weight      = mean(HAL_Weight, na.rm = TRUE),
      Avg_N_Selected_Vars = mean(N_Selected_Vars, na.rm = TRUE),
      Avg_Steps           = mean(Steps, na.rm = TRUE),
      Convergence_Rate    = mean(Converged, na.rm = TRUE),
      Total_CTMLE_Fallbacks = sum(CTMLE_Fallbacks, na.rm = TRUE),
      Plugin_Abs_Bias     = abs(mean(ATT_Plugin_Estimate - (ATT_Estimate - Bias))),
      Max_Abs_Plugin_Gap  = suppressWarnings(max(abs(ATT_Plugin_Estimate - ATT_Estimate), na.rm = TRUE)),
      Coverage_Plugin     = mean(Covered_Plugin, na.rm = TRUE),
      Mean_SE_FoldVar     = mean(SE_FoldVar, na.rm = TRUE),
      SE_Ratio_FoldVar    = Mean_SE_FoldVar / True_Empirical_SE,
      Coverage_FoldVar    = mean(Covered_FoldVar, na.rm = TRUE),
      Avg_Var_IC_Ratio    = mean(Var_IC_Ratio, na.rm = TRUE),
      Avg_EIF_Mean_PostTargeting = mean(EIF_Mean_PostTargeting, na.rm = TRUE),
      Avg_Min_g1          = mean(Min_g1, na.rm = TRUE),
      Avg_Max_g1          = mean(Max_g1, na.rm = TRUE),
      N_Successful        = dplyr::n(),
      .groups = "drop"
    ) |>
    dplyr::mutate(
      MCSE_Bias     = sqrt(Empirical_Variance / N_Successful),
      MCSE_Coverage = sqrt(Empirical_Coverage * (1 - Empirical_Coverage) / N_Successful)
    )
  dplyr::left_join(attempted, ok, by = group_cols)
}

# ==============================================================================
# Run
# ==============================================================================
future::plan(future::multisession, workers = CONFIG$workers)

if (PART %in% c("inference", "both")) {
  cat("\n################ INFERENCE-STAGE DECOMPOSITION (V-A, V-B, V-C, V-D) ################\n")
  cat(sprintf("Held at Pipeline B: Q=%s, g=%s, targeting=%s\n", SPEC_B$Q, SPEC_B$g, SPEC_B$targeting))
  rep_inf <- make_inference_rep(observed_df, fit_Q, sd_residual, true_ATT_years, CONFIG, scale_range, SPEC_B)
  raw_inf <- run_block("inference_decomp", CONFIG$B_inference, rep_inf, CONFIG$seed_inference)
  sum_inf <- summarize_block(raw_inf, c("N_samples", "Tier", "Tier_Label", "Arm_Value")) |>
    dplyr::mutate(Tier = factor(Tier, levels = names(INFERENCE_ARMS))) |>
    dplyr::arrange(N_samples, Tier)
  CONFIG_RUN <- CONFIG; TRUTH_RUN <- true_ATT_years
  save(raw_inf, sum_inf, CONFIG_RUN, TRUTH_RUN, SOURCE_MD5, SESSION_INFO, FIT_Q,
       file = file.path(out_dir, sprintf("inference_decomp_ALL_B%d.RData", CONFIG$B_inference)))
  write.csv(sum_inf, file.path(out_dir, "inference_decomp_summary.csv"), row.names = FALSE)
  print(as.data.frame(sum_inf[, c("N_samples", "Tier_Label", "N_Attempted", "N_Failed", "Abs_Bias",
                                  "Empirical_Variance", "Empirical_Coverage", "SE_Ratio", "Avg_Runtime_Sec")]))
}

if (PART %in% c("D", "both")) {
  cat("\n################ PIPELINE D (CV-TMLE with Pipeline C's learners) ################\n")
  cat(sprintf("Q=%s, g=%s, targeting=%s, V_cv=%d\n", SPEC_C$Q, SPEC_C$g, SPEC_C$targeting, CONFIG$V_cv))
  rep_D <- make_D_rep(observed_df, fit_Q, sd_residual, true_ATT_years, CONFIG, scale_range, SPEC_C)
  raw_D <- run_block("pipelineD", CONFIG$B_D, rep_D, CONFIG$seed_D)
  sum_D <- summarize_block(raw_D, c("N_samples", "Pipeline")) |>
    dplyr::mutate(Pipeline = factor(Pipeline, levels = c("C_paired", "D", "D_V10"))) |>
    dplyr::arrange(N_samples, Pipeline)
  paired_D <- dplyr::bind_rows(paired_differences(raw_D, "D", "C_paired"),
                               paired_differences(raw_D, "D_V10", "D"))
  CONFIG_RUN <- CONFIG; TRUTH_RUN <- true_ATT_years
  save(raw_D, sum_D, paired_D, CONFIG_RUN, TRUTH_RUN, SOURCE_MD5, SESSION_INFO, FIT_Q,
       file = file.path(out_dir, sprintf("pipelineD_ALL_B%d.RData", CONFIG$B_D)))
  write.csv(sum_D, file.path(out_dir, "pipelineD_summary.csv"), row.names = FALSE)
  if (!is.null(paired_D)) write.csv(paired_D, file.path(out_dir, "pipelineD_paired_differences.csv"), row.names = FALSE)
  print(as.data.frame(sum_D[, c("N_samples", "Pipeline", "N_Attempted", "N_Failed", "Abs_Bias", "Empirical_Variance",
                                "Empirical_MSE", "Empirical_Coverage", "SE_Ratio", "Convergence_Rate",
                                "Avg_Runtime_Sec")]))
  cat("\nDiagnostics for D (plug-in representation, fold-averaged variance):\n")
  print(as.data.frame(sum_D[sum_D$Pipeline != "C_paired",
                            c("N_samples", "Pipeline", "Max_Abs_Plugin_Gap", "Coverage_Plugin",
                              "SE_Ratio", "SE_Ratio_FoldVar", "Empirical_Coverage", "Coverage_FoldVar")]))
  cat("\nPaired differences on shared draws:\n")
  print(as.data.frame(paired_D))

  # Print the paper's A/B/C summary next to D, for the plasmode design.
  abc_csv <- "results/recommended_pipelines_summary_aug2026.csv"
  if (DESIGN == "plasmode" && file.exists(abc_csv)) {
    abc <- read.csv(abc_csv)
    cat("\nPaper's A/B/C summary (B = 1000) next to D:\n")

    print(dplyr::bind_rows(
      abc[, c("N_samples", "Pipeline", "Empirical_Bias", "Empirical_Variance", "Empirical_MSE", "Empirical_Coverage", "Avg_Runtime_Sec")],
      as.data.frame(sum_D[, c("N_samples", "Pipeline", "Empirical_Bias", "Empirical_Variance", "Empirical_MSE", "Empirical_Coverage", "Avg_Runtime_Sec")])
    ) |> dplyr::arrange(N_samples))
  }
}

future::plan(future::sequential)
cat(sprintf("\n========== finished %s ==========\n", format(Sys.time())))
sink(type = "output")
close(log_con)

# Smoke mode: exit with an error if any arm failed.

if (MODE == "smoke") {
  all_raw <- dplyr::bind_rows(if (exists("raw_inf")) raw_inf, if (exists("raw_D")) raw_D)
  if (any(!all_raw$Fit_OK)) {
    message("SMOKE TEST FAILED: ", sum(!all_raw$Fit_OK), " arm-fits failed. Messages:")
    print(table(all_raw$Error_Msg[!all_raw$Fit_OK]))
    quit(status = 1)
  }
  message("SMOKE TEST PASSED: every arm fit without error.")
}
