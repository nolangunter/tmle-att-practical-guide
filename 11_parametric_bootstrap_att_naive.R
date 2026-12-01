# ==============================================================================
# 11_parametric_bootstrap_att_naive.R
# ==============================================================================
# Parametric bootstrap diagnostic for the ATT (paper appendix): B = 1000
# simulated data sets of the observed sample size, each refit with
# Pipeline A (Naive), to check the sampling distribution, bias and standard
# error calibration of the estimator on data resembling the observed data.
#
# Usage:
#   Rscript 11_parametric_bootstrap_att_naive.R [design]
#   design = synthetic (default; 01_generate_fake_data.R)
#          | plasmode  (00_plasmode_setup.R, the CRELES data in the paper)
# Outputs go to sim_output/parametric_bootstrap/.
#
# Truth. The data setup script is used only for W, A, Y, X_Q and the outcome
# bounds. This diagnostic defines its own reference mechanism: a Q fit and a
# g fit on the observed data, treated as fixed. The truth is the ATT under
# that mechanism by Monte Carlo integration: resample W at a large n, simulate
# A from the fitted g, compute Q1(W) - Q0(W), and average over simulated
# treated units. No targeting is applied to this value. It therefore differs
# from the simulation truth of the main study, which uses a different
# data-generating fit.
#
# Choices:
#   1. The reference Q fit adds SL.ranger to the Moderate library so it can
#      represent A x W effect heterogeneity.
#   2. The reference fit is used only to define the truth and to generate
#      each replicate's data. Each replicate is refit with the Naive pipeline
#      (5-fold Q, no truncation beyond numeric bounds, one-step joint (C1, C2)
#      fluctuation, plug-in variance), chosen for speed.
# ==============================================================================

library(tidyverse)
library(ggplot2)
library(dplyr)
library(tibble)
library(purrr)
library(stringr)
library(SuperLearner)
library(future.apply)
library(progressr)

# ==============================================================================
# Data setup -- used only for W, A, Y, X_Q and a_outcome/b_outcome. fit_Q_real,
# fit_g_real, sd_residual_real and the truth are defined below.
# ==============================================================================
args   <- commandArgs(trailingOnly = TRUE)
DESIGN <- if (length(args) >= 1) args[1] else "synthetic"
if (DESIGN == "plasmode") {
  if (!file.exists("00_plasmode_setup.R")) stop("design = plasmode needs 00_plasmode_setup.R; copy and fill in 00_plasmode_setup_template.R")
  source("00_plasmode_setup.R")
} else {
  source("01_generate_fake_data.R")
}
out_dir <- "sim_output/parametric_bootstrap"
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)
N_BOOT <- as.integer(Sys.getenv("N_BOOT", "1000"))   # set N_BOOT=10 for a smoke test

scale_range <- b_outcome - a_outcome

# ==============================================================================
# Library specification.
# ==============================================================================
q_library <- c("SL.glm", "SL.gam", "SL.bayesglm", "SL.mean")  # Moderate's Q arm
g_library <- c("SL.glm", "SL.gam", "SL.glmnet",   "SL.mean")  # Moderate's g arm
V_FOLDS_Q <- 10
V_FOLDS_G <- 10
EPS_BOUND <- 1e-4  # numeric safety bound to keep predictions off exact 0/1

if (!requireNamespace("ranger", quietly = TRUE)) {
  stop("Package 'ranger' is required for SL.ranger. Install via install.packages('ranger').")
}
q_library_reference <- c(q_library, "SL.ranger")  # one-time reference fit only
g_library_reference <- c(g_library, "SL.ranger")  # one-time reference fit only

V_FOLDS_Q_NAIVE  <- 5     # Naive tier's Q arm -- used for the B-times refit
g_library_naive  <- g_library
G_BOUND_NAIVE    <- 1e-6  # Naive tier: no truncation beyond basic safety

# ==============================================================================
# Shared building blocks
# ==============================================================================

#' Data-adaptive propensity truncation bound (Gruber, Phillips, Lee, van der
#' Laan 2022) -- used for the one-time reference g fit only.
data_adaptive_bound <- function(n) {
  5 / (sqrt(n) * log(n / 5))
}

#' ATT clever covariate H(A,W) = A/P(A=1) - (1-A)*g(1|W) / (P(A=1)*(1-g(1|W))).
clever_covariate_att <- function(A_vec, g1w, p_A1) {
  (A_vec / p_A1) - ((1 - A_vec) * g1w) / (p_A1 * (1 - g1w))
}

#' ATT efficient influence function, D_Y* + D_AW*.
compute_att_eif <- function(A_vec, Y_vec, Q1, Q0, g1, att_est, p_A1) {
  QA   <- ifelse(A_vec == 1, Q1, Q0)
  D_Y  <- ((A_vec / p_A1) - (((1 - A_vec) * g1) / (p_A1 * (1 - g1)))) * (Y_vec - QA)
  D_AW <- (A_vec / p_A1) * (Q1 - Q0 - att_est)
  D_Y + D_AW
}

#' Predict Q1/Q0 from a fitted Q SuperLearner, preserving column order.
predict_Q1_Q0 <- function(fit_Q_obj, W_df) {
  X_temp <- W_df
  X_temp$A <- 1
  X1 <- X_temp[, fit_Q_obj$varNames, drop = FALSE]
  X_temp$A <- 0
  X0 <- X_temp[, fit_Q_obj$varNames, drop = FALSE]
  Q1 <- pmin(pmax(as.vector(predict(fit_Q_obj, newdata = X1, onlySL = TRUE)$pred), EPS_BOUND), 1 - EPS_BOUND)
  Q0 <- pmin(pmax(as.vector(predict(fit_Q_obj, newdata = X0, onlySL = TRUE)$pred), EPS_BOUND), 1 - EPS_BOUND)
  list(Q1 = Q1, Q0 = Q0)
}

# ==============================================================================
# One-time reference fit -- defines truth and generates each bootstrap
# replicate's simulated data. Uses q_library_reference/g_library_reference
# (Moderate base + SL.ranger), not the q_library/g_library used by the Naive
# refits below.
# ==============================================================================
fit_Q_reference <- function(Y_vec, W_df, A_vec, folds = V_FOLDS_Q, library = q_library_reference) {
  X_Q_local <- cbind(A = A_vec, W_df)
  SuperLearner(Y = Y_vec, X = X_Q_local, SL.library = library,
               family = quasibinomial(), cvControl = list(V = folds))
}

fit_g_reference <- function(A_vec, W_df, folds = V_FOLDS_G, library = g_library_reference) {
  fit_g <- SuperLearner(Y = A_vec, X = W_df, SL.library = library,
                         family = binomial(), cvControl = list(V = folds))
  n     <- length(A_vec)
  lb    <- data_adaptive_bound(n)
  g1w_raw <- as.vector(predict(fit_g, onlySL = TRUE)$pred)
  g1w_bounded <- pmin(pmax(g1w_raw, lb), 1 - lb)
  list(fit = fit_g, g1w = g1w_bounded, lower_bound = lb)
}

# ==============================================================================
# Truth by Monte Carlo integration under the fixed (fit_Q, fit_g) reference
# mechanism: resample W, simulate A from g, and average Q1 - Q0 over the
# simulated treated units.
# ==============================================================================
get_true_att <- function(W_df, A_vec, fit_g_obj, fit_Q_obj, n_large = 1e5) {
  idx <- sample(seq_len(nrow(W_df)), n_large, replace = TRUE)
  W_large <- W_df[idx, , drop = FALSE]

  g_preds <- pmin(pmax(as.vector(predict(fit_g_obj$fit, newdata = W_large, onlySL = TRUE)$pred),
                        fit_g_obj$lower_bound), 1 - fit_g_obj$lower_bound)
  A_sim <- rbinom(n_large, 1, prob = g_preds)
  if (is.integer(A_vec)) A_sim <- as.integer(A_sim)

  X_temp <- W_large
  val1 <- if (is.integer(A_vec)) 1L else 1.0
  val0 <- if (is.integer(A_vec)) 0L else 0.0

  X_temp$A <- val1
  X_treated <- X_temp[, fit_Q_obj$varNames, drop = FALSE]
  X_temp$A <- val0
  X_control <- X_temp[, fit_Q_obj$varNames, drop = FALSE]

  Q1 <- pmin(pmax(as.vector(predict(fit_Q_obj, newdata = X_treated, onlySL = TRUE)$pred), EPS_BOUND), 1 - EPS_BOUND)
  Q0 <- pmin(pmax(as.vector(predict(fit_Q_obj, newdata = X_control, onlySL = TRUE)$pred), EPS_BOUND), 1 - EPS_BOUND)

  cate <- Q1 - Q0
  mean(cate[A_sim == 1])
}

# ==============================================================================
# Naive-tier fitting -- used for the per-iteration bootstrap refit (the part
# that runs B times, so this is what determines total runtime).
# ==============================================================================

fit_Q_naive <- function(Y_vec, W_df, A_vec, folds = V_FOLDS_Q_NAIVE) {
  X_Q_local <- cbind(A = A_vec, W_df)
  SuperLearner(Y = Y_vec, X = X_Q_local, SL.library = q_library,
               family = quasibinomial(), cvControl = list(V = folds))
}

fit_g_naive <- function(A_vec, W_df) {
  fit_g <- SuperLearner(Y = A_vec, X = W_df, SL.library = g_library_naive, family = binomial())
  g1w_raw <- as.vector(predict(fit_g, onlySL = TRUE)$pred)
  g1w_bounded <- pmin(pmax(g1w_raw, G_BOUND_NAIVE), 1 - G_BOUND_NAIVE)
  list(fit = fit_g, g1w = g1w_bounded, lower_bound = G_BOUND_NAIVE)
}

#' Single one-step joint (C1,C2) fluctuation -- propensity frozen, one
#' two-parameter glm fit, no iteration.
fluctuate_onestep_c1c2_naive <- function(Y_vec, A_vec, Q1_init, Q0_init, g1_bounded, p_A1) {
  QA_init <- ifelse(A_vec == 1, Q1_init, Q0_init)
  C1 <- clever_covariate_att(A_vec, g1_bounded, p_A1)
  att_init <- mean(Q1_init[A_vec == 1] - Q0_init[A_vec == 1])
  C2 <- Q1_init - Q0_init - att_init

  fit_eps <- tryCatch(
    glm(Y_vec ~ -1 + offset(qlogis(QA_init)) + C1 + C2, family = quasibinomial()),
    error = function(e) NULL
  )
  if (is.null(fit_eps)) {
    eps1 <- 0; eps2 <- 0
  } else {
    cf <- coef(fit_eps)
    eps1 <- if (is.na(cf["C1"])) 0 else cf["C1"]
    eps2 <- if (is.na(cf["C2"])) 0 else cf["C2"]
  }
  Q1 <- plogis(qlogis(Q1_init) + eps1 * 1 + eps2 * C2)
  Q0 <- plogis(qlogis(Q0_init) + eps1 * (-g1_bounded / (1 - g1_bounded)) + eps2 * C2)
  Q1 <- pmin(pmax(Q1, EPS_BOUND), 1 - EPS_BOUND)
  Q0 <- pmin(pmax(Q0, EPS_BOUND), 1 - EPS_BOUND)
  list(Q1 = Q1, Q0 = Q0, g1 = g1_bounded, steps = 1)
}

#' Standard plug-in variance -- EIF evaluated on the same sample, post-
#' fluctuation Q/g, no cross-fitting.
variance_standard_naive <- function(eif_full, n_sample) {
  eif_mean <- mean(eif_full)
  var_plugin <- mean((eif_full - eif_mean)^2)
  list(var = var_plugin, se = sqrt(var_plugin / n_sample))
}

#' One full Naive-tier TMLE fit: 5-fold Q, no truncation, single one-step
#' joint fluctuation, standard plug-in variance.
fit_full_naive_tmle <- function(Y_vec, A_vec, W_df) {
  n <- length(A_vec)
  p_A1 <- mean(A_vec)

  fit_Q_local <- fit_Q_naive(Y_vec, W_df, A_vec)
  g_out  <- fit_g_naive(A_vec, W_df)
  Q_init <- predict_Q1_Q0(fit_Q_local, W_df)

  att_initial <- mean(Q_init$Q1[A_vec == 1] - Q_init$Q0[A_vec == 1])
  eif_initial <- compute_att_eif(A_vec, Y_vec, Q_init$Q1, Q_init$Q0, g_out$g1w, att_initial, p_A1)
  var_ic_initial <- mean((eif_initial - mean(eif_initial))^2)

  fluct <- fluctuate_onestep_c1c2_naive(Y_vec, A_vec, Q_init$Q1, Q_init$Q0, g_out$g1w, p_A1)
  att_est <- mean(fluct$Q1[A_vec == 1] - fluct$Q0[A_vec == 1])
  eif_updated <- compute_att_eif(A_vec, Y_vec, fluct$Q1, fluct$Q0, fluct$g1, att_est, p_A1)
  var_ic_updated <- mean((eif_updated - mean(eif_updated))^2)

  var_out <- variance_standard_naive(eif_updated, n)

  list(
    att = att_est, se = var_out$se, steps = 1,
    var_ic_initial = var_ic_initial, var_ic_updated = var_ic_updated,
    var_ic_ratio = var_ic_updated / var_ic_initial,
    min_g1 = min(g_out$g1w), max_g1 = max(g_out$g1w)
  )
}

# ==============================================================================
# Parametric bootstrap driver -- generates each replicate's data by
# resampling W, simulating A from the reference g fit, and simulating Y from
# the reference Q fit plus residual noise (matching get_true_att()'s own
# mechanism above), then refits using the Naive pipeline.
# ==============================================================================
parametric_bootstrap_naive <- function(W_df, A_vec, Y_vec,
                                        fit_g_obj, fit_Q_obj,
                                        sd_residual_real,
                                        n_iterations = 1000,
                                        seed_start = 123,
                                        n_cores = parallel::detectCores() - 1) {
  # Evaluate the lazy arguments here so their values, not unevaluated
  # promises, are sent to the multisession workers.
  force(W_df); force(A_vec); force(Y_vec)
  force(fit_g_obj); force(fit_Q_obj); force(sd_residual_real)
  force(n_iterations); force(seed_start); force(n_cores)

  n <- nrow(W_df)
  W_df <- as.data.frame(W_df)
  A_is_integer <- is.integer(A_vec)

  old_plan <- future::plan()
  future::plan(future::multisession, workers = n_cores)
  on.exit(future::plan(old_plan), add = TRUE)

  results <- future.apply::future_lapply(
    seed_start:(seed_start + n_iterations - 1),
    function(s) {
      set.seed(s)
      elapsed <- system.time({
        idx <- sample(seq_len(n), n, replace = TRUE)
        W_boot <- W_df[idx, , drop = FALSE]

        g_preds <- pmin(pmax(as.vector(predict(fit_g_obj$fit, newdata = W_boot, onlySL = TRUE)$pred),
                              fit_g_obj$lower_bound), 1 - fit_g_obj$lower_bound)
        A_boot <- rbinom(n, 1, prob = g_preds)
        if (A_is_integer) A_boot <- as.integer(A_boot)

        X_boot_Q <- cbind(A = A_boot, W_boot)
        X_boot_Q <- X_boot_Q[, fit_Q_obj$varNames, drop = FALSE]
        Q_boot_mean <- pmin(pmax(as.vector(predict(fit_Q_obj, newdata = X_boot_Q, onlySL = TRUE)$pred),
                                  EPS_BOUND), 1 - EPS_BOUND)
        Y_boot <- pmin(pmax(Q_boot_mean + rnorm(n, 0, sd_residual_real), EPS_BOUND), 1 - EPS_BOUND)

        fit_out <- tryCatch(
          fit_full_naive_tmle(Y_boot, A_boot, W_boot),
          error = function(e) {
            message(paste("Error in iteration", s, ":", e$message))
            NULL
          }
        )
      })["elapsed"]

      if (is.null(fit_out)) {
        return(c(att = NA_real_, se = NA_real_, steps = NA_real_,
                 var_ic_initial = NA_real_, var_ic_updated = NA_real_, var_ic_ratio = NA_real_,
                 min_g1 = NA_real_, max_g1 = NA_real_, runtime_sec = unname(elapsed)))
      }
      c(att = fit_out$att, se = fit_out$se, steps = fit_out$steps,
        var_ic_initial = fit_out$var_ic_initial, var_ic_updated = fit_out$var_ic_updated,
        var_ic_ratio = fit_out$var_ic_ratio, min_g1 = fit_out$min_g1, max_g1 = fit_out$max_g1,
        runtime_sec = unname(elapsed))
    },
    future.seed = TRUE,
    future.globals = c("fit_full_naive_tmle", "fit_Q_naive", "fit_g_naive",
                        "predict_Q1_Q0", "fluctuate_onestep_c1c2_naive", "variance_standard_naive",
                        "clever_covariate_att", "compute_att_eif",
                        "q_library", "g_library_naive", "V_FOLDS_Q_NAIVE", "G_BOUND_NAIVE", "EPS_BOUND",
                        "fit_g_obj", "fit_Q_obj", "sd_residual_real", "A_is_integer"),
    future.packages = c("SuperLearner")
  )

  as.data.frame(do.call(rbind, results))
}

# ==============================================================================
# Summary table + LaTeX export
# ==============================================================================
summarize_parametric_bootstrap <- function(boot_results_rescale, true_att_scaled) {
  clean_res <- boot_results_rescale[!is.na(boot_results_rescale$att), ]
  n_success <- nrow(clean_res)
  n_total   <- nrow(boot_results_rescale)

  mean_att <- mean(clean_res$att)
  bias     <- mean_att - true_att_scaled
  abs_bias <- abs(bias)

  variance <- mean((clean_res$att - mean_att)^2)
  mse      <- mean((clean_res$att - true_att_scaled)^2)
  decomposition_check <- (bias^2 + variance) - mse

  lower_ci <- clean_res$att - 1.96 * clean_res$se
  upper_ci <- clean_res$att + 1.96 * clean_res$se
  coverage     <- mean(lower_ci <= true_att_scaled & upper_ci >= true_att_scaled)
  avg_ci_width <- mean(upper_ci - lower_ci)

  mean_estimated_se <- mean(clean_res$se, na.rm = TRUE)
  true_empirical_se <- sd(clean_res$att, na.rm = TRUE)
  se_ratio <- mean_estimated_se / true_empirical_se

  data.frame(
    Metric = c("True ATT (years)", "Mean Bootstrap ATT", "Bias", "Absolute Bias",
               "Variance", "MSE", "Decomposition Check (Bias^2 + Var - MSE)",
               "Coverage (95% CI)", "Avg CI Width",
               "Mean Estimated SE", "True Empirical SE", "SE Ratio",
               "Successful Iterations"),
    Value = c(true_att_scaled, mean_att, bias, abs_bias, variance, mse, decomposition_check,
              coverage, avg_ci_width, mean_estimated_se, true_empirical_se, se_ratio,
              paste0(n_success, "/", n_total))
  )
}

generate_latex_table_bootstrap <- function(stats_table, B_total) {
  fmt <- function(x) {
    num <- suppressWarnings(as.numeric(x))
    if (is.na(num)) return(x)
    sprintf("%.5f", num)
  }
  cat("\\begin{table}[htbp]\n\\centering\n")
  cat(sprintf("\\caption{Parametric bootstrap results for the ATT (in years), Naive pipeline, $B = %d$ replicates.}\n", B_total))
  cat("\\label{tab:parametric_bootstrap_naive}\n")
  cat("\\begin{tabular}{lc}\n\\hline\\hline\n")
  cat("Metric & Value \\\\\n\\hline\n")
  for (i in seq_len(nrow(stats_table))) {
    cat(sprintf("%s & %s \\\\\n", stats_table$Metric[i], fmt(stats_table$Value[i])))
  }
  cat("\\hline\\hline\n\\end{tabular}\n\\end{table}\n")
}

# ==============================================================================
# Plot
# ==============================================================================
plot_bootstrap_dist_naive <- function(rescaled_data, truth_scaled, empirical_se, mean_nominal_se) {
  se_annotation_text <- paste0(
    "Empirical SE: ", sprintf("%.5f", empirical_se), "\n",
    "Mean Nominal SE (Standard): ", sprintf("%.5f", mean_nominal_se)
  )

  ggplot(rescaled_data, aes(x = att)) +
    geom_density(fill = "grey95", color = "black", linewidth = 0.6, adjust = 1.2) +
    geom_vline(aes(xintercept = truth_scaled, linetype = "True Target Parameter"), color = "black", linewidth = 0.8) +
    geom_vline(aes(xintercept = mean(att, na.rm = TRUE), linetype = "Mean Bootstrap Estimate"), color = "grey40", linewidth = 0.8) +
    annotate(
      "label",
      x = -Inf, y = Inf,
      label = se_annotation_text,
      hjust = -0.05, vjust = 1.15,
      size = 3.2, fontface = "plain", family = "sans",
      fill = "white", color = "black", label.size = 0.3
    ) +
    scale_linetype_manual(
      name = "Reference Anchors",
      values = c("True Target Parameter" = "solid", "Mean Bootstrap Estimate" = "longdash")
    ) +
    labs(
      x = "Estimated Average Treatment Effect among the Treated (ATT in Years)",
      y = "Relative Frequency (Density)"
    ) +
    theme_bw() +
    theme(
      plot.title = element_blank(),
      legend.position = "bottom",
      panel.grid.minor = element_blank(),
      axis.title = element_text(face = "bold", size = 11)
    )
}

# ==============================================================================
# Execution
# ==============================================================================
# Step 1: fit the one-time reference Q/g models, using q_library_reference/
# g_library_reference (Moderate base + SL.ranger) so this fit can represent
# A x W effect heterogeneity. The Naive per-iteration refit below still uses
# the plain q_library/g_library_naive.
set.seed(123)
fit_Q_real <- fit_Q_reference(Y, W, A)
fit_g_real <- fit_g_reference(A, W)

# Step 2: residual SD from the real data, in-sample.
Q_fitted_observed <- pmin(pmax(as.vector(predict(fit_Q_real, newdata = X_Q, onlySL = TRUE)$pred),
                                EPS_BOUND), 1 - EPS_BOUND)
sd_residual_real <- sd(Y - Q_fitted_observed)
cat("Estimated residual SD (real data, in-sample):", sd_residual_real, "\n")

# Step 3: ground truth -- Monte Carlo integration under the reference (Q, g)
# mechanism.
truth <- get_true_att(W, A, fit_g_real, fit_Q_real, n_large = 1e5)
cat("True ATT (unscaled):", truth, " | True ATT (years):", truth * scale_range, "\n")

# Step 4: smoke test (or run with N_BOOT=10) before the full run.

# boot_smoke <- parametric_bootstrap_naive(W, A, Y, fit_g_real, fit_Q_real,
#                                           sd_residual_real, n_iterations = 10,
#                                           seed_start = 123, n_cores = 4)
# print(boot_smoke)

# Step 5: full run.
n_workers <- max(1, parallelly::availableCores() - 1)
with_progress({
  p <- progressor(steps = N_BOOT)
  boot_results <- parametric_bootstrap_naive(
    W_df = W, A_vec = A, Y_vec = Y,
    fit_g_obj = fit_g_real, fit_Q_obj = fit_Q_real,
    sd_residual_real = sd_residual_real,
    n_iterations = N_BOOT, seed_start = 123, n_cores = n_workers
  )
})

# Step 6: rescale, save.
boot_results_rescale <- boot_results
boot_results_rescale$att <- boot_results$att * scale_range
boot_results_rescale$se  <- boot_results$se  * scale_range
true_att_scaled <- truth * scale_range

save(boot_results_rescale,
     file = file.path(out_dir, "11_parametric_bootstrap_att_naive.Rda"))

# Step 7: summarize + LaTeX.
stats_table <- summarize_parametric_bootstrap(boot_results_rescale, true_att_scaled)
print(stats_table)
generate_latex_table_bootstrap(stats_table, B_total = N_BOOT)

# Step 8: plot.
empirical_se_val <- sd(boot_results_rescale$att, na.rm = TRUE)
mean_nominal_se_val <- mean(boot_results_rescale$se, na.rm = TRUE)

p_boot <- plot_bootstrap_dist_naive(boot_results_rescale, true_att_scaled,
                                     empirical_se_val, mean_nominal_se_val)
print(p_boot)
ggsave(file.path(out_dir, "parametric_bootstrap_density_naive.png"),
       plot = p_boot, width = 8, height = 4.5, dpi = 300)
