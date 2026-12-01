# ==============================================================================
# 02_pipeline_lib.R
# ==============================================================================
# Shared fitting functions for each pipeline stage: outcome regression (Q),
# propensity score estimation and truncation (g), targeting, and inference /
# variance estimation. 03_reference_pipeline.R combines these into a full
# TMLE pipeline; every evaluation script calls the same implementation of
# each arm.
#
# Source after a data setup script (01_generate_fake_data.R or
# 00_plasmode_setup.R). Requires SuperLearner, hal9001 and glmnet.
# ==============================================================================

# ==============================================================================
# SHARED UTILITIES
# ==============================================================================

# Data-adaptive truncation lower bound (Gruber, Phillips, Lee, van der Laan
# 2022): 5 / (sqrt(n) * log(n / 5)).
data_adaptive_bound <- function(n) {
  5 / (sqrt(n) * log(n / 5))
}

# ATT clever covariate: H*_n(A,W) = I(A=1) - I(A=0)*g(1|W)/(1-g(1|W))
clever_covariate_att <- function(A_vec, g1w) {
  ifelse(A_vec == 1, 1, -g1w / (1 - g1w))
}

# ==============================================================================
# STAGE 1: Q-MODEL FITTING (arm = list(folds, use_hal))
# ==============================================================================

# HAL wrapper for SuperLearner. hal9001::fit_hal() does not accept the
# quasibinomial family that SuperLearner passes through, and SuperLearner
# would silently give HAL zero weight after the error, so the fit uses
# family = gaussian() on the [0, 1]-scaled outcome. fit_hal() clips
# predictions to the observed range of Y by default.
#
# The number of knots grows with the size of the training fold, with a cap
# to limit computation at larger n.
SL.hal_optimized <- function(Y, X, newX, family, ...) {
  n_train <- nrow(X)
  knots_main <- min(30, max(10, round(n_train / 8)))
  knots_int  <- min(15, max(5,  round(n_train / 16)))
  internal_folds <- if (n_train < 150) 3 else if (n_train < 400) 5 else 10
  hal9001::SL.hal9001(Y, X, newX, family = stats::gaussian(),
                      max_degree = 2,
                      smoothness_orders = 0,   # piecewise-constant basis; matches a step/kink truth
                      num_knots = c(knots_main, knots_int),
                      fit_control = list(nfolds = internal_folds, use_min = TRUE),
                      ...)
}

# Random forest with larger terminal nodes (min.node.size = 50, 300 trees,
# mtry = p/3). Used as the flexible, overfitting-prone learner in the
# inference-stage libraries (INF_SL_LIB_Q/G in 03_reference_pipeline.R).
# With ranger's default min.node.size = 1, propensity predictions were poorly
# calibrated near 0 and 1, which biased the ATT through the g/(1-g) term of
# the clever covariate, and the bias grew with n as ranger's ensemble weight
# increased. min.node.size = 50 still overfits at small n but removes most of
# that bias.
SL.ranger_reg <- function(Y, X, newX, family, obsWeights, ...) {
  SL.ranger(Y, X, newX, family, obsWeights,
            min.node.size = 50, num.trees = 300, mtry = max(1, floor(ncol(X) / 3)), ...)
}

#' Fit the Q-model SuperLearner for one Q-arm spec.
#'
#' @param Y Outcome vector (Y = 1's contribution scaled to [0,1]).
#' @param X Covariate matrix/data.frame including treatment column A.
#' @param sl_lib_Q Base character vector of SuperLearner algorithms (no HAL).
#' @param folds Number of outer SuperLearner CV folds (5/10/20).
#' @param use_hal Whether to add SL.hal_optimized to the library.
#' @return A fitted SuperLearner object.
fit_Q_superlearner <- function(Y, X, sl_lib_Q, folds, use_hal) {
  # SuperLearner looks up learners by name, which `future` cannot detect, so
  # reference the wrappers here to export them to parallel workers.
  if (use_hal) force(SL.hal_optimized)
  force(SL.ranger_reg)
  chosen_library <- if (use_hal) c(sl_lib_Q, "SL.hal_optimized") else sl_lib_Q
  SuperLearner(
    Y = Y, X = X, SL.library = chosen_library,
    family = quasibinomial(), cvControl = list(V = folds)
  )
}

# ==============================================================================
# STAGE 2: g-MODEL / TRUNCATION (arm = "None" / "Arbitrary" / "DataAdaptive" / "CTMLE")
# ==============================================================================

# Simplified greedy covariate-selection C-TMLE for the ATT (van der Laan &
# Gruber 2009), written for this study; the CRAN `ctmle` package targets the
# ATE.
#
# To make the selection less sensitive to noise at small n: (1) the CV risk
# of each candidate set is averaged over `n_repeats` fold splits, and (2) a
# variable is added only if it lowers that risk by more than
# `min_rel_improvement` (relative).
custom_ctmle_att <- function(Y, A, W, Q0_pred, folds = 5, n_repeats = 3, min_rel_improvement = 0.0008) {
  cand_vars <- colnames(W)
  assoc <- sapply(cand_vars, function(v) {
    fit <- tryCatch(glm(A ~ W[[v]], family = binomial()), error = function(e) NULL)
    if (is.null(fit) || nrow(summary(fit)$coefficients) < 2) return(0)
    abs(summary(fit)$coefficients[2, 3])
  })
  ordered_vars <- cand_vars[order(-assoc)]

  cv_id_list <- replicate(n_repeats, sample(rep(seq_len(folds), length.out = length(Y))), simplify = FALSE)

  cv_risk_for_varset <- function(varset) {
    g_form <- if (length(varset) == 0) A ~ 1 else reformulate(varset, response = "A")
    repeat_risks <- sapply(cv_id_list, function(cv_id) {
      risks <- sapply(seq_len(folds), function(k) {
        tr <- cv_id != k; te <- cv_id == k
        dat_tr <- data.frame(A = A, W)[tr, , drop = FALSE]
        dat_te <- data.frame(A = A, W)[te, , drop = FALSE]
        g_fit <- tryCatch(glm(g_form, data = dat_tr, family = binomial()), error = function(e) NULL)
        if (is.null(g_fit)) return(NA)
        g1w_te <- pmin(pmax(predict(g_fit, newdata = dat_te, type = "response"), 1e-3), 1 - 1e-3)
        H_te <- clever_covariate_att(A[te], g1w_te)
        Q0_te <- pmin(pmax(Q0_pred[te], 1e-3), 1 - 1e-3)
        eps_fit <- tryCatch(
          glm(Y[te] ~ -1 + offset(qlogis(Q0_te)) + H_te, family = quasibinomial()),
          error = function(e) NULL
        )
        if (is.null(eps_fit)) return(NA)
        Qstar_te <- plogis(qlogis(Q0_te) + coef(eps_fit)[1] * H_te)
        -mean(Y[te] * log(Qstar_te) + (1 - Y[te]) * log(1 - Qstar_te), na.rm = TRUE)
      })
      mean(risks, na.rm = TRUE)
    })
    mean(repeat_risks, na.rm = TRUE)
  }

  selected <- character(0)
  best_risk <- cv_risk_for_varset(selected)
  for (v in ordered_vars) {
    candidate_risk <- cv_risk_for_varset(c(selected, v))
    if (!is.na(candidate_risk) &&
        (best_risk - candidate_risk) > min_rel_improvement * abs(best_risk)) {
      selected <- c(selected, v)
      best_risk <- candidate_risk
    }
  }

  final_form <- if (length(selected) == 0) A ~ 1 else reformulate(selected, response = "A")
  final_fit <- glm(final_form, data = data.frame(A = A, W), family = binomial())
  list(g1w = pmin(pmax(predict(final_fit, type = "response"), 1e-3), 1 - 1e-3),
       selected_vars = selected)
}

#' Bound/select a raw propensity estimate per a named g-arm.
#'
#' @param g1w_raw Raw (unbounded) SuperLearner propensity predictions.
#' @param method One of "None", "Arbitrary", "DataAdaptive", "CTMLE".
#' @param n Sample size (for the data-adaptive bound).
#' @param Y,A,W_df,Q0_pred Only required when method == "CTMLE".
#' @return list(g1w = bounded propensity vector, selected_vars = NA or character()).
bound_g_arm <- function(g1w_raw, method, n, Y = NULL, A = NULL, W_df = NULL, Q0_pred = NULL) {
  if (method == "None") {
    return(list(g1w = pmin(pmax(g1w_raw, 1e-6), 1 - 1e-6), selected_vars = NA))
  }
  if (method == "Arbitrary") {
    return(list(g1w = pmin(pmax(g1w_raw, 0.05), 0.95), selected_vars = NA))
  }
  if (method == "DataAdaptive") {
    lb <- data_adaptive_bound(n)
    return(list(g1w = pmin(pmax(g1w_raw, lb), 1 - lb), selected_vars = NA))
  }
  if (method == "CTMLE") {
    out <- tryCatch(
      custom_ctmle_att(Y, A, W_df, Q0_pred),
      error = function(e) list(g1w = pmin(pmax(g1w_raw, 1e-6), 1 - 1e-6), selected_vars = NA)
    )
    return(list(g1w = pmin(pmax(out$g1w, 1e-6), 1 - 1e-6), selected_vars = out$selected_vars))
  }
  stop("Unknown g-arm method: ", method)
}

# ==============================================================================
# STAGE 3: TARGETING / FLUCTUATION (arm = "OneStep_C1" / "OneStep_C1C2" / "Iterative")
# ==============================================================================

# Unified ATT EIF, reused across all targeting arms and the inference stage.
compute_att_eif <- function(A_vec, Y_vec, Q1, Q0, g1, att_est, p_A1) {
  QA <- ifelse(A_vec == 1, Q1, Q0)
  D_Y  <- ((A_vec / p_A1) - (((1 - A_vec) * g1) / (p_A1 * (1 - g1)))) * (Y_vec - QA)
  D_AW <- (A_vec / p_A1) * (Q1 - Q0 - att_est)
  D_Y + D_AW
}

#' One-Step TMLE targeting, fluctuating Q via C1 only (propensity frozen).
fluctuate_onestep_c1 <- function(Y_vec, A_vec, Q1_init, Q0_init, g1_bounded) {
  QA_init <- ifelse(A_vec == 1, Q1_init, Q0_init)
  C1 <- clever_covariate_att(A_vec, g1_bounded)
  fit_eps <- tryCatch(
    glm(Y_vec ~ -1 + offset(qlogis(QA_init)) + C1, family = quasibinomial()),
    error = function(e) NULL
  )
  eps1 <- if (is.null(fit_eps) || is.na(coef(fit_eps)[1])) 0 else coef(fit_eps)[1]
  Q1 <- plogis(qlogis(Q1_init) + eps1 * 1)
  Q0 <- plogis(qlogis(Q0_init) + eps1 * (-g1_bounded / (1 - g1_bounded)))
  list(Q1 = Q1, Q0 = Q0, eps1 = eps1)
}

#' One-Step TMLE, fluctuating Q via C1(g) AND C2(Q,g) jointly (propensity
#' frozen): one two-parameter logistic regression solving both score
#' equations.

fluctuate_onestep_c1c2 <- function(Y_vec, A_vec, Q1_init, Q0_init, g1_bounded) {
  QA_init <- ifelse(A_vec == 1, Q1_init, Q0_init)
  C1 <- clever_covariate_att(A_vec, g1_bounded)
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
  list(Q1 = Q1, Q0 = Q0, eps1 = eps1, eps2 = eps2)
}

#' Iterative Bivariate TMLE (Ch.8 of van der Laan & Rose) -- alternating
#' C1/C2 fluctuation of Q and g until the empirical EIF mean is near zero.
fluctuate_iterative <- function(Y_vec, A_vec, Q1_init, Q0_init, g1_init,
                                 adaptive_lower, p_A1, tol = 1e-5, max_iter = 100) {
  Q1_iter <- Q1_init
  Q0_iter <- Q0_init
  g1_iter <- g1_init

  iter_idx <- 0
  converged <- FALSE

  while (!converged && iter_idx < max_iter) {
    iter_idx <- iter_idx + 1
    QA_iter <- ifelse(A_vec == 1, Q1_iter, Q0_iter)

    C1_iter <- clever_covariate_att(A_vec, g1_iter)
    fit_eps1 <- tryCatch(
      glm(Y_vec ~ -1 + offset(qlogis(QA_iter)) + C1_iter, family = quasibinomial()),
      error = function(e) NULL
    )
    eps_1 <- if (is.null(fit_eps1) || is.na(coef(fit_eps1)[1])) 0 else coef(fit_eps1)[1]

    Q1_iter <- plogis(qlogis(Q1_iter) + eps_1 * 1)
    Q0_iter <- plogis(qlogis(Q0_iter) + eps_1 * (-g1_iter / (1 - g1_iter)))

    att_step_est <- mean(Q1_iter[A_vec == 1] - Q0_iter[A_vec == 1])
    C2_iter <- Q1_iter - Q0_iter - att_step_est

    fit_eps2 <- tryCatch(
      glm(A_vec ~ -1 + offset(qlogis(g1_iter)) + C2_iter, family = binomial()),
      error = function(e) NULL
    )
    eps_2 <- if (is.null(fit_eps2) || is.na(coef(fit_eps2)[1])) 0 else coef(fit_eps2)[1]

    g1_iter <- plogis(qlogis(g1_iter) + eps_2 * C2_iter)
    g1_iter <- pmax(adaptive_lower, pmin(1 - adaptive_lower, g1_iter))

    current_eif <- compute_att_eif(A_vec, Y_vec, Q1_iter, Q0_iter, g1_iter, att_step_est, p_A1)
    if (abs(mean(current_eif)) < tol) converged <- TRUE
  }

  list(Q1 = Q1_iter, Q0 = Q0_iter, g1 = g1_iter, steps = iter_idx, converged = converged)
}

# ==============================================================================
# STAGE 4: INFERENCE / VARIANCE (arm = "Standard" / "SecondMoment" / "CrossFit")
# ==============================================================================

# Shared logistic one-step fluctuation used both for the full-sample fit and
# each cross-fitting fold.
fit_onestep_targeting <- function(Y_vec, A_vec, Q1_init, Q0_init, g1_bounded) {
  out <- fluctuate_onestep_c1(Y_vec, A_vec, Q1_init, Q0_init, g1_bounded)
  list(Q1 = out$Q1, Q0 = out$Q0)
}

variance_standard <- function(eif_full, n_sample) {
  eif_mean <- mean(eif_full)
  var_plugin <- mean((eif_full - eif_mean)^2)
  list(var = var_plugin, se = sqrt(var_plugin / n_sample), eif_mean = eif_mean)
}

variance_second_moment <- function(eif_full, n_sample) {
  var_sm <- mean(eif_full^2)
  list(var = var_sm, se = sqrt(var_sm / n_sample), eif_mean = mean(eif_full))
}

#' Cross-fit (CV-TMLE) plug-in variance: V-fold cross-fit Q/g, target on the
#' held-out fold, and evaluate the EIF solely on out-of-fold predictions.
crossfit_variance <- function(Y_vec, A_vec, W_df, sl_lib_Q, sl_lib_g,
                               V_folds, adaptive_lower, eps_bound = 1e-4, scale_range = 1) {
  force(SL.ranger_reg)   # export to parallel workers; see fit_Q_superlearner()
  n_sample <- length(A_vec)
  folds <- sample(rep(seq_len(V_folds), length.out = n_sample))

  cv_g1_bounded <- rep(NA_real_, n_sample)
  cv_Q1_init    <- rep(NA_real_, n_sample)
  cv_Q0_init    <- rep(NA_real_, n_sample)

  for (v in seq_len(V_folds)) {
    train_idx <- which(folds != v)
    val_idx   <- which(folds == v)

    # stratifyCV = TRUE needs at least V units in each treatment group, so the
    # internal fold count is capped at the smaller group's size (and at 10).
    n_min_class <- min(table(A_vec[train_idx]))
    internal_V <- max(2, min(10, n_min_class))
    fit_g_cv <- SuperLearner(Y = A_vec[train_idx], X = W_df[train_idx, , drop = FALSE],
                              SL.library = sl_lib_g, family = binomial(),
                              cvControl = list(V = internal_V, stratifyCV = TRUE))
    fit_Q_cv <- SuperLearner(Y = Y_vec[train_idx],
                              X = cbind(A = A_vec[train_idx], W_df[train_idx, , drop = FALSE]),
                              SL.library = sl_lib_Q, family = quasibinomial())

    g1_cv_raw <- as.numeric(predict(fit_g_cv, newdata = W_df[val_idx, , drop = FALSE])$pred)
    cv_g1_bounded[val_idx] <- pmax(adaptive_lower, pmin(1 - adaptive_lower, g1_cv_raw))

    cv_Q1_init[val_idx] <- pmin(pmax(predict(fit_Q_cv, newdata = cbind(A = 1, W_df[val_idx, , drop = FALSE]))$pred, eps_bound), 1 - eps_bound)
    cv_Q0_init[val_idx] <- pmin(pmax(predict(fit_Q_cv, newdata = cbind(A = 0, W_df[val_idx, , drop = FALSE]))$pred, eps_bound), 1 - eps_bound)
  }

  cv_onestep <- fit_onestep_targeting(Y_vec, A_vec, cv_Q1_init, cv_Q0_init, cv_g1_bounded)
  Q1_cv_star <- cv_onestep$Q1; Q0_cv_star <- cv_onestep$Q0
  p_A1 <- mean(A_vec)
  att_cv_raw <- mean(Q1_cv_star[A_vec == 1] - Q0_cv_star[A_vec == 1])

  eif_cf <- compute_att_eif(A_vec, Y_vec, Q1_cv_star, Q0_cv_star, cv_g1_bounded, att_cv_raw, p_A1) * scale_range

  var_cf <- mean((eif_cf - mean(eif_cf))^2)
  list(var = var_cf, se = sqrt(var_cf / n_sample), eif_mean = mean(eif_cf), att_cv = att_cv_raw)
}

#' Targeted bootstrap variance (Coyle & van der Laan, 2018, "Targeted
#' Bootstrap", in Targeted Learning in Data Science, Ch.28).
#'
#' The initial Q and g predictions are held fixed at their fit on the observed
#' sample; each bootstrap resample of (Y, A, Q1_init, Q0_init, g1_bounded)
#' reruns only the one-step targeting. No SuperLearner fits are repeated.
#'
#' @param Q1_init,Q0_init,g1_bounded Initial Q and g predictions from the
#'   observed sample, as passed to the targeting step.
#' @param B_boot Number of bootstrap resamples.
#' @return list(var, se, eif_mean = NA, boot_atts = bootstrap ATT estimates,
#'   ci_lower_pct/ci_upper_pct = 2.5th/97.5th percentiles of boot_atts).

targeted_bootstrap_variance <- function(Y_vec, A_vec, Q1_init, Q0_init, g1_bounded,
                                         B_boot = 500, scale_range = 1) {
  n_sample  <- length(A_vec)
  boot_atts <- rep(NA_real_, B_boot)

  for (b in seq_len(B_boot)) {
    idx <- sample(seq_len(n_sample), size = n_sample, replace = TRUE)

    boot_atts[b] <- tryCatch({
      onestep_b <- fit_onestep_targeting(
        Y_vec[idx], A_vec[idx], Q1_init[idx], Q0_init[idx], g1_bounded[idx]
      )
      mean((onestep_b$Q1 - onestep_b$Q0)[A_vec[idx] == 1]) * scale_range
    }, error = function(e) NA_real_)
  }

  boot_ok  <- boot_atts[!is.na(boot_atts)]
  var_boot <- if (length(boot_ok) >= 2) var(boot_ok) else NA_real_
  ci_pct   <- if (length(boot_ok) >= 2) quantile(boot_ok, c(0.025, 0.975), na.rm = TRUE) else c(NA_real_, NA_real_)
  list(var = var_boot, se = sqrt(var_boot), eif_mean = NA_real_, boot_atts = boot_ok,
       ci_lower_pct = unname(ci_pct[1]), ci_upper_pct = unname(ci_pct[2]))
}
