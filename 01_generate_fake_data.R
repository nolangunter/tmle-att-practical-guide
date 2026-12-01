# ==============================================================================
# 01_generate_fake_data.R
# ==============================================================================
# Fully synthetic data setup. Lets anyone run the whole simulation pipeline
# without access to the CRELES data. Covariates are named W1, W2, ... and are
# not tied to any particular domain.
#
# Creates the objects every downstream script expects: W, A, Y, X_Q,
# a_outcome, b_outcome, sl_lib_Q, fit_Q, sd_residual, observed_df,
# true_ATT_years, N_samples and generate_sim_data(). The plasmode design used
# in the paper creates the same objects from the CRELES data instead (see
# 00_plasmode_setup_template.R); downstream scripts do not depend on which
# setup produced them.
#
# To use your own data, copy 00_plasmode_setup_template.R and fill in the
# data-loading step, or write any script that creates these objects:
# W = data.frame of covariates, A = 0/1 treatment vector, Y = outcome scaled
# to [0, 1], a_outcome/b_outcome = the outcome's bounds in original units,
# sl_lib_Q = SuperLearner library, fit_Q = SuperLearner fit of Y on
# cbind(A, W), sd_residual = SD of its residuals, observed_df =
# data.frame(Y = Y, A = A, W), true_ATT_years = simulation truth in original
# units, and generate_sim_data().
# ==============================================================================

library(tidyverse)
library(SuperLearner)
library(MASS)   # for mvrnorm

set.seed(2026)

# ------------------------------------------------------------------------------
# --- CONFIGURATION -------------------------------------------------------------
# ------------------------------------------------------------------------------
n_fake        <- 1081    # sample size
p_cluster     <- 5       # number of correlated continuous covariates (W1..W_p_cluster)
p_independent <- 5       # number of independent/weakly-correlated continuous covariates
p_binary      <- 2       # number of binary covariates
rho_cluster   <- 0.85    # pairwise correlation within the correlated cluster
prev_treated  <- 0.20    # target P(A = 1)
outcome_range <- c(0, 100)   # outcome bounds, arbitrary units
true_att_target_years <- 2   # constant additive treatment effect, so the true ATT
                             # equals this value

# ------------------------------------------------------------------------------
# --- Correlated continuous cluster (W1..W_p_cluster) --------------------------
# Several continuous measurements that are highly correlated with each other
# and with the outcome (analogous to a panel of epigenetic clocks), so the
# synthetic design has the same multicollinearity as the plasmode design.
# ------------------------------------------------------------------------------
cluster_cor <- matrix(rho_cluster, p_cluster, p_cluster)
diag(cluster_cor) <- 1
cluster_mat <- MASS::mvrnorm(n = n_fake, mu = rep(0, p_cluster), Sigma = cluster_cor)
colnames(cluster_mat) <- paste0("W", seq_len(p_cluster))

# ------------------------------------------------------------------------------
# --- Independent/weakly-correlated continuous covariates ----------------------
# ------------------------------------------------------------------------------
indep_mat <- matrix(rnorm(n_fake * p_independent), nrow = n_fake)
colnames(indep_mat) <- paste0("W", p_cluster + seq_len(p_independent))

# ------------------------------------------------------------------------------
# --- Binary covariates ---------------------------------------------------------
# ------------------------------------------------------------------------------
binary_mat <- sapply(seq_len(p_binary), function(i) rbinom(n_fake, 1, 0.5))
colnames(binary_mat) <- paste0("W", p_cluster + p_independent + seq_len(p_binary))

W <- as.data.frame(cbind(cluster_mat, indep_mat, binary_mat))

# ------------------------------------------------------------------------------
# --- Treatment: weak dependence on the cluster composite + one independent
# covariate, calibrated to prev_treated ----------------------------------------
# ------------------------------------------------------------------------------
composite <- rowMeans(cluster_mat)
linpred_A <- qlogis(prev_treated) + 0.20 * scale(composite)[, 1] + 0.15 * scale(indep_mat[, 1])[, 1]
A <- rbinom(n_fake, 1, plogis(linpred_A))

# ------------------------------------------------------------------------------
# --- Outcome: driven mainly by the correlated cluster (like clocks -> age),
# plus a homogeneous additive treatment effect of true_att_target_years -----
# ------------------------------------------------------------------------------
Y_raw <- mean(outcome_range) +
  (diff(outcome_range) / 4) * (0.85 * scale(composite)[, 1] + sqrt(1 - 0.85^2) * rnorm(n_fake)) +
  true_att_target_years * A
Y_raw <- pmax(outcome_range[1], pmin(outcome_range[2], Y_raw))

# ------------------------------------------------------------------------------
# --- Outcome scaling and X_Q, as in 00_plasmode_setup_template.R ---------------
# ------------------------------------------------------------------------------
a_outcome <- min(Y_raw)
b_outcome <- max(Y_raw)
Y <- (Y_raw - a_outcome) / (b_outcome - a_outcome)
X_Q <- cbind(A = A, W)

# ------------------------------------------------------------------------------
# --- Fit fit_Q, as in the plasmode setup ----------------------------------------
# ------------------------------------------------------------------------------
sl_lib_Q <- c("SL.speedglm", "SL.bayesglm", "SL.glm", "SL.gam", "SL.mean")

set.seed(2026)
fit_Q <- SuperLearner(
  Y = Y, X = X_Q, SL.library = sl_lib_Q,
  family = quasibinomial(), cvControl = list(V = 10)
)

sl_predictions_orig <- predict(fit_Q, newdata = X_Q)$pred
empirical_residuals <- Y - sl_predictions_orig
sd_residual <- sd(empirical_residuals)

N_sim <- 1e6
boot_indices <- sample(seq_len(nrow(X_Q)), size = N_sim, replace = TRUE)
sim_W      <- W[boot_indices, ]
sim_A_boot <- A[boot_indices]
sim_X_Q1 <- data.frame(A = 1, sim_W)
sim_X_Q0 <- data.frame(A = 0, sim_W)
mu_1_sl <- predict(fit_Q, newdata = sim_X_Q1)$pred
mu_0_sl <- predict(fit_Q, newdata = sim_X_Q0)$pred
sim_errors <- rnorm(N_sim, mean = 0, sd = sd_residual)
Y_1_sim <- pmax(0, pmin(1, mu_1_sl + sim_errors))
Y_0_sim <- pmax(0, pmin(1, mu_0_sl + sim_errors))

true_ATT_sl <- mean((Y_1_sim - Y_0_sim)[sim_A_boot == 1])
scale_range <- b_outcome - a_outcome

# For comparison only: the ATT implied by fit_Q, which is how the truth is
# defined in the plasmode design. Not used below.
true_ATT_years_roundtrip <- true_ATT_sl * scale_range

# Here the data-generating process is known and the effect has no A x W
# interaction, so the true ATT is true_att_target_years. The fit_Q-implied
# value above can differ because of SuperLearner shrinkage.
true_ATT_years <- true_att_target_years

cat("\n=================================================\n")
cat("   GENERIC FAKE-DATA SIMULATION TRUTH             \n")
cat("=================================================\n")
cat("N:", n_fake, " | Prevalence treated:", round(mean(A), 3), "\n")
cat("Covariates: ", p_cluster, "correlated continuous (W1-W", p_cluster, "),",
    p_independent, "independent continuous, ", p_binary, "binary\n")
cat("True ATT:", true_ATT_years, "\n")
cat("ATT implied by fit_Q (for comparison):", true_ATT_years_roundtrip, "\n")
cat("=================================================\n")

# ------------------------------------------------------------------------------
# --- generate_sim_data() and shared objects --------------------------------------

# ------------------------------------------------------------------------------
generate_sim_data <- function(orig_data, N_samples, fit_Q, sd_error) {
  sim_indices <- sample(seq_len(nrow(orig_data)), size = N_samples, replace = TRUE)
  sim_data    <- orig_data[sim_indices, ]
  X_matrix <- sim_data |> dplyr::select(-Y)
  mu_sim <- predict(fit_Q, newdata = X_matrix)$pred
  sim_errors <- rnorm(N_samples, mean = 0, sd = sd_error)
  Y_sim <- pmax(0, pmin(1, mu_sim + sim_errors))
  data.frame(Y = Y_sim, X_matrix)
}

N_samples <- 100
observed_df <- data.frame(Y = Y, X_Q)

cat("\nGeneric fake dataset ready. Objects in scope: W, A, Y, X_Q, a_outcome, b_outcome,",
    "sl_lib_Q, fit_Q, sd_residual, observed_df, true_ATT_years, N_samples,",
    "generate_sim_data().\n")
