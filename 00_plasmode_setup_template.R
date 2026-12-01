# ==============================================================================
# 00_plasmode_setup_template.R
# ==============================================================================
# Template for the plasmode simulation design used in the paper. The paper's
# version of this script loads the CRELES data, which are available only
# through controlled access, so that script is not distributed. This template
# keeps every step of the data-generating design and replaces the data loading
# with a placeholder.
#
# To run the plasmode design on your own data:
#   1. Copy this file to 00_plasmode_setup.R (ignored by git).
#   2. Fill in STEP 1 so that `dat` holds one row per unit with a binary
#      treatment column, a continuous outcome column and covariate columns.
#   3. Run the drivers with design = "plasmode", e.g.
#        Rscript 06_run_simulation.R pipelines smoke plasmode
#
# Design (Section 3 of the paper):
#   - Outcome Y is min-max scaled to [0, 1] using its observed range.
#   - fit_Q, a SuperLearner fit of Y on (A, W), is treated as the true outcome
#     regression of the simulation, P_{0,sim}.
#   - Each simulated data set resamples rows (A, W) of the observed data with
#     replacement and draws Y = fit_Q(A, W) + N(0, sd_residual^2), clipped to
#     [0, 1] (generate_sim_data() below).
#   - The simulation truth is the ATT under P_{0,sim}, computed by Monte Carlo
#     integration over a pseudo-population of N_sim resampled units.
# ==============================================================================

library(dplyr)
library(SuperLearner)

# ------------------------------------------------------------------------------
# STEP 1 (fill in): load data
# ------------------------------------------------------------------------------
# dat <- readRDS("path/to/your_data.rds")
treatment_col <- "A_column_name"   # binary 0/1 treatment
outcome_col   <- "Y_column_name"   # continuous outcome, in original units
id_cols       <- c()               # columns to drop (IDs, etc.)
if (!exists("dat")) stop("Fill in STEP 1 of 00_plasmode_setup.R so that `dat` exists.")

# Missing covariate values must be handled before this point; the paper
# imputed the single covariate with missing values by its median.
stopifnot(!anyNA(dat))

# ------------------------------------------------------------------------------
# STEP 2: scale the outcome and build W, A, Y
# ------------------------------------------------------------------------------
a_outcome <- min(dat[[outcome_col]])
b_outcome <- max(dat[[outcome_col]])
Y <- (dat[[outcome_col]] - a_outcome) / (b_outcome - a_outcome)
A <- as.integer(dat[[treatment_col]])
W <- dat |> dplyr::select(-dplyr::all_of(c(treatment_col, outcome_col, id_cols)))
X_Q <- cbind(A = A, W)

# ------------------------------------------------------------------------------
# STEP 3: data-generating outcome regression (fit_Q) and residual SD
# ------------------------------------------------------------------------------
sl_lib_Q <- c("SL.speedglm", "SL.bayesglm", "SL.glm", "SL.gam", "SL.mean")

set.seed(2026)
fit_Q <- SuperLearner(
  Y = Y, X = X_Q, SL.library = sl_lib_Q,
  family = quasibinomial(), cvControl = list(V = 10)
)
sd_residual <- sd(Y - predict(fit_Q, newdata = X_Q)$pred)

# ------------------------------------------------------------------------------
# STEP 4: simulation truth by Monte Carlo over a pseudo-population
# ------------------------------------------------------------------------------
N_sim <- 1e6
boot_indices <- sample(seq_len(nrow(X_Q)), size = N_sim, replace = TRUE)
sim_W      <- W[boot_indices, ]
sim_A_boot <- A[boot_indices]
mu_1 <- predict(fit_Q, newdata = data.frame(A = 1, sim_W))$pred
mu_0 <- predict(fit_Q, newdata = data.frame(A = 0, sim_W))$pred
sim_errors <- rnorm(N_sim, mean = 0, sd = sd_residual)
Y_1_sim <- pmax(0, pmin(1, mu_1 + sim_errors))
Y_0_sim <- pmax(0, pmin(1, mu_0 + sim_errors))

true_ATT_years <- mean((Y_1_sim - Y_0_sim)[sim_A_boot == 1]) * (b_outcome - a_outcome)
cat(sprintf("Simulation truth (ATT, original units): %.7f\n", true_ATT_years))

# ------------------------------------------------------------------------------
# STEP 5: simulated-data generator and shared objects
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

N_samples   <- 1000
observed_df <- data.frame(Y = Y, X_Q)
