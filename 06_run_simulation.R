# ==============================================================================
# 06_run_simulation.R
# ==============================================================================
# Runs the simulation study behind the paper's main results and appendix:
#
#   pipelines      Pipelines A, B and the non-CV Pipeline C (Naive, Moderate,
#                  Extensive) across n = 100, 250, 500, 1000, B = 1000 per n.
#                  (04_recommended_pipelines_evaluation.R)
#   decomposition  Q, g, targeting and inference stage decompositions,
#                  B = 250 per n. (05_stage_decomposition_evaluation.R)
#
# The CV-TMLE pipeline reported as Pipeline C in the paper, and the rerun of
# the inference decomposition with a CV-TMLE arm, are run separately by
# 07_pipelineD_cvtmle.R.
#
# USAGE (from the repository directory):
#   Rscript 06_run_simulation.R <part> <mode> [design]
#     part   = pipelines | decomposition | all
#     mode   = smoke | full      (smoke: B = 3, n = 100 and 250, B_boot = 50)
#     design = synthetic (default) | plasmode
#   e.g.
#     Rscript 06_run_simulation.R all smoke                 # always run first
#     nohup Rscript 06_run_simulation.R pipelines full plasmode > run_pipelines.out 2>&1 &
#
# design = plasmode sources 00_plasmode_setup.R, made by copying and filling
# in 00_plasmode_setup_template.R (the paper used the CRELES data, which are
# available only through controlled access). design = synthetic sources
# 01_generate_fake_data.R and needs no data.
#
# Number of parallel workers: environment variable SIM_WORKERS (default: all
# available cores minus one). The full runs are long: the Extensive pipeline
# (C-TMLE, HAL, targeted bootstrap) dominates the run time.
#
# OUTPUT: sim_output/<design>/ -- replicate-level .RData, summary .csv and
# figures for each part.
# ==============================================================================

args   <- commandArgs(trailingOnly = TRUE)
PART   <- if (length(args) >= 1) args[1] else "all"
MODE   <- if (length(args) >= 2) args[2] else "smoke"
DESIGN <- if (length(args) >= 3) args[3] else "synthetic"
if (!PART %in% c("pipelines", "decomposition", "all")) stop("part must be one of: pipelines, decomposition, all")
if (!MODE %in% c("smoke", "full"))                    stop("mode must be one of: smoke, full")
if (!DESIGN %in% c("plasmode", "synthetic"))          stop("design must be one of: plasmode, synthetic")

# ==============================================================================
# CONFIGURATION -- settings used for the paper
# ==============================================================================
CONFIG <- list(
  sl_lib_Q        = c("SL.glm", "SL.gam", "SL.bayesglm", "SL.mean"),
  sl_lib_g        = c("SL.glm", "SL.gam", "SL.glmnet", "SL.mean"),
  n_seq           = c(100, 250, 500, 1000),
  B_pipelines     = 1000,  # replicates per n, Pipelines A/B/C table
  B_decomposition = 250,   # replicates per n, each stage decomposition
  V_folds         = 5,     # cross-fit variance folds (Pipeline B)
  B_boot          = 500,   # targeted-bootstrap resamples (Pipeline C, non-CV)
  iter_cap        = 5,     # targeting iteration cap (Pipeline B)
  seed            = 2026L,
  workers         = as.integer(Sys.getenv("SIM_WORKERS",
                                          max(1, parallelly::availableCores() - 1)))
)
if (MODE == "smoke") {
  CONFIG$B_pipelines <- 3; CONFIG$B_decomposition <- 3
  CONFIG$n_seq <- c(100, 250); CONFIG$B_boot <- 50
  CONFIG$workers <- min(CONFIG$workers, 4L)
}

Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1")
options(future.globals.maxSize = 4 * 1024^3)

target_dir <- file.path("sim_output", DESIGN, if (MODE == "smoke") "smoke" else "")
target_dir <- paste0(sub("/+$", "", target_dir), "/")
if (!dir.exists(target_dir)) dir.create(target_dir, recursive = TRUE)
options(sim_target_dir = target_dir)

cat(sprintf("06_run_simulation.R | part = %s | mode = %s | design = %s | started %s\n",
            PART, MODE, DESIGN, format(Sys.time())))
cat("Output directory:", target_dir, "\n\nCONFIG:\n"); str(CONFIG)

# ==============================================================================
# Data setup, then the shared function libraries
# ==============================================================================
if (DESIGN == "plasmode") {
  if (!file.exists("00_plasmode_setup.R")) {
    stop("design = plasmode needs 00_plasmode_setup.R; copy and fill in 00_plasmode_setup_template.R")
  }
  source("00_plasmode_setup.R")
} else {
  source("01_generate_fake_data.R")
}
required <- c("observed_df", "fit_Q", "sd_residual", "a_outcome", "b_outcome",
              "true_ATT_years", "generate_sim_data")
missing_obj <- required[!vapply(required, exists, logical(1))]
if (length(missing_obj) > 0) stop("Data setup did not create: ", paste(missing_obj, collapse = ", "))
cat(sprintf("\nSimulation truth (true_ATT_years): %.7f\n", true_ATT_years))

skip_example_execution <- TRUE
source("02_pipeline_lib.R")
source("03_reference_pipeline.R")
source("04_recommended_pipelines_evaluation.R")
source("05_stage_decomposition_evaluation.R")

print(sessionInfo())

future::plan(future::multisession, workers = CONFIG$workers)

# ==============================================================================
# Part 1: Pipelines A / B / C (Naive / Moderate / Extensive)
# ==============================================================================
if (PART %in% c("pipelines", "all")) {
  cat(sprintf("\n########## PIPELINES (B = %d per n) -- %s ##########\n",
              CONFIG$B_pipelines, format(Sys.time())))
  set.seed(CONFIG$seed)
  pipelines <- evaluate_recommended_pipelines(
    B = CONFIG$B_pipelines, orig_df = observed_df, true_fit_Q = fit_Q, sd_error = sd_residual,
    sl_lib_Q = CONFIG$sl_lib_Q, sl_lib_g = CONFIG$sl_lib_g,
    true_att = true_ATT_years, a_outcome = a_outcome, b_outcome = b_outcome,
    n_seq = CONFIG$n_seq, num_cores = CONFIG$workers, V_folds = CONFIG$V_folds,
    B_boot = CONFIG$B_boot, iter_cap = CONFIG$iter_cap
  )
  print(as.data.frame(pipelines$summary_table))
  generate_latex_table_recommended(pipelines$summary_table, B_sims = CONFIG$B_pipelines)
  generate_recommended_pipeline_plots(pipelines$summary_table, save_plots = TRUE)
}

# ==============================================================================
# Part 2: stage decompositions
# ==============================================================================
if (PART %in% c("decomposition", "all")) {
  cat(sprintf("\n########## STAGE DECOMPOSITIONS (B = %d per n) -- %s ##########\n",
              CONFIG$B_decomposition, format(Sys.time())))
  set.seed(CONFIG$seed + 1L)
  decompositions <- run_all_stage_decompositions(
    B = CONFIG$B_decomposition, orig_df = observed_df, true_fit_Q = fit_Q, sd_error = sd_residual,
    sl_lib_Q = CONFIG$sl_lib_Q, sl_lib_g = CONFIG$sl_lib_g,
    true_att = true_ATT_years, a_outcome = a_outcome, b_outcome = b_outcome,
    n_seq = CONFIG$n_seq, num_cores = CONFIG$workers, V_folds = CONFIG$V_folds,
    B_boot = CONFIG$B_boot, iter_cap = CONFIG$iter_cap
  )
}

future::plan(future::sequential)
cat(sprintf("\nDone %s. Outputs in %s\n", format(Sys.time()), target_dir))
