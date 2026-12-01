# ==============================================================================
# 10_oracle_coverage.R
# ==============================================================================
# Oracle coverage for every results table, from the replicate-level RData that
# scripts 04, 05 and 07 already saved. Refits nothing.
#
# Oracle coverage judges the
# estimator, not its variance estimate: within each (n, arm) cell,
#   sd_mc           = Monte Carlo SD of ATT_Estimate across replicates
#                     (population convention, denominator B, matching
#                     Empirical_Variance in scripts 04/05/07)
#   Oracle_Coverage = mean(|ATT_Estimate - truth| <= z_.975 * sd_mc)
# Bias is stored per replicate as ATT_Estimate - truth, using each run's own
# truth (0.5675985 for the Aug runs, 0.5684872 for script 07), so no truth is
# needed here.
#
# Also reports coverage with the estimated SE and the SE ratio from the same
# replicates, as a check against the published tables.
#
# Usage:
#   Rscript 10_oracle_coverage.R [search_dir ...]
# Default search dir: sim_output/.
# Writes oracle_coverage_summary.csv to the working directory.
# ==============================================================================

suppressPackageStartupMessages(library(dplyr))

search_dirs <- commandArgs(trailingOnly = TRUE)
if (length(search_dirs) == 0) search_dirs <- "sim_output"
search_dirs <- search_dirs[dir.exists(search_dirs)]

# Replicate-level files: script 04 (recommended_pipelines_*), script 05
# (decomposition_<stage>_*), script 07 (pipelineD_ALL_*, inference_decomp_ALL_*).
FILE_PATTERN <- "^(recommended_pipelines_B|decomposition_(Q|g|Targeting|Inference)_B|pipelineD_ALL_B|inference_decomp_ALL_B).*\\.RData$"
files <- unlist(lapply(search_dirs, list.files, pattern = FILE_PATTERN,
                       recursive = TRUE, full.names = TRUE))
if (length(files) == 0) stop("No replicate-level RData found under: ", paste(search_dirs, collapse = ", "))

z <- qnorm(0.975)

#' The replicate-level data frame in an RData file: the one with ATT_Estimate
#' and Bias columns (raw_by_n, raw_inf or raw_D depending on the script).
load_raw <- function(f) {
  env <- new.env()
  load(f, envir = env)
  for (nm in ls(env)) {
    obj <- get(nm, envir = env)
    if (is.data.frame(obj) && all(c("ATT_Estimate", "Bias", "N_samples") %in% names(obj))) return(obj)
  }
  NULL
}

oracle_one_file <- function(f) {
  raw <- load_raw(f)
  if (is.null(raw)) {
    message("Skipping (no replicate-level data frame): ", f)
    return(NULL)
  }
  arm_col <- intersect(c("Pipeline", "Tier"), names(raw))[1]
  if ("Fit_OK" %in% names(raw)) raw <- raw[raw$Fit_OK, ]
  raw$Arm <- raw[[arm_col]]

  raw |>
    group_by(N_samples, Arm) |>
    summarize(
      B                 = n(),
      Abs_Bias          = abs(mean(Bias)),
      SD_MC             = sqrt(mean((ATT_Estimate - mean(ATT_Estimate))^2)),
      Oracle_Coverage   = mean(abs(Bias) <= z * SD_MC),
      MCSE_Oracle       = sqrt(Oracle_Coverage * (1 - Oracle_Coverage) / B),
      Oracle_CI_Width   = 2 * z * SD_MC,
      Est_SE_Coverage   = if ("Covered" %in% names(raw)) mean(Covered) else NA_real_,
      SE_Ratio          = if ("SE" %in% names(raw)) mean(SE) / sd(ATT_Estimate) else NA_real_,
      .groups = "drop"
    ) |>
    mutate(Source = basename(f), .before = 1)
}

out <- bind_rows(lapply(files, oracle_one_file)) |>
  arrange(Source, N_samples, Arm)

write.csv(out, "oracle_coverage_summary.csv", row.names = FALSE)
print(as.data.frame(mutate(out, across(where(is.numeric), ~ round(.x, 4)))), row.names = FALSE)
cat("\nSaved oracle_coverage_summary.csv (", nrow(out), " rows from ", length(files), " files)\n", sep = "")
