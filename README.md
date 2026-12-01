# Practical considerations for specifying a TMLE: simulation code

R code for the simulation study in

> Gunter N, van der Laan M, Hubbard A. Practical considerations for specifying a TMLE. Unpublished.

The paper is a step-by-step guide to the decisions made when specifying a targeted maximum likelihood estimator (TMLE), using the average treatment effect among the treated (ATT) as the running example. This repository contains the code that compares three complete TMLE pipelines and decomposes their differences stage by stage (outcome regression, propensity score, targeting, inference) in a plasmode simulation.

## Data

The paper's simulation is built on DNA methylation data from the Costa Rican Longevity and Healthy Aging Study (CRELES). These data are available only through controlled access, so they are not included here, and neither is the script that loads them. Public-use CRELES survey data are on the [Harvard Dataverse](https://doi.org/10.7910/DVN/7AUOAO); requests for the restricted DNA methylation data can be made through [CRELES](http://www.creles.berkeley.edu/).

The code therefore supports two designs:

| Design | Setup script | Needs data? |
|---|---|---|
| `synthetic` | `01_generate_fake_data.R` | No. Generates a fully synthetic data set with a known ATT. Runs everything end to end. |
| `plasmode` | `00_plasmode_setup.R`, made from `00_plasmode_setup_template.R` | Yes. The template contains every step of the paper's plasmode design, with the data loading left for you to fill in. |

## Requirements

R (developed with R 4.4.2) and the packages

```r
install.packages(c("SuperLearner", "hal9001", "glmnet", "gam", "arm", "speedglm",
                   "ranger", "future", "future.apply", "parallelly", "progressr",
                   "dplyr", "tidyr", "purrr", "tibble", "stringr", "tidyverse",
                   "ggplot2", "patchwork", "ggrepel", "ragg", "MASS"))
```

Run all scripts from the repository directory; they source each other by relative path. Scripts are numbered in run order: 00–01 set up data, 02–05 define the estimators and evaluations, 06–07 run the simulations, and 08–11 produce figures, oracle coverage and the bootstrap diagnostic.

## Quick start

Smoke test on synthetic data (a few minutes):

```bash
Rscript 06_run_simulation.R all smoke synthetic
Rscript 07_pipelineD_cvtmle.R both smoke synthetic
```

Rebuild the paper's main results figure and inference-appendix figures from the summary results in `results/` (seconds, no simulation):

```bash
Rscript 09_pipelineC_cvtmle_figures.R results/
```

## Reproducing the paper

The full runs are long (days on a multi-core server). The number of parallel workers is set with the environment variable `SIM_WORKERS`.

| Step | Command | Paper |
|---|---|---|
| 1 | `Rscript 06_run_simulation.R pipelines full plasmode` | Pipelines A and B, B = 1000 per n |
| 2 | `Rscript 06_run_simulation.R decomposition full plasmode` | Q, g and targeting decompositions, B = 250 per n |
| 3 | `Rscript 07_pipelineD_cvtmle.R D full plasmode` | Pipeline C (CV-TMLE), B = 1000 per n |
| 4 | `Rscript 07_pipelineD_cvtmle.R inference full plasmode` | Inference decomposition with the CV-TMLE arm, B = 250 per n |
| 5 | `Rscript 08_relabeled_2x2_panels.R sim_output/plasmode/` | Decomposition figures |
| 6 | `Rscript 09_pipelineC_cvtmle_figures.R <dir with summary CSVs>` | Main results figure, inference figures, table rows |
| 7 | `Rscript 10_oracle_coverage.R sim_output/` | Oracle coverage columns |
| 8 | `Rscript 11_parametric_bootstrap_att_naive.R plasmode` | Parametric bootstrap diagnostic |

Replace `plasmode` with `synthetic` to run the same study without data. Simulation results depend on the data, so the synthetic design will not reproduce the paper's numbers.

## Pipeline names

The code predates the paper's naming. The mapping is:

| Paper | Code | Specification |
|---|---|---|
| Pipeline A | `Naive` | 5-fold SuperLearner, no propensity truncation, one-step targeting, standard plug-in variance |
| Pipeline B | `Moderate` | 10-fold SuperLearner, data-adaptive truncation, capped iterative targeting, cross-fit variance |
| Pipeline C | `D` in `07_pipelineD_cvtmle.R` | CV-TMLE built on the `Extensive` pipeline: 20-fold SuperLearner with HAL, C-TMLE for g, targeting iterated to convergence |
| — | `Extensive` | The same learners without CV-TMLE, with targeted-bootstrap inference (run in step 1 and as `C_paired` in step 3) |

Decomposition arms are labelled Q-A/B/C, g-A/B/C, T-A/B/C and V-A/B/C as in the paper's appendix.

## Files

| File | Purpose |
|---|---|
| `00_plasmode_setup_template.R` | Plasmode design (outcome scaling, data-generating SuperLearner fit, Monte Carlo truth, `generate_sim_data()`), with a placeholder for loading data |
| `01_generate_fake_data.R` | Fully synthetic data setup with the same objects |
| `02_pipeline_lib.R` | Fitting functions for each stage: Q, g and truncation, targeting, variance estimation |
| `03_reference_pipeline.R` | `run_full_tmle_pipeline()` and the named arm specifications for every stage |
| `04_recommended_pipelines_evaluation.R` | Pipelines A/B/C across sample sizes |
| `05_stage_decomposition_evaluation.R` | Stage-by-stage decompositions |
| `06_run_simulation.R` | Driver for scripts 04 and 05 with the paper's settings |
| `07_pipelineD_cvtmle.R` | CV-TMLE pipeline and the inference decomposition with a CV-TMLE arm |
| `08_relabeled_2x2_panels.R` | Results panels from saved replicate-level output |
| `09_pipelineC_cvtmle_figures.R` | Paper figures and table rows from summary CSVs |
| `10_oracle_coverage.R` | Oracle coverage from saved replicate-level output |
| `11_parametric_bootstrap_att_naive.R` | Parametric bootstrap diagnostic (appendix) |
| `results/` | Summary tables behind the paper's main results and inference appendix (aggregate performance measures only; no participant data) |

## License

MIT. See `LICENSE`.
