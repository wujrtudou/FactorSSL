
# FactorSSL — Monte Carlo Simulation

This standalone R simulation project accompanies Section 5 of *High-Dimensional Semi-Supervised Classification under Informative Label Missingness*. It requires R >= 3.6 and uses only base R, `parallel`, and `tools`. No real-data inputs or historical results are required. The core estimator files (`R/core_model.R`, `R/optimizer.R`, and `R/load_all.R`) are unchanged from the supplied FactorSSL.zip archive and can be verified against `ORIGINAL_ESTIMATOR_SHA256.txt`. The remaining files provide the simulation infrastructure.

## 1. Getting started

The default configuration uses 12 PSOCK workers. BLAS and OpenMP thread environment variables are set to one before the workers are launched. If migrating from an earlier version, specify a new `SIM_OUT` directory because the run-script hashes have changed. Existing checkpoints are not automatically merged. The core estimators and all 32 scientific configurations remain unchanged.

Extract the archive into a new directory, open the project directory in RStudio, and restart the R session. The working directory must contain `RUN_SIMULATION.R`.

```r
setwd("C:/Users/yourname/Desktop/FactorSSL_Simulation")
source("tests/check_simulation.R") # Mathematical, gradient, interface and summary checks
Sys.setenv(SIM_PROFILE="pilot", SIM_B="4", SIM_CORES="12", SIM_MAXIT="4000",
           SIM_OUT="results/pilot", SIM_IDS="")
source("RUN_SIMULATION.R")
```

The pilot includes C04, C07 and S01 (MCAR), with four replications per configuration, giving 12 paired replications and at most 36 fits. This allows all 12 workers to be tested. Inspect `fit_diagnostics.csv` and `run_status.txt` before starting the full simulation.

### Core study: nine configurations with 1,000 replications

```r
Sys.setenv(SIM_PROFILE="core", SIM_B="1000", SIM_CORES="12", SIM_MAXIT="4000",
           SIM_OUT="results/core", SIM_IDS="")
source("RUN_SIMULATION.R")
source("PLOT_RESULTS.R")
```

### Full study: all 32 configurations with 500 replications

```r
Sys.setenv(SIM_PROFILE="extended", SIM_B="500", SIM_CORES="12", SIM_MAXIT="4000",
           SIM_OUT="results/extended", SIM_IDS="")
source("RUN_SIMULATION.R")
```

Alternatively, select individual configurations independently of the profile filter:

```r
Sys.setenv(SIM_PROFILE="extended", SIM_IDS="C06,S01,S02,S03,S04",
           SIM_B="500", SIM_CORES="12", SIM_OUT="results/slope")
source("RUN_SIMULATION.R")
```

Command-line execution is also supported. For example, on macOS/Linux:

```sh
SIM_PROFILE=core SIM_B=1000 SIM_CORES=12 Rscript RUN_SIMULATION.R
```

On Windows PowerShell, set the corresponding environment variables (e.g. `$env:SIM_PROFILE='core'`) before running `Rscript RUN_SIMULATION.R`.

The defaults are `SIM_PROFILE=core`, `SIM_B=1000`, `SIM_CORES=12`, and `SIM_MAXIT=4000`. The extended profile defaults to 500 replications and the pilot profile to four. Running `source("RUN_SIMULATION.R")` without environment-variable overrides uses the defaults. If fewer than 12 tasks remain, only the required number of workers is launched. Machine metadata records both requested and actual worker counts, and run history records the actual count. Reports are refreshed after each batch of 100 pending tasks; `SIM_REPORT_EVERY` can be reduced, although frequent full summaries increase overhead. Each replication is checkpointed immediately rather than at the end of a batch.

## 2. Simulation configurations and design

All configurations are defined in `config/scenarios.csv`, which may be edited or replaced by another CSV specified via `SIM_CONFIG`. The generating and fitted factor dimensions are denoted by `k_true` and `k_fit`, respectively. The parameter `delta` is the Mahalanobis distance, **not its square**; `gamma` is the target population probability of a missing label; and `xi1` is the missingness slope. Configuration IDs must be unique and consist of one uppercase letter followed by two or three digits. Results from different scientific configurations must not be combined under the same ID; use a new output directory when changing a configuration. The dimensions n, p and k must be integers, with p <= 5000 (the residual-variance grid limit), k_fit < min(n,p), and k_true < p. The simulation currently considers two classes with equal prior probabilities.

| Study | Configurations | Settings (see CSV for full specifications) |
|---|---|---|
| core | C01–C09 | Table 1: n=200, p=100/300/500/800, k=2/3/5, delta=1.5/2.5, gamma=.3/.5, xi1=3 |
| separation | D01–D04 | p=100, delta=1/2/3/4, together with C03 and C04 |
| missing_rate | M01–M02 | p=100, gamma=.1/.7, together with C02 and C04 |
| slope | S01–S04 | p=500, xi1=0/1/2/5, together with C06 (xi1=3) |
| sample_size | N01–N03 | p=500, n=100/400/800, together with C06 |
| dimension | P01–P02 | p=1000/2000, together with C04–C07 |
| factor_rank | K01–K02 | p=500, k=1/8, together with C08, C06 and C09 |
| rank_misspec | R01–R02 | p=500, k_true=3, k_fit=2/5, together with C06 |
| interaction | I01–I04 | p=500, selected combinations of delta=1.5/2.5/3.5 and gamma=.3/.7 |

The 32 configurations form a targeted sensitivity study rather than a full factorial design. The extended study examines different levels of missingness informativeness (including MCAR when xi1=0), higher feature dimensions, factor-dimension misspecification and higher missing-label proportions. The core and slope configurations provide the principal comparisons, while the remaining settings broaden the sensitivity analysis. Pilot runs of 50–100 replications can be used to establish a common fitting budget before conducting formal runs of 500 or 1,000 replications.

The number of replications may be increased within a configuration while retaining existing results. When the core and extended profiles use separate output directories, overlapping configurations are fitted independently but use the same simulated data under the default base seed. The default core study comprises **9,000 datasets (up to 27,000 fits)**; the extended study comprises **16,000 datasets (up to 48,000 fits)**.

### Data generation and exact classification risk

- For each replication, the loading space is independently generated by QR orthogonalisation of a standard Gaussian matrix, with singular values `2.5 * 0.8^(h-1)`. The diagonal entries of Psi are sampled without replacement from a grid of 5,000 equally spaced values on [0.5, 1.5]. The location mu is zero, and class labels Z are sampled independently with equal prior probabilities. A random unit vector determines the direction of the latent mean contrast, which is scaled to satisfy `delta^2 = delta_latent' K delta_latent`. The class-specific latent means are plus and minus half this contrast.
- Under the binary model, the true log posterior odds conditional on class 1 follow N(delta^2/2, delta^2), with the mirrored distribution for class 2. Entropy is an even function of the log odds. The intercept `xi0` is calibrated by one-dimensional numerical integration and root finding so that the population expectation E[q(Y)] equals gamma. Standard normal integration is truncated at ±10, with omitted tail probability approximately 1.5e-23. The realised missing-label proportion is not forced to equal gamma; independent Bernoulli missingness indicators are subsequently generated. When xi1=0, `qlogis(gamma)` is used directly. The generating intercept is not restricted by the fitting bounds, and its calibrated value is recorded in the configuration output.
- Each replication generates a single dataset and missingness mask. CC uses all class labels, whereas IG and Full use identical partially classified samples and all feature vectors. The same training-sample means and standard deviations are used to standardise the features. Zero-variance coordinates, if present, are removed and the effective dimension is recorded. All three methods use the same fitted factor dimension. CC is the fully labelled benchmark, not a complete-case estimator.
- Prediction uses only the posterior class probabilities P(Z|Y). The fitted linear discriminant is transformed back to the original feature coordinates, and the conditional classification error is evaluated analytically under the generating model, without a simulated test sample or a p × p covariance matrix. Bayes' risk is `Phi(-delta/2)`. Relative efficiency is computed as `RE = (mean(CC) - Bayes) / (mean(A) - Bayes)`, using the ratio of mean excess risks across paired replications rather than the mean of replication-specific ratios. Monte Carlo standard errors (MCSEs) are calculated using the paired delta method, with pointwise approximate 95% confidence intervals. Risk MCSEs, paired Full–CC and Full–IG differences, and win/tie/loss counts are also reported.

## 3. Parameter estimation and computation

All three methods are based on the same Gaussian factor model and use classification-informed initialisation. The initial factor-loading space is constructed from between-class mean contrasts and within-class residual variation. CC is initialised independently using the complete class labels, whereas IG and Full use the available labels and all training feature vectors.

- **CC (fully labelled benchmark):** The factor-model parameters are initialised using the complete labels and refined through EM updates. The analytical gradient of the corresponding observed-data log likelihood is then evaluated to iteratively update the model parameters.
- **IG (ignoring missingness):** Five EM updates are performed using the labelled observations, followed by five semi-supervised EM updates using all training feature vectors. The observed-data log likelihood excluding the missingness mechanism and its analytical gradient are then evaluated to iteratively update the model parameters.
- **Full (full-likelihood estimator):** The converged IG estimate is used as the starting point. The missingness-model parameters are initialised using the normalised entropy of the posterior class probabilities and the observed missing-label indicators. The full observed-data log likelihood and its analytical gradient are subsequently evaluated to iteratively update the class-model and missingness-model parameters subject to the parameter constraints.

Likelihood and gradient evaluations exploit the low-rank factor structure, diagonal residual covariance and low-dimensional matrix operations, avoiding direct inversion of p × p covariance matrices. Numerical fitting settings are controlled by the run scripts and core estimators, and fitting diagnostics are saved alongside the simulation results.

## 4. Output files, unsuccessful fits and computational time

| File | Description |
|---|---|
| `scenarios_used.csv` | Actual configurations and calibrated xi0 values |
| `replicate_results.csv` | All planned configuration IDs and replications, with PENDING/INCOMPLETE/COMPLETE status, classification risks, Bayes risk, realised gamma, label counts and elapsed times |
| `fit_diagnostics.csv` | Method-specific status, candidate risk, gradient, likelihood, xi, fitting budget, evaluation counts, errors and elapsed time for the latest attempt |
| `summary_risk_RE.csv` | Mean risks, risk MCSEs, excess risks, RE estimates and paired MCSEs/confidence intervals for each configuration |
| `paired_comparisons.csv` | Paired Full–CC and Full–IG risk differences, MCSEs, confidence intervals and win/loss counts |
| `summary_time.csv` | Mean, SD, median and 90th percentile of end-to-end fitting times on the same complete paired replications; incremental Full times and successful/blocked counts |
| `optimizer_attempts.csv` | Diagnostics for individual iteration batches in the latest replication attempts |
| `retry_history.csv` | Times, status, budgets and run IDs for all retry attempts, including failures |
| `total_worker_cost.csv` | Cumulative worker elapsed time by configuration, including failures and retries; not parallel wall-clock time |
| `run_history.csv` | Wall-clock time of each completed run, including parallel scheduling and reporting but excluding preliminary calibration and final report writing |
| `run_metadata/`, `machine_info.txt`, `session_info.txt` | Run-specific machine and CPU information (where available), R version, BLAS, worker counts and thread environment |
| `checkpoints/` | Independent, atomically written RDS files for each configuration, replication and attempt; complete fitted parameters are not stored |

For Full, `mean_total_s` includes the actual elapsed time for IG initialisation and iterative fitting, followed by missingness-model initialisation and Full iterative fitting. It is calculated by adding the IG and Full `elapsed_s` values within each replication. The field `mean_increment_s` measures the additional cost of Full when the IG estimate is already available. Total fitting times for CC and IG include their respective initialisation and iterative fitting stages.

The fitting wrapper includes the estimation call and a small amount of capture overhead, but excludes data generation, standardisation and risk evaluation; `rep_wall_s` includes these additional operations. The sum of worker elapsed times is not the wall-clock time of the parallel simulation. Full's incremental time should not be compared directly with the total fitting time of CC. For comparable runtime summaries, keep hardware, thread counts and worker counts fixed, and report means with SDs or medians. Runs on different hardware should not be pooled directly; use `run_id` to filter them where appropriate. Thread environment variables are set to one before PSOCK workers start, but compliance by an already-running RStudio main process is not guaranteed. For formal runtime benchmarks, use a fresh Rscript process, record the hardware, or verify timings with a single worker.

**Handling unsuccessful fits.** Retries use the original simulated dataset and random seed. The reported summaries include only replications for which all three methods satisfy the convergence criteria and have valid risks. When some replications are incomplete, `all_complete=FALSE` is recorded. RE estimates are then conditional on the available complete pairs and may be subject to selection bias; they should not be treated as unbiased estimates based on all B replications. Candidate risks from non-converged fits are retained for diagnostic purposes only. If IG fails, Full is blocked, consistent with the original estimation workflow. Investigate failures and retry the same data with an increased fitting budget. The output files record the status of incomplete replications. At high missing-label proportions, fitting may also fail when a class has no observed labels.

## 5. Resuming simulations and generating figures

To resume an interrupted run, use the same output directory, scientific configurations and R version. COMPLETE replications are skipped; INCOMPLETE replications are fitted again from the beginning using the same data and seeds. The replication count, iteration budget and worker count may be increased or adjusted as applicable. Other settings and code hashes are checked; changes require a new output directory. Increasing the iteration budget retries only unsuccessful replications and does not recompute completed ones. Retry histories are retained. For a runtime comparison under a common iteration budget, conduct a fresh complete run in a new directory.

Do not write to the same output directory from concurrent runs. An abnormal termination may leave a `.running_lock` file; remove it only after confirming that no process is still running. `REPORT_ONLY.R` reconstructs reports from checkpoints using the saved replication count or the supplied `SIM_B`. After fitting, `PLOT_RESULTS.R` generates the core RE plot with pointwise 95% confidence intervals (open markers for incomplete configurations) and runtime plots.

## 6. Validation and limitations

The core API, parameters and file hashes were checked during preparation. The R self-checks and end-to-end execution tests require an R environment. The script `tests/check_simulation.R` provides validation routines for the simulation project.

The tests cover population missingness calibration, Bayes risk, dense versus low-rank discriminant evaluation, reversal of feature standardisation, finite-difference checks of the Full analytical gradient, paired MCSEs, and small-scale fitting and checkpoint summaries. The short-budget smoke fit does not require convergence. Run the self-checks and pilot before a formal simulation, and inspect the proportion of unsuccessful fits. The real-data analysis code, real-data inputs and original historical results are not part of the standalone simulation infrastructure; this project focuses on the Monte Carlo study.
