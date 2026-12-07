# Two-wave mediation: population-bias analyses

This repository evaluates ANCOVA, naive, Change(F), and Change(D) estimators using exact population covariances. It enumerates coefficient grids; it does not simulate finite samples. Change(A) is not included.

## Requirements

R and data.table:

```r
install.packages("data.table", repos = "https://cloud.r-project.org")
```

Optional exploratory plots require ggplot2; main-analysis plots additionally require ggdist and jtools. Plotting defaults to off. The numerical CSVs and distribution-frequency tables are always saved; publication figures can be constructed from these without rerunning the grid.

## Run

From the repository folder:

```bash
# Diagnostic three-point grid (NOT manuscript results)
Rscript --vanilla run_analysis.R all

# Full seven-point main analysis plus shared-confounder supplement
N_POINTS=7 Rscript --vanilla run_analysis.R all

# Run individual analyses
N_POINTS=7 Rscript --vanilla run_analysis.R main
N_POINTS=7 Rscript --vanilla run_analysis.R eta1

# Only regenerate the zeta3 sensitivity analysis when main results already exist
N_POINTS=7 Rscript --vanilla run_analysis.R zeta3
```

`all` runs `main` and `eta1` sequentially. It does not run `zeta3` separately because `main` already includes that analysis.

For a long SSH session:

```bash
nohup env N_POINTS=7 Rscript --vanilla run_analysis.R all > run.log 2>&1 &
tail -n 20 run.log
```

The seven-point main unrestricted grid has 7^11 = 1,977,326,743 candidates, the common-trend baseline has 7^8 = 5,764,801 candidates, and the eta=1 supplement has 7^10 = 282,475,249 candidates. Execution is sequential, not distributed across cores.

## Analyses

- `main`: unrestricted model, ignorability subset (delta3*delta4=0), exact common-trend restrictions, and sensitivity to zeta3. Scenarios overlap. Unrestricted does not mean that both identifying conditions fail.
- `zeta3`: stand-alone version of the sensitivity analysis. It regenerates only common-trend baseline configurations, adds h to zeta3 (M1 -> Y2), holds all other structural coefficients fixed, and recalculates residual variances and admissibility. Default h: -0.2, -0.1, -0.05, 0, 0.05, 0.1, 0.2. This is NOT the earlier delta4 sensitivity analysis.
- `eta1`: fixes eta=1, so U2=U1. Only the residual variance of U2 is allowed to be zero. All other positive-variance checks remain. Reports all configurations, ignorability configurations, and nonzero-confounding configurations separately. An independent shared-U ANCOVA bias identity is checked during computation.

The earlier eta=delta3=delta4=0 subset is omitted. It is not the shared-confounder boundary case. No `neither` scenario is included in the main outputs.

## Outputs and restart

Default output folders: `results/grid_3/` or `results/grid_7/`, with task-specific subfolders. Set `RESULTS_DIR` to select another parent folder. Do not precreate the task-specific folders: an existing task folder without a checkpoint is rejected.

- Main: `bias_summary.csv`, `violation_curve.csv`, `common_trend_zeta3_curve.csv`, `plot_results.rds`, counts and per-method frequency tables.
- Zeta3: `common_trend_zeta3_curve.csv` and session information.
- Eta1: `bias_summary.csv`, `ignorability_violation_curve.csv`, `bias_frequency.csv`, `plot_results.rds`, `counts.csv`.

Summaries use full-precision biases; only distribution-frequency values are rounded to four decimals. Every admissible configuration contributes equally within each reported group. Admissible counts can change across violation levels.

Repeat the same command to resume. Main checkpoints are saved after each beta block; zeta3 and eta1 use smaller blocks. Changes to computational scripts/settings require a new output directory. Checkpoints from the earlier stand-alone scripts are not compatible with these reorganized scripts. Do not run two processes against the same task output folder.

Optional settings: `R_THREADS` (default 1), `CT_DEPARTURES` (zeta3 departure list), `DRAW_PLOTS=TRUE`. Font availability is platform dependent. Existing numerical results remain valid when only figure formatting is changed.

## Validation and scope

Three-point diagnostic execution and restart are checked locally. Existing estimator formulas and seven-point grid values are preserved from the supplied source scripts. Main sensitivity now perturbs zeta3, not delta4. The seven-point integrated pipeline has not been run end-to-end as part of packaging. Nine-point results must not be claimed without running and checking that grid.
