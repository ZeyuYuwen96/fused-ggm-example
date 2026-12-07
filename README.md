# K=5 fused testing example

This folder is a standalone R example for fused multilayer regression, residual-network estimation, and testing the regression change between groups 3 and 4. It contains the R code and the saved outputs from one alternative and one null dataset. It has no Slurm scripts, shell scripts, or cluster-specific paths.

## Run

With R and the packages `Matrix`, `foreach`, `grpreg`, `glmnet`, `glasso`, `huge`, and `MASS` installed:

```text
Rscript run_example.R
```

That command prints the committed result summary in `example_results/`; it does not rerun model fitting. To generate missing stages in a local `results/` folder, use `--run`. To regenerate all data, tuning fits, tests, and results from the fixed seeds, use `--recompute`:

```text
Rscript run_example.R --run
Rscript run_example.R --recompute
```

The full recomputation performs 30 StARS fits serially (10 subsamples × 3 gamma candidates), so it can take over an hour on one CPU. Each stage saves checkpoints in the ignored `results/` folder; `--run` resumes missing stages, while `--recompute` overwrites them. The top-level `run_example.R` is the only entry point needed. `pipeline.R`, `method.R`, `dgp.R`, and `vendor/` provide its R functions.

## Data and tuning

The design is K=5, p=30, q=60, and n_k=100. The 30×60 baseline regression matrix B⁽⁰⁾ has 144 randomly located entries equal to ±0.6. For an alternative dataset, each entry of D is independently −0.6, 0, or +0.6 with probabilities 0.025, 0.95, and 0.025; for the null dataset, D=0. Groups 1–3 use B⁽⁰⁾ and groups 4–5 use B⁽⁰⁾+D. The tested contrast is B⁽⁴⁾−B⁽³⁾=D.

The response precision matrix Ω is shared across all groups. It has identity diagonal and 45 randomly located off-diagonal edges of magnitude 0.18 with random signs and maximum degree 2. Predictors have independent standard normal entries; residuals have covariance Ω⁻¹, and Y=XB⁽ᵏ⁾+E. The alternative and null seeds are `2027101101` and `2027101201`.

BIC selects a lambda multiplier from `{2.5,3,4,5}`. StARS selects a gamma multiplier from `{0.3,0.4,0.5}` using 10 paired 80-row subsamples, final Stage 2 union precision support, and the running-maximum instability threshold 0.05. Candidates within a subsample use the same saved row indices. These values are **multipliers**, not raw penalties: full-data lambda and gamma scale with √(log(p)/100) and √(log(q)/100); subsample fits scale with n=80. The selected multipliers are 2.5 and 0.4. At gamma 0.4, instability is 0.0327 and the mean union edge count is 67.2.

The DGP in `dgp.R` and the six estimator/inference files under `vendor/` are byte-for-byte copies from the archived K=5 testing simulation. The example's `pipeline.R` wrapper uses 10 rather than the archive's 20 StARS subsamples and adds confusion metrics. The selected lambda 2.5 lies outside the manuscript main-simulation grid `{3,4,5}`. This is a **pipeline demonstration**, not a reproduction of the manuscript's aggregate results. The testing wrapper reports the archived global and FDR-0.20 quantities but omits its additional FDR-0.05 output.

## Saved results

| Dataset | Coefficient TPR | Coefficient TNR | Coefficient F1 | Observed FDP | Global row-test result |
| --- | ---: | ---: | ---: | ---: | ---: |
| Alternative | 0.837 | 0.988 | 0.825 | 0.187 | Power 0.700 |
| Null | undefined | 0.999 | undefined | 1.000 | Size 0.000 |

The alternative entrywise test found 87 of 104 true changes and made 20 false discoveries. The null test made two discoveries, both false. Its FDP of 1 is the result of this one dataset; it does not establish an FDR violation, because FDR concerns expected FDP over repeated datasets.

| Residual-network metric | Alternative group 3 | Alternative group 4 | Null group 3 | Null group 4 |
| --- | ---: | ---: | ---: | ---: |
| Edge TPR | 0.622 | 0.622 | 0.644 | 0.644 |
| Edge TNR | 0.986 | 0.983 | 0.991 | 0.991 |

Because Ω is shared across groups, network-change TPR is undefined. `example_results/summary.csv` and `example_results/full_testing_summary.csv` contain aggregate rows for this one replicate per condition. The committed per-replicate metrics CSVs contain TP, FP, TN, FN, TPR, TNR, precision, F1, and observed FDP. The committed tuning CSVs include the BIC trace, StARS comparison, and fit diagnostics. Generated data, subsample indices, tuning fits, final fits, and inference RDS files are reproducible checkpoints written to `results/` by `--run` or `--recompute`; they are omitted from Git.

`example_results/package_versions.csv` records the R and package versions used for the saved run. The repository does not pin package binaries, so exact numerical reproduction may depend on the R environment.
