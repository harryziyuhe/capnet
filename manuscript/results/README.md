# Reproducing the paper experiments

Run `bash tools/reproduce_paper.sh` from the repository root. It installs the
checkout into an isolated temporary R library, sets requested BLAS/OpenMP thread
limits to one, runs the experiments, regenerates the manuscript tables,
application figures and Section 4 walkthrough, renders the three experiment
reports, and rebuilds
`manuscript/main.pdf`. Install the package dependencies in `DESCRIPTION` and
the analysis packages `dplyr`, `tidyr`, `lubridate`, and `glmnet` before
running the script. Report and manuscript rendering also requires `knitr`,
`rmarkdown`, Pandoc, pdfLaTeX, and `latexmk`.

Run `bash tools/reproduce_paper.sh simulation` to reproduce Tables 1 and 2
independently of the empirical applications. This runs the paper's 10 paired
replications, exports both scenario summaries and the table fragments, and
checks the saved simulation. It requires the R dependencies and skips report
rendering and manuscript compilation. The simulation seeds are `20261112 + r`
for data generation and `100000 + r` for cross-validation folds, where `r`
runs from 1 to 10. On Unix, set `PAPER_WORKERS=1` to run serially or set a
larger worker count to run replications in parallel.

The source of each experiment is in `vignettes/paper/experiments.R` and
`vignettes/paper/simulation.R`; the reports are `example_simulation.Rmd`,
`example_elan.Rmd`, and `example_wiki.Rmd`. By default the reports read the latest
saved run, rather than performing a second fit just to typeset it. Render with
`params = list(rerun = TRUE)` to recompute an individual report's fits. Use the
shell command above to regenerate all manuscript artifacts together.

For individual computations after installing the checkout, use
`Rscript tools/run_paper_experiments.R TASK`, where TASK is `simulation`,
`finance`, `wiki`, `runtime`, or `export`. Set `R_LIBS_USER` to the isolated
library when doing this manually. Runtime should be run when the other
experiments have finished; the all-task runner does this sequentially.

## Saved outputs

- `simulation.rds`: configuration, per-replication losses and convergence
  diagnostics, mean/Monte Carlo standard error, and paired-difference summaries.
  The two simulation CSVs expose the same data without requiring R.
- `finance.rds`, `wiki.rds`: complete predictions, feature contributions,
  monthly lambda selections, requested/effective penalties, and numerical
  diagnostics. A walk-forward retry may reduce gamma; these reductions are
  recorded rather than hidden.
- `*-scores.csv`: pooled squared-error out-of-sample R-squared for every
  specification. `wiki-2024-scores.csv` restricts the saved predictions to 2024
  and resets the expanding benchmark within that subperiod.
- `*-maximum-contributions.csv`: the exact nonnegative row-wise maxima used in
  the corrected plots, computed independently for each model.
- `*-snapshot.csv`, `*-moments.csv`, `*-plot-summary.csv`: snapshot contributions,
  descriptive statistics, and the chosen illustrative specifications.
- `runtime.rds`, `runtime-replications.csv`, `runtime-summary.csv`: three serial
  full-backtest timings per method, with an active gamma of 0.1 for both joint
  and walk-forward capnet fits.
- `*-session.txt`: R/package versions, platform, requested thread settings,
  run completion time, and input/source MD5 hashes.

The exporters generate the LaTeX fragments in `manuscript/tables` and the
three application figures in `manuscript/figs`. The manuscript includes the
generated table fragments directly. Run
`PAPER_REPLAY_RUNTIME=1 bash tools/reproduce_paper.sh` to refit the models and
regenerate the manuscript with its original timing measurements. A fresh
timing run measures the local machine and produces machine-dependent elapsed
times. The original timing run used R 4.4.2 on Intel macOS 15.4.1 with the
thread limits recorded in `runtime-session.txt`.

`Rscript tools/run_paper_examples.R` regenerates the Section 4 printed output
and plots from its displayed code, including the random seed. It requires the
paper version of `capnet` to be installed.

## Interpretation

Tables 1 and 2 use a new, declared 10-replication experiment, not a recovered
version of the earlier undocumented simulation. It has five nonzero signal
coefficients; features 1 and 2 have proxy-noise standard deviation 10 with
spike probability 0.10 in training and 0.20 in the test batch. The mixture is
an explicit test-time stress shift. The homoskedastic control and all penalty
configurations are retained, even where caps worsen error. Grid winners are
not independently validated deployment choices.

The finance protocol preserves the original vignette's 25-year windows,
correlation ceilings, random inner CV, and one-row walk steps. Proprietary
feature release times are not established by the supplied CSV.

The web protocol preserves the original five-row step for speed and treats it
as a week-like **conditional batch**. It conditions on all five daily covariate
rows, retains daily next-day targets and scoring, restarts slices each month,
and uses no evaluation responses during fitting. It is not a five-day-ahead
forecast based solely on the first day's information. Its rolling score uses
180 observations, summed directly within each window to avoid cumulative-sum
cancellation after extreme errors. Poisson is a working mean-model loss; the exported residual
summaries do not assert a calibrated count distribution.
