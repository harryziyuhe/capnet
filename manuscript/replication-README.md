# Replication materials for capnet 0.4.1

Open `code.html` to review the results from the reference run. To regenerate
the analysis, extract the archive, open a terminal in the directory
containing this README, and run:

```sh
Rscript code.R
```

The script installs the enclosed capnet source into a temporary R library,
refits both empirical case studies and the 10 simulation replications,
regenerates the worked examples and figures, checks the numerical results,
and builds `manuscript/main.pdf`. It rebuilds the timing table from the
original measurements.

## Requirements

The reference run used R 4.4.2 on Intel macOS 15.4.1. Install Bash, Pandoc,
and a LaTeX distribution that includes pdfLaTeX, BibTeX, and latexmk. The
R packages needed for the full build are listed below. Use the reference
versions in `manuscript/results/*-session.txt` when matching the environment.

```r
packages <- c("rlang", "lbfgs", "ggplot2", "xts", "zoo", "Matrix",
              "dplyr", "tidyr", "lubridate", "glmnet", "tibble",
              "knitr", "rmarkdown", "xtable")
missing <- setdiff(packages, rownames(installed.packages()))
if (length(missing)) install.packages(missing)
```

## Other ways to run

| Task | Command from the extracted directory |
| --- | --- |
| Rebuild the analysis, manuscript, and `code.html` | `Rscript -e 'rmarkdown::render(knitr::spin("code.R", knit = FALSE))'` |
| Rebuild the analysis and manuscript with fresh timings | `bash tools/reproduce_paper.sh` |
| Regenerate Tables 1 and 2 from the 10 seeded replications | `bash tools/reproduce_paper.sh simulation` |

The generated tables, plots, and printed examples are in `manuscript/tables`,
`manuscript/figs`, and `manuscript/examples`. Session files, numerical results,
and input checksums are in `manuscript/results`. See the
[experiment notes](manuscript/results/README.md) for the output inventory
and individual experiment commands.

## Data and software

- `inst/extdata/data.csv` contains the finance input associated with [Hull
  Tactical Market Prediction](https://www.kaggle.com/competitions/hull-tactical-market-prediction).
  Hull Tactical provided a data release for the finance application. The
  release governs the finance data independently of the package license.
- `inst/extdata/wiki_traffic.csv` contains the processed English Wikipedia
  daily pageview panel. The upstream data are from the [Wikimedia Analytics
  API](https://doc.wikimedia.org/generated-data-platform/aqs/analytics-api/reference/page-views.html),
  whose [data access policy](https://doc.wikimedia.org/generated-data-platform/aqs/analytics-api/documentation/access-policy.html)
  identifies CC0 1.0 for API data.

The capnet software is released under GPL version 2 or later.
