#' ---
#' title: "Replication results for capnet 0.4.1"
#' output: html_document
#' ---
#'
#' Run this script from the extracted replication archive using
#' `Rscript code.R`. It refits both case studies and all 10 simulation
#' replications, regenerates the worked examples, and builds the PDF.
#' It uses the recorded measurements for the paper's elapsed-time table.
#' See README.md for dependencies and the command to collect fresh timings.

#+ setup, include=FALSE
knitr::opts_chunk$set(error = FALSE, fig.align = "center", out.width = "85%")

#' ## Rebuild the analysis and verify its results

stopifnot(file.exists("tools/reproduce_paper.sh"))
build_log <- tempfile()
exit_code <- system2("bash", "tools/reproduce_paper.sh",
  env = "PAPER_REPLAY_RUNTIME=1", stdout = build_log, stderr = build_log)
build_output <- readLines(build_log, warn = FALSE)
unlink(build_log)
if (exit_code != 0L) {
  cat(build_output, sep = "\n")
  stop("Replication failed with exit status ", exit_code)
}
cat(grep("verified[.]$|passed[.]$", build_output, value = TRUE), sep = "\n")

#' ## Simulation
#'
#' Mean test MSE for the mixture scenario in Tables 1 and 2. The archive
#' contains the homoskedastic control and per-replication results as well.

results <- "manuscript/results"
simulation <- read.csv(file.path(results, "simulation-summary.csv"))
knitr::kable(subset(simulation, scenario == "mixture",
  select = c(evaluation, gamma, kappa, repetitions, mse, paired_mcse)),
  digits = 3)

#' ## Case studies
#'
#' These scores are regenerated from the finance and Wikipedia predictions.
#' The panels below show the published application plots.

knitr::kable(read.csv(file.path(results, "finance-scores.csv")), digits = 5,
  caption = "Finance backtest")
knitr::kable(read.csv(file.path(results, "wiki-scores.csv")), digits = 3,
  caption = "Wikipedia backtest")

#+ application-figures
knitr::include_graphics(file.path("manuscript/figs", c(
  "oosrsq.png", "max_contributions.png", "wiki_max_contributions.png"
)))

#' ## Reference timings
#'
#' These are saved elapsed times from the original serial runs. The
#' reference timing platform is documented in runtime-session.txt.

knitr::kable(read.csv(file.path(results, "runtime-summary.csv")), digits = 2)

#' ## Session details
#'
#' Per-experiment session files record the packages used by the refits.
#' The following is the session used to produce this report.

sessionInfo()
