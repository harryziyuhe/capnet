#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
task=${1:-all}
case "$task" in
  all|simulation) ;;
  *) printf 'Usage: bash tools/reproduce_paper.sh [all|simulation]\n' >&2; exit 2 ;;
esac
if [ "$#" -gt 1 ]; then
  printf 'Usage: bash tools/reproduce_paper.sh [all|simulation]\n' >&2
  exit 2
fi
# Isolate the checkout's source version from older user-library installations.
paper_library=$(mktemp -d /tmp/capnet-paper-library.XXXXXX)
trap 'rm -rf -- "$paper_library"' EXIT
export R_LIBS_USER="$paper_library"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
export PAPER_WORKERS="${PAPER_WORKERS:-4}"
R CMD INSTALL --no-docs --no-html --no-multiarch --library="$paper_library" .
Rscript tools/run_paper_experiments.R "$task"
if [ "$task" = simulation ]; then
  Rscript tools/check_paper_results.R simulation
  exit
fi
Rscript tools/check_paper_results.R
Rscript tools/run_paper_examples.R
Rscript tools/render_paper_vignettes.R
latexmk -pdf -interaction=nonstopmode -halt-on-error -cd manuscript/main.tex
