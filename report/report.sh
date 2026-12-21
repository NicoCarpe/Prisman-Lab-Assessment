#!/bin/bash -l
#
# Make the figure for the write-up, and build the PDF if LaTeX is installed.
#
#   bash report/report.sh
#
# Needs the virtualenv from run.sh. Writes report/figures/overview.pdf (and report/report.pdf with latexmk).

set -euo pipefail

# Point to project
export PROJECT_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
export PYTHONPATH="$PROJECT_ROOT/scripts:${PYTHONPATH:-}"

# ---- Virtualenv ----
source "$PROJECT_ROOT/.venv/bin/activate"

# ---- Figures ----
cd "$PROJECT_ROOT"
python scripts/visualization/report_figures.py configs/config.json

# ---- PDF ----
if command -v latexmk > /dev/null; then
    cd "$PROJECT_ROOT/report" && latexmk -pdf -quiet report.tex
else
    echo "latexmk not found: compile report/report.tex with any LaTeX tool (e.g. Overleaf or MiKTeX)"
fi
