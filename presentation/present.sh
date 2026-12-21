#!/bin/bash -l
#
# Export the pipeline's intermediate results for the presentation.
#
#   bash presentation/present.sh
#
# Needs the virtualenv from run.sh. Writes presentation/data.js and the slice images;
# then open presentation/index.html in a browser (works offline).

set -euo pipefail

# Point to project
export PROJECT_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
export PYTHONPATH="$PROJECT_ROOT/scripts:${PYTHONPATH:-}"

# ---- Virtualenv ----
source "$PROJECT_ROOT/.venv/bin/activate"

# ---- Export ----
cd "$PROJECT_ROOT"
python scripts/visualization/export_presentation.py configs/config.json
