#!/bin/bash -l
export PROJECT_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
export PYTHONPATH="$PROJECT_ROOT/scripts:${PYTHONPATH:-}"

if [ ! -f "$PROJECT_ROOT/.venv/bin/activate" ]; then
    python3 -m venv "$PROJECT_ROOT/.venv"
fi
source "$PROJECT_ROOT/.venv/bin/activate"

python -m pip install --quiet --upgrade pip
python -m pip install --quiet -r "$PROJECT_ROOT/requirements.txt"

cd "$PROJECT_ROOT"
python scripts/register.py configs/config.json
python scripts/evaluate.py configs/config.json
