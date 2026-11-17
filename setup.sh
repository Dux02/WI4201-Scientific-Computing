#!/usr/bin/env bash
set -euo pipefail
python -m venv .venv
if [ -f .venv/Scripts/python.exe ]; then
    .venv/Scripts/python.exe -m pip install -r requirements.txt
else
    .venv/bin/python -m pip install -r requirements.txt
fi
