#!/usr/bin/env bash
cd "$(dirname "$0")"
exec "$HOME/miniforge3/bin/conda" run --no-capture-output -n bio python biodesk.py
