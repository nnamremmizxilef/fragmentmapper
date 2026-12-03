#!/usr/bin/env bash
# Double-click launcher for macOS: sets up a local virtual environment on first run
# and starts FragmentMapper without requiring Terminal commands.
set -e
cd "$(dirname "$0")"

if [ ! -x ".venv/bin/python" ]; then
    echo "First-time setup: creating local Python environment for FragmentMapper..."
    if command -v uv >/dev/null 2>&1; then
        uv venv .venv
        uv pip install --python .venv/bin/python -r requirements.txt
    else
        python3 -m venv .venv
        .venv/bin/pip install --upgrade pip
        .venv/bin/pip install -r requirements.txt
    fi
fi

exec .venv/bin/python -m fragmentmapper
