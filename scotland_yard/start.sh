#!/usr/bin/env bash
# Start Scotland Yard: http://127.0.0.1:5050  (first run installs three small packages)
cd "$(dirname "$0")" || exit 1
PY=$(command -v python3 || command -v python)
if [ -z "$PY" ]; then echo "Python 3 is needed (https://www.python.org/downloads/)"; exit 1; fi
if [ ! -f .venv/ready ]; then
  "$PY" -m venv .venv && .venv/bin/pip install -q -r requirements.txt && touch .venv/ready || exit 1
fi
exec .venv/bin/python server.py --open "$@"
