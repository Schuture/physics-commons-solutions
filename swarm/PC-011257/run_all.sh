#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
python3 physics.py
python3 analyze_pc011257.py
