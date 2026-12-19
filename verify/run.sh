#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
c++ -std=c++20 -O3 rich.cpp -o "$tmp/rich"
"$tmp/rich"
python3 -B witness.py
python3 -B weights.py
