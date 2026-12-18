#!/bin/bash
set -euo pipefail
g++ -O3 -std=c++17 -march=native project.cpp -o project
g++ -O3 -std=c++17 -march=native sweep.cpp -o sweep
python -B input.py "$1"
./project <points.txt
python -B rows.py
./sweep
python -B shape.py
sha256sum survive.txt
if [[ "${2:-}" == "--earlier" ]]; then
  source_file=../span.cpp
  if [[ -f span.cpp ]]; then source_file=span.cpp; fi
  g++ -O3 -std=c++17 -march=native "$source_file" -o span
  python -B earlier.py > regenerated_earlier.log
  cmp earlier.log regenerated_earlier.log
fi
