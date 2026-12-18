#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1
g++ -std=c++17 -O3 planes.cpp -o planes
python ds.py
python allprod.py
python build3.py
if [[ "${1:-}" == '--search' ]];then
 for v in fast high;do
  g++ -std=c++17 -O3 -march=native "$v.cpp" -o "$v"
  for j in 0 1 2;do
   pids=()
   for i in 0 1;do
    ./"$v" "$i" 2 <tri"$j" >"${v:0:1}$j$i" 2>time"$v$j$i".txt &
    pids+=("$!")
   done
   for pid in "${pids[@]}";do wait "$pid";done
  done
 done
fi
python extend.py
