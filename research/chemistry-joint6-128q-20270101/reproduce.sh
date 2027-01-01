#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
src=$PWD
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
export PYTHONPATH="$src/official_verifiers:$src:${PYTHONPATH:-}"
parent=${PARENT_ZIP:-../chemistry-3007-b5-b13-b14-128q-20270101/Chemistry_3007_B5_208_B13_192_B14_191_128Q.zip}
parent=$(realpath "$parent")
echo "0af6428d566302f402c3874d0247c7a60a7bd82cea3a93528e28f945042ad696  $parent" | sha256sum -c -
echo 'b4bcb14e1e0eed67d6b7d368345b047c21346d5990f554f131aa2e7adfa61fc1  Chemistry_Joint6_3007_128Q.zip' | sha256sum -c -
mode=${1:-all}
work=$(mktemp -d)
echo "Work directory $work"
cd "$work"
python -m zipfile -e "$parent" new
python -m zipfile -e "$src/Chemistry_Joint6_3007_128Q.zip" frozen
if [[ $mode == all || $mode == math ]]; then
  python "$src/cert.py" >connection.json
  python "$src/joint.py" >joint.json
  python "$src/puncture.py" >puncture.json
  python "$src/rectdata.py" >grid.txt
  for job in first pilot; do
    g++ -O3 -std=c++17 "$src/$job.cpp" -o "$job"
    for k in 8 9 13 14 2 3 4 6 10 12; do
      echo k=$k
      "./$job" <"$([[ $job == first ]] && echo rect || echo pilot)$k.in"
    done >"$job.txt"
  done
  for x in connection.json joint.json puncture.json grid.txt first.txt pilot.txt; do cmp "$src/records/$x" "$x"; done
  echo 'Search records reproduced'
  [[ $mode != math ]] || exit 0
fi
if [[ $mode == refit ]]; then
  cp -r "$src/fit" .
  (cd fit && ln -s ../new parent && python cache.py && python refine3007.py && python more.py)
  weights=fit/more.npz
else
  weights=frozen/submission.npz
fi
python "$src/compact.py" new best >compact.log
python "$src/build.py" best joint6 "$weights" >build.json
cmp "$src/records/build.json" build.json
for x in joint6/*.kmb; do cmp "$x" "frozen/${x##*/}"; done
echo 'All 15 KMBs identical'
if [[ $mode == build ]]; then exit 0; fi
bash "$src/verify.sh" joint6
if [[ $mode != refit ]]; then
 for test in exact all default notebook; do
   cmp "$src/records/joint6_$test.json" "results/joint6_$test.json"
 done
 echo 'Receipts identical'
fi
