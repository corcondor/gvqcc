#!/usr/bin/env bash
set -euo pipefail
kitdir=$(cd -- "$(dirname -- "$0")" && pwd)
parent=$(realpath "${1:?supply the raw PR 662 KMB}")
out=$(realpath -m "${2:?supply a new output KMB path}")
mkdir -p "$(dirname "$out")"
test ! -e "$out"
printf '%s  %s\n' 917ad451641c4d84b40a5c58faa23941a9eb9160ac0f1f9e0c2defd3a3add087 "$parent" | sha256sum -c -
temp=$(mktemp -d "$(dirname "$out")/qv2-build.XXXXXXXX")
trap 'rm -rf -- "$temp"' EXIT
cd "$temp"
tar -xzf "$kitdir/planner-inputs.tar.gz" --strip-components=1
for stage in three frontier compact forward shear comparator commute; do
  "${CXX:-g++}" -O3 -std=c++20 "$kitdir/src/$stage.cpp" -o "$stage"
done
./three "$parent" 1.kmb
rm planner_check.kmb
./frontier 1.kmb 2.kmb
rm 1.kmb
./compact 2.kmb 3.kmb
rm 2.kmb
./forward 3.kmb 4.kmb
rm 3.kmb
./shear 4.kmb 5.kmb
rm 4.kmb
./comparator 5.kmb 6.kmb
rm 5.kmb
./commute 6.kmb 7.kmb
printf '%s  %s\n' 197f65e1c411e3505b30eefae0d347d9a28bbccac771a2ca90689b4ef4b40323 7.kmb | sha256sum -c -
mv 7.kmb "$out"
