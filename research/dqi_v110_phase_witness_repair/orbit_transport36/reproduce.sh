#!/usr/bin/env bash
# Run beside the unpacked #370 (cd370) and #371 (cd371) archives.
set -euo pipefail
RAW_ZSTD=$(realpath "${1:?adopted compressed KMB}")
cd "$(dirname "$0")"
for f in _orbit_base.kmb mux.kmb fixed_orbit.kmb fused_cubic.kmb; do
  test ! -e "$f" || { printf 'Use an empty output directory; %s already exists.\n' "$f" >&2; exit 1; }
done
D=../cd370
g++ -O3 "$D/phase/mux_splice.cpp" -o mux
g++ -O3 -march=native "$D/fusion/fusion.cpp" -o orbit
g++ -O3 -march=native "$D/fusion/extract.cpp" -o coef
g++ -O3 ../cd371/fusion/fusion36_cubic.cpp -o fuse
g++ -O3 -march=native ../cd371/round3/paired_orbit.cpp -o compare
zstd -d "$RAW_ZSTD" -o _orbit_base.kmb
echo "429a1329a141c1bb65805d35aed4b3a5f1cf77e95e2655d1690d87c0aac675d0  _orbit_base.kmb" | sha256sum -c -
./mux _orbit_base.kmb "$D/phase/mux.plan" mux.kmb
./coef _orbit_base.kmb >coeff.txt
rm -- _orbit_base.kmb
./orbit mux.kmb coeff.txt fixed_orbit.kmb
rm -- mux.kmb
echo "7796e1d0321d4dc00bf4fd54b7c6fc9c0e753052d4a99e393487383e991c9948  fixed_orbit.kmb" | sha256sum -c -
./fuse fixed_orbit.kmb fused_cubic.kmb
echo "9a55c854a3761b44a7a652a68ec7bbbbce860a821f008c525128f15ef162aa9d  fused_cubic.kmb" | sha256sum -c -
./compare fixed_orbit.kmb fused_cubic.kmb ../cd371/joint_next/combined.bin
