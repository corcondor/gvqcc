#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
sha256sum --check SHA256SUMS >/dev/null
source_dir=$PWD
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
cp -r . "$tmp"
cd "$tmp"
python build.py
python connect.py
python verify_erase.py > erase.log
python witnesses.py
for f in adaptive_tail36 linked1_36 linked2_36; do
    cmp "$f.kmb" "$source_dir/$f.kmb"
    cmp "$f.json" "$source_dir/$f.json"
done
cmp recipes.json "$source_dir/recipes.json"
case ${1:-circuits} in
 circuits) ;;
 full)
    g++ -O3 -std=c++17 fastlow.cpp -o fastlow
    python allcodes.py
    cmp codes.json "$source_dir/codes.json"
    python gl4_check.py > control-check
    cmp gl4_check.log control-check
    g++ -O3 -std=c++17 gl4.cpp -o gl4
    ./gl4 > control-run
    cmp gl4.log control-run
    for row in central/cut degree/degree land/land seven/seven; do
        (cd "${row%/*}" && python "${row#*/}.py" .. >new.json && cmp "${row#*/}.json" new.json)
    done
    (cd q9 && g++ -std=c++17 -O3 project.cpp -o project && python make.py ../base ../early36.kmb > quotient.new && cmp quotient.new quotient.json && python witness.py ../base ../early36.kmb && python check.py > summary.new && cmp summary.new summary.json)
    python bench.py > tests.log
    cmp bench.log tests.log
    python spaces.py > new.log
    python summary.py > repeated.json
    cmp result.json repeated.json
    python linked.py > repeated.log
    cmp linked.log repeated.log
    python familydp.py > rep-families.log
    # Wall times in the penultimate field vary by machine.
    diff <(awk '{$(NF-1)=0; print}' families.log) <(awk '{$(NF-1)=0; print}' rep-families.log)
    ;;
 *) exit 2 ;;
esac
