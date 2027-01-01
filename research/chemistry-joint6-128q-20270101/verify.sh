set -eu
src=$(dirname "$0")
x=$1
mkdir -p results
python "$src/angle_audit.py" "$x" >results/${x}_exact.json &
a=$!
python "$src/angle_audit.py" "$x" --all-words >results/${x}_all.json &
b=$!
python -m dfthcsos.verify "$x" --shots-per-address 64 --salt "" >results/${x}_default.json &
c=$!
python -m dfthcsos.verify "$x" --shots-per-address 64 --salt notebook-verification >results/${x}_notebook.json &
d=$!
wait $a;wait $b;wait $c;wait $d
cat results/${x}_default.json
