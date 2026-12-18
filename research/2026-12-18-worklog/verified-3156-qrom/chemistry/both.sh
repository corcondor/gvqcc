set -euo pipefail
here=$1
v=$2
t=$3
mkdir "$t"
sha256sum "$here"/* > "$t/circuits.txt"
sha256sum "$v" > "$t/verifier.txt"
for s in default notebook-verification;do
 a=()
 if [ "$s" != default ];then a=(--salt "$s");fi
 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python "$v" "$here" --shots-per-address 64 "${a[@]}" > "$t/$s.json" 2> "$t/$s.err" || { cat "$t/$s.err"; exit 3; }
 head -c 500 "$t/$s.json";echo
done
sha256sum -c "$t/circuits.txt"
