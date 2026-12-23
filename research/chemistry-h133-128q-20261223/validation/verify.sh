#!/usr/bin/env bash
# Verify a fixed submission, write fresh reports, and reject all inconsistent runs.
set -euo pipefail
if [[ $# -ne 2 ]]; then echo "usage: bash verify.sh CANDIDATE_DIR FRESH_OUTPUT_DIR" >&2; exit 2; fi
root=$(cd "$(dirname "$0")" && pwd)
c=$(realpath "$1")
out=$(realpath -m "$2")
source "$root/env.sh"
cd "$root"
sha256sum -c --quiet verifier.sha256
v=official_verifiers/dfthcsos/verify.py
echo "0775be7a528922367caebe9e4d051d6199811f1aefeaa4b793eaaa4621b8ec9d  $v" | sha256sum -c --quiet
mkdir -p "$(dirname "$out")"
mkdir "$out"
cp verifier.sha256 "$out/toolchain.sha256"
(cd "$c"; sha256sum angle_k_{0..14}.kmb submission.npz) > "$out/circuits.sha256"
pids=()
for label in default notebook-verification exact; do
    case "$label" in
        default) cmd=(python -B "$v" "$c" --shots-per-address 64);;
        notebook-verification) cmd=(python -B "$v" "$c" --shots-per-address 64 --salt "$label");;
        exact) cmd=(python -B ANGLE/Validation/exact.py "$c");;
    esac
    printf '%q ' "${cmd[@]}" > "$out/$label.cmd"
    printf '\n' >> "$out/$label.cmd"
    "${cmd[@]}" > "$out/$label.json" 2>"$out/$label.err" &
    pids+=("$!")
done
status=0
for pid in "${pids[@]}";do wait "$pid" || status=$?; done
cat "$out"/*.err >&2
if [[ $status != 0 ]]; then exit "$status"; fi
(cd "$c"; sha256sum --quiet -c "$out/circuits.sha256")
sha256sum --quiet -c "$out/toolchain.sha256"
python -B summarize.py "$c" "$out" | tee "$out/summary.json"
