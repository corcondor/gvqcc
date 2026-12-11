#!/usr/bin/env bash
set -euo pipefail
here="$(cd "$(dirname "$0")" && pwd)"
repo="$(git -C "$here" rev-parse --show-toplevel)"
mkdir -p "$1"
scratch="$(cd "$1" && pwd)"

for revision in 6483963a8f3d709504de4e7828683c8d4bdddaf8 157a6702da61297ff446a5f8924862e1c719605e c427a0bc4361bf558edff8cab6696f04a04f5d11; do
    if ! git -C "$repo" cat-file -e "$revision^{commit}"; then
        git -C "$repo" fetch --no-tags --depth=1 origin "$revision"
    fi
done
python "$here/stage_reference.py" "$repo" "$scratch/reference"
export PYTHONPATH="$scratch/reference:$(dirname "$here")"
export OPENBLAS_NUM_THREADS=1
cd "$scratch/reference"
python deferred.py
g++ -O3 -std=c++17 deferred_integrated.cpp -o deferred_integrated
./deferred_integrated deferred_forward.kmb deferred_reverse.kmb deferred_stage.kmb deferred_fixture.bin
python -c 'import weighted888; weighted888.build()'

mkdir "$scratch/safe"
cd "$scratch/safe"
python "$here/totalize.py"
"$scratch/reference/deferred_integrated" deferred_forward.kmb deferred_reverse.kmb deferred_stage.kmb deferred_fixture.bin
python -c 'import weighted888; weighted888.build()'
python "$here/selector.py"
python "$here/totalize.py" --profile 0 --prefix leaf
python "$here/totalize.py" --profile 16,2,0 --prefix gap
python "$here/prepare_cpp.py" "$scratch/reference"
g++ -O3 -std=c++17 -I . "$here/dispatch.cpp" -o dispatch
./dispatch dispatch889.kmb
python "$here/shared_reverse.py"
./dispatch dispatch889-shared.kmb shared
(cd "$scratch" && sha256sum -c "$here/KMB_SHA256SUMS")
python "$here/cost_ledger.py" > cost-ledger.jsonl
if [[ "${2:-}" == --build-only ]]; then
    exit 0
fi

python "$here/verify_native.py" selector profile_selector.kmb deferred_fixture.bin --selector --output native-selector.jsonl
python "$here/verify_native.py" reference "$scratch/reference/weighted888.kmb" deferred_fixture.bin --output native-reference.jsonl
python "$here/verify_native.py" totalized weighted888.kmb deferred_fixture.bin --output native-totalized.jsonl
python "$here/verify_native.py" dispatch dispatch889.kmb deferred_fixture.bin --output native-dispatch.jsonl
python "$here/verify_native.py" shared dispatch889-shared.kmb deferred_fixture.bin --output native-shared.jsonl
python "$here/replay_independent.py" dispatch889.kmb deferred_fixture.bin native-dispatch.jsonl > independent-dispatch.jsonl
python "$here/replay_independent.py" dispatch889-shared.kmb deferred_fixture.bin native-shared.jsonl > independent-shared.jsonl
python "$here/bridge_witness.py" dispatch889.kmb deferred_fixture.bin native-dispatch.jsonl phase-witness.json
python "$here/bridge_witness.py" dispatch889-shared.kmb deferred_fixture.bin native-shared.jsonl phase-witness-shared.json
