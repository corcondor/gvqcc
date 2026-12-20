set -eu
W=$(realpath "$1")
cd "$(dirname "$0")"
D=$PWD
export PYTHONDONTWRITEBYTECODE=1 PYTHONPATH="$W/basis:${PYTHONPATH:-}" OPENBLAS_NUM_THREADS=1
python compact.py "$W/basis"
python bank.py "$W/basis"
(cd "$W/basis";python ../graph/tetra.py "$D/small/angle_k_1.kmb" "$D/phase" 1 12;python "$D/retire.py" "$D/phase" "$D/early")
cp -r "$W/Main3142" Research3144
cp early/angle_k_1.kmb Research3144/
sha256sum -c SHA256SUMS
if [ "$#" -ge 2 ];then bash "$W/pinned/validate.sh" Research3144 check "$2";fi
