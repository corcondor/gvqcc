#!/usr/bin/env bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
here=$(cd "$(dirname "$0")" && pwd)
zip=$(realpath "${1:?expected Chemistry_3011_S9_128Q.zip}")
mkdir "${2:?expected fresh work directory}"
cd "$2"
python "$here/unzip_s9.py" "$zip" S9
bash "$here/audit/review.sh" S9 S9 records/S9
python "$here/check_source.py" records/S9
python "$here/audit/witness.py" S9 > records/witness.log
if [ "${REFIT:-1}" = 1 ]; then
    python "$here/refit/cache.py" S9 > cache.log
    python "$here/refit/try46.py" S9 | tee refit.log
    if [ -d C46 ]; then
        bash "$here/audit/review.sh" S9 C46 records/C46
        cmp records/S9_domains.json records/C46_domains.json
    fi
    python "$here/refit/finish.py" S9 cache.npz fit_0.1361.npz S9R | tee finish.log
    bash "$here/audit/review.sh" S9 S9R records/S9R
    cmp records/S9_domains.json records/S9R_domains.json
    python "$here/validate_release.py" Chemistry_3011_S9R_128Q.zip S9 records/S9R
fi
