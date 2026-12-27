#!/usr/bin/env bash
set -euo pipefail
# Exact public #672 source; original attribution and license are preserved.
REF=6483963a8f3d709504de4e7828683c8d4bdddaf8
URL=https://raw.githubusercontent.com/corcondor/gvqcc/$REF/research/dqi_half_forney_integrated
for f in solve.py deferred.py integrated.cpp packed_return.py packed_quotient.py odd_return.py rank42.py forney.py reference_solve.py native.py README.md DEFERRED.md; do
 curl -fsSL "$URL/$f" -o "$f"
done
python - <<'PY'
from pathlib import Path
def patch(p,a,b):
 p=Path(p);s=p.read_text();assert s.count(a)==1,(p,a);p.write_text(s.replace(a,b))
patch('solve.py','c=f.Circuit();c.q=900;c.c=0','c=f.Circuit();c.q=888;c.c=0')
patch('solve.py','temp=work[4]','temp=work[1]  # share inverse scratch only after complete HMR cleanup')
patch('deferred.py',"rec['Q']==900","rec['Q']==888")
patch('deferred.py','list(work[4])','list(work[1])')
patch('integrated.cpp','Q=900','Q=888')
patch('integrated.cpp','h[1]==900','h[1]==888')
patch('native.py','Q==900','Q==888')
PY
python -u deferred.py
g++ -O3 -std=c++17 deferred_integrated.cpp -o deferred_integrated
./deferred_integrated deferred_forward.kmb deferred_reverse.kmb deferred_stage.kmb deferred_fixture.bin
python -u native.py deferred_stage.kmb deferred_fixture.bin
python -u weighted888.py
python -u gapped888.py 0
python -u gapped888.py 16,2,0
sha256sum weighted888.kmb gap_0_stage.kmb gap_16_2_0_stage.kmb
