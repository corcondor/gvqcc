#!/usr/bin/env bash
# iterate.sh BOUND "FLOORFRACS" : run inside a work dir holding parent.kmb.
# capture parent.kmb -> LP over every rotation angle (|delta| <= BOUND ticks)
# -> greedy rotation removal at floor = frac * LP margin -> out_<frac>.kmb
set -euo pipefail
export OPENBLAS_NUM_THREADS=1
H=$(cd "$(dirname "$0")" && pwd)
python3 -I "$H/capture.py" parent.kmb | tail -2
n=$(python3 -c "import json;print(len(json.load(open('angles.json'))))")
python3 -I "$H/fitall.py" "$n" "$1" delta.json | tail -1
m=$(python3 -c "
import json,numpy as np
P=np.load('P.npy',mmap_mode='r');e=np.load('err.npy');t=np.load('tol.npy');N=len(e)
for k,d in json.load(open('delta.json')).items(): np.add(e,int(d),where=np.unpackbits(P[int(k)],count=N,bitorder='little').view(bool),out=e)
print(int((t-np.abs(e)).min()))")
for f in $2; do
  fl=$(python3 -c "print(int($m*$f))")
  python3 -I "$H/build.py" parent.kmb delta.json "out_$f.kmb" "$fl" | grep ^ops | python3 -c "
import sys,math
l=sys.stdin.read().split(); paid=int(l[3]); rot=int(l[5]); m=int(l[7])
eps=math.pi*m/2**64/rot; t=1+rot*(0.56*math.log2(1/eps)+5.3)
print('$f paid',paid,'rot',rot,'m',m,'est',34*(paid+t/4))"
done
