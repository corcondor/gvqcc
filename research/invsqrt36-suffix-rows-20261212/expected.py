"""Mean counts from the classical control flow, assigning each HMR a fair independent bit."""
from fractions import Fraction
from pathlib import Path
import json, kickmix
from native_kmb import NativeKMB
from inv_guard import audit

def count(path):
    k=NativeKMB.read(path)
    b,g,_,_,p=audit(k)
    rows=str(kickmix.Circuit.from_file(path)).splitlines()[23:]
    assert len(rows)==len(g)
    rot=t=0
    for i,v in enumerate(rows):
        if not v.startswith("Z_POW "):continue
        wt=4*Fraction(v.split()[2])
        if wt.denominator!=1:rot+=b.prob(g[i])
        elif int(wt)%2:t+=b.prob(g[i])
    return dict(sha256=k.stats()['sha256'],num_ops=len(rows),qubits=k.header[1],
                ccx=p[49],cswap=p[50],ccz=p[48],mean_paid=p[48]+p[49]+p[50],
                mean_hmr=p[80],mean_T=t,mean_rot=rot,
                paid_plus_T_over_4=p[48]+p[49]+p[50]+t/4)
