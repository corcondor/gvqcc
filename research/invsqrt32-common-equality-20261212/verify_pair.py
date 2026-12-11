#!/usr/bin/env python3
import argparse,hashlib,json
from pathlib import Path
import numpy as np
from trace_kmb import km,replay,rotations,N

def main(old,new,out):
  by={}
  a,b=[km.Circuit.from_file(str(p)) for p in (old,new)]
  la,lb=[str(c).splitlines() for c in (a,b)]
  assert a.num_qubits==b.num_qubits==36 and len(rotations(la))==len(rotations(lb))==32
  for s in (17,31,109):
    f,*_,p=replay(a,la,N,s,[],set());g,*_,q=replay(b,lb,N,s,[],set())
    diff=int(np.count_nonzero(f!=g)); assert diff==0
    assert all(q[k] for k in ('input_restored','ancilla_clean'))
    by[s]=dict(phase_mismatches=diff,removed_paid=p['paid_mean']-q['paid_mean'],reference=p,new=q)
    print(s,by[s],flush=True)
  out.write_text(json.dumps(dict(inputs_per_seed=N,old_sha256=hashlib.sha256(old.read_bytes()).hexdigest(),
    new_sha256=hashlib.sha256(new.read_bytes()).hexdigest(),checks=by),indent=2)+'\n')

if __name__=='__main__':
  p=argparse.ArgumentParser();p.add_argument('old',type=Path);p.add_argument('new',type=Path);p.add_argument('--out',type=Path,required=True);a=p.parse_args();main(a.old,a.new,a.out)
