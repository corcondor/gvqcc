#!/usr/bin/env python3
"""Native KickMix replay of matched raw-S fixed-profile fixtures."""
import hashlib,json,sys,time
import importlib.metadata as md
from pathlib import Path
import numpy as np
import kickmix as km
def run(path,fixture,seed):
    with open(fixture,'rb') as f:
        q,b,n=map(int,np.fromfile(f,dtype='<u8',count=3));data=np.fromfile(f,dtype=np.uint8).reshape(q+b+1,n//8)
    arr=np.unpackbits(data,axis=1,bitorder='little').astype(np.bool_);c=km.Circuit.from_file(path,format='kmb');assert (c.num_qubits,c.num_bits)==(q,b)
    s=km.Simulator(batch_size=n,debug_print=False,counting_operations=True,seed=seed);s.use_same_registers_as(c)
    qu=km.array([km.q(i) for i in range(q)]);bi=km.array([km.b(i) for i in range(b)])
    s.write_across_shots(qu,arr[:q]);s.write_across_shots(bi,arr[q:q+b]);t=time.monotonic();s.do(c)
    out=s.read_across_shots(qu);bo=s.read_across_shots(bi);phase=s.read_phase_flipped_across_shots();errs=[int(np.count_nonzero(np.any(out[:840]^arr[:840],axis=0))),int(np.count_nonzero(np.any(out[840:],axis=0))),int(np.count_nonzero(np.any(bo[:49140]^arr[q:q+49140],axis=0))),int(np.count_nonzero(np.any(bo[49140:],axis=0))),int(np.count_nonzero(phase^arr[-1]))];stats=s.operation_statistics()
    return dict(file=str(path),sha256=hashlib.file_digest(open(path,'rb'),'sha256').hexdigest(),kickmix_version=md.version('kickmix'),checks=n,seed=seed,errors=errs,seconds=time.monotonic()-t,mean_paid=stats.num_toffoli_like/n,means={str(k):float(v)/n for k,v in stats.items()})
if __name__=='__main__':
    r=run(sys.argv[1],sys.argv[2],int(sys.argv[3]));print(json.dumps(r));assert not any(r['errors'])
