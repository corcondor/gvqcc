"""Packed KickMix diagnostic for genuinely random low error weights."""
import argparse
import hashlib
import json
import mmap
import tempfile
from pathlib import Path
from importlib.metadata import version
import numpy as np
import kickmix as km
from full_check import chunks,header,v

def run(path):
    assert version("kickmix")=="1.0.0"
    spec=v.ProblemSpecDQI.benchmark_instance()
    p=v.optimal_dqi_weights(spec.m,spec.max_errors,spec.degree,spec.r)**2
    tables=v.FieldTables(km.GF2Field(spec.degree))
    W=list(range(1,26))
    n=64
    seed=202611290219
    pre=[]
    for w in W:
        s,e,h=v.sample_shots(spec,tables,np.random.default_rng(np.random.SeedSequence([seed,w])),n,np.eye(36)[w])
        pre.append((w,v.to_bits(s,spec.degree),v.to_bits(e,spec.degree),h))
    with path.open("rb") as f,mmap.mmap(f.fileno(),0,access=mmap.ACCESS_READ) as mm,tempfile.TemporaryDirectory() as td:
        Q,B,named,regs,ps=header(mm)
        ss=[x-(1<<31) for i in range(70) for x in named["S"+str(i)]]
        ee=[x for i in range(4095) for x in named["E"+str(i)]]
        sr=km.array([km.q(i) for i in ss]);er=km.array([km.b(i) for i in ee]);ar=km.array([km.q(i) for i in sorted(set(range(Q))-set(ss))])
        sims=[]
        for piece in chunks(mm,Q,B,named,regs,ps,Path(td)/"part.kmb"):
            c=km.Circuit.from_file(str(piece))
            if not sims:
                for i in range(0,len(pre),8):
                    block=pre[i:i+8]
                    ws,As,Bs,Ps=zip(*block)
                    a=np.concatenate(As,axis=1);b=np.concatenate(Bs,axis=1);ph=np.concatenate(Ps)
                    sim=km.Simulator(batch_size=len(ph),seed=seed+i,debug_print=False)
                    sim.use_same_registers_as(c);sim.write_across_shots(sr,a);sim.write_across_shots(er,b)
                    sims.append((ws,sim,a,b,ph))
            for _,sim,*_ in sims:sim.do(c)
            del c
        rows=[]; masks=[]
        for ws,sim,a,b,h in sims:
            ev=(sim.read_across_shots(sr)!=a).any(axis=0)|sim.read_across_shots(ar).any(axis=0)
            ep=sim.read_phase_flipped_across_shots()^h
            me=(sim.read_across_shots(er)!=b).any(axis=0)
            for i,w in enumerate(ws):
                j=slice(n*i,n*(i+1));x,y,z=ev[j],ep[j],me[j]
                rows.append(dict(w=w,n=n,weight_mass=float(p[w]),value=int(x.sum()),
                    mask=int(z.sum()),raw_phase=int(y.sum()),phase_only=int((y&~x&~z).sum()),union=int((x|y|z).sum())))
                masks.append(np.packbits(x|y|z).tobytes())
    return dict(seed=seed,shots_per_weight=n,sha256=hashlib.file_digest(path.open("rb"),"sha256").hexdigest(),
                lane_error_mask_digest=hashlib.sha256(b"".join(masks)).hexdigest(),rows=rows)
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("kmb",type=Path);a=p.parse_args()
    print(json.dumps(run(a.kmb),indent=2))
