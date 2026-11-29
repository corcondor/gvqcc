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
    W=[17]
    n=128
    seed=202611290220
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
            z=sim.read_across_shots(sr)
            wt=(1<<np.arange(12))[None,:,None]
            source=(a.reshape(70,12,n)*wt).sum(axis=1)
            received=(z.reshape(70,12,n)*wt).sum(axis=1)
            ev=(z!=a).any(axis=0)|sim.read_across_shots(ar).any(axis=0)
            ep=sim.read_phase_flipped_across_shots()^h
            me=(sim.read_across_shots(er)!=b).any(axis=0)
            for i,w in enumerate(ws):
                j=slice(n*i,n*(i+1));x,y,z=ev[j],ep[j],me[j]
                rows.append(dict(w=w,n=n,weight_mass=float(p[w]),value=int(x.sum()),
                    mask=int(z.sum()),raw_phase=int(y.sum()),phase_only=int((y&~x&~z).sum()),union=int((x|y|z).sum())))
                masks.append(np.packbits(x|y|z).tobytes())
    # Test the frozen polynomial learned on archived cases, not fitted to
    # the new draws. Only publish counts, never the test word arrays.
    h=[480,0,120,0,1]
    def f(x):
        y=np.zeros_like(x[:66])
        for j,c in enumerate(h):
            if c:
                z=x[j:j+66]
                y^=np.where(z,tables.antilog[(tables.log[z]+tables.log[c])%tables.order],0)
        return y
    eq=(f(source)==f(received)).all(axis=0)
    # On legal weight 17, an injective filter with 66 observed moments
    # suffices to recover via the locator recurrence. No known-input
    # data enters the filter itself; here it only checks its output.
    coeff_roots=np.zeros(4095,dtype=np.int64)
    for j,c in enumerate(h):
        if c:coeff_roots^=tables.antilog[(tables.log[c]+j*np.arange(4095))%4095]
    def rank_words(x):
        piv={}
        for j in range(x.shape[1]):
            v=sum(int(z)<<(12*k) for k,z in enumerate(x[:,j]))
            while v:
                i=v.bit_length()-1
                if i not in piv:piv[i]=v;break
                v^=piv[i]
        return len(piv)
    residual=source^received
    first=residual[:4]
    return dict(bits_rank_first_four_residual_words=rank_words(first),
                bits_rank_each_half=[rank_words(first[::2]),rank_words(first[1::2])],
                all_70_word_residuals_nonzero=int((residual!=0).all(axis=0).sum()),
                frozen_annihilator=h,filtered_word_equality_lanes=int(eq.sum()),
                nonzero_field_roots=int(np.count_nonzero(coeff_roots==0)),
                seed=seed,shots_per_weight=n,sha256=hashlib.file_digest(path.open("rb"),"sha256").hexdigest(),
                lane_error_mask_digest=hashlib.sha256(b"".join(masks)).hexdigest(),rows=rows)
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("kmb",type=Path);a=p.parse_args()
    print(json.dumps(run(a.kmb),indent=2))
