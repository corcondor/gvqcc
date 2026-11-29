"""Native #385 diagnostics for 15/17 and sampled live wire representations."""
import hashlib
import json
import mmap
from pathlib import Path
import tempfile
import numpy as np
import kickmix as km
from importlib.metadata import version
from full_check import chunks,header,v
from bridge import H,H15,bridge,filtered_locator,bm,fir,conv

def run(path):
    assert version('kickmix')=='1.0.0'
    spec=v.ProblemSpecDQI.benchmark_instance()
    tables=v.FieldTables(km.GF2Field(spec.degree))
    n,seed=128,202611290325
    weights=(15,17,18)
    panels=[v.sample_shots(spec,tables,np.random.default_rng(np.random.SeedSequence([seed,w])),n,np.eye(36)[w]) for w in weights]
    source_words=np.concatenate([np.asarray(s).T for s,e,p in panels],axis=1)
    a=np.concatenate([v.to_bits(s,12) for s,e,p in panels],axis=1)
    b=np.concatenate([v.to_bits(e,12) for s,e,p in panels],axis=1)
    wt=(1<<np.arange(12))[None,:,None]
    assert np.array_equal(source_words,(a.reshape(70,12,-1)*wt).sum(axis=1))
    ph=np.concatenate([p for s,e,p in panels])
    with path.open('rb') as f,mmap.mmap(f.fileno(),0,access=mmap.ACCESS_READ) as mm,tempfile.TemporaryDirectory() as td:
        Q,B,named,regs,ps=header(mm)
        ss=[x-(1<<31) for i in range(70) for x in named['S'+str(i)]]
        ee=[x for i in range(4095) for x in named['E'+str(i)]]
        sr=km.array([km.q(i) for i in ss]);er=km.array([km.b(i) for i in ee])
        qr=km.array([km.q(i) for i in range(Q)])
        ar=km.array([km.q(i) for i in sorted(set(range(Q))-set(ss))])
        block=8_000_000
        cuts=(822_100_000,827_000_000,841_000_000,853_000_000,860_000_000,867_974_972)
        bounds=sorted(set(range(block,ps[1][1],block))|set(cuts)|{ps[1][1]})
        sims=[];snapshots=[]
        for off,piece in zip(bounds,chunks(mm,Q,B,named,regs,ps,Path(td)/'part.kmb',block=block,cuts=cuts),strict=True):
            c=km.Circuit.from_file(str(piece))
            if not sims:
                for i in range(len(weights)):
                    j=slice(n*i,n*(i+1))
                    sim=km.Simulator(batch_size=n,seed=seed+i,debug_print=False)
                    sim.use_same_registers_as(c);sim.write_across_shots(sr,a[:,j]);sim.write_across_shots(er,b[:,j])
                    sims.append(sim)
            for sim in sims:sim.do(c)
            snapshots.append((off,np.packbits(sims[1].read_across_shots(qr),axis=1).copy()))
            del c
        rows=[];matches=[]
        for i,(w,sim) in enumerate(zip(weights,sims,strict=True)):
            j=slice(n*i,n*(i+1))
            recv=(sim.read_across_shots(sr).reshape(70,12,n)*wt).sum(axis=1)
            score=[]
            h=H15 if w==15 else H
            expected=source_words[:,j]
            locators=[]
            for x,y in zip(expected.T,recv.T,strict=True):
                x,y=list(map(int,x)),list(map(int,y))
                delta=[u^v for u,v in zip(x,y,strict=True)]
                p=bm(x)
                locators.append(p)
                filtered=not any(fir(h,delta))
                pshort=filtered_locator(y,h,w) if filtered else None
                score.append((x!=y,filtered,pshort==p,w==17 and filtered and bridge(pshort,y)==delta))
            z=np.asarray(score,dtype=np.int64).sum(axis=0)
            rows.append(dict(weight=w,shots=n,value_errors=int(z[0]),frozen_filter_matches=int(z[1]),short_locator_matches=int(z[2]),full_quartic_bridge_matches=int(z[3]),
                raw_phase=int(np.count_nonzero(sim.read_phase_flipped_across_shots()^ph[j])),
                dirty=int(np.count_nonzero(sim.read_across_shots(ar).any(axis=0))),
                mask_errors=int(np.count_nonzero((sim.read_across_shots(er)!=b[:,j]).any(axis=0)))))
            if w!=17: continue
            def signatures(words):
                a=np.asarray(words,dtype=np.int64).T
                return [r.tobytes() for r in np.packbits(((a[:,None,:]>>np.arange(12)[None,:,None])&1).reshape(-1,n),axis=1)
                        if np.any(r) and not np.all(r==255)]
            patterns=dict(P=signatures(locators),PH=signatures([conv(p,H) for p in locators]),received_prefix_21=signatures(recv[:21].T))
            for cut,obs in snapshots:
                live={u.tobytes() for u in obs}
                match={name:sum(s in live for s in vals) for name,vals in patterns.items()}
                if any(match.values()): matches.append(dict(cut=cut,**match))
    with path.open('rb') as f: sha=hashlib.file_digest(f,'sha256').hexdigest()
    return dict(scope="unchanged native full tape; correction oracle is classical, not a unitary splice",
        sha256=sha,seed=seed,rows=rows,snapshots=len(bounds),matching_cut_counts=matches,
        live_test="exact unencoded individual bit signatures across 128 lanes; permutations allowed; no encoding/scaling searched")
if __name__=='__main__':
    import sys
    print(json.dumps(run(Path(sys.argv[1])),indent=2))
