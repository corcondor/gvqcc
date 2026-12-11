"""CPU experiment using unmodified verifier sampler and expected phases.
No circuit, simulator, official salts or score. Run with python official_panel.py.
"""
import hashlib
import sys
import numpy as np
from audit import *
sys.path[:0]=['../inputs/runtime_native','../inputs/official_verifiers/dqi']
import verify_submission_dqi as vd
import kickmix as km

def trace(z):
    a=0
    for _ in range(12):
        a^=z
        z=m(z,z)
    assert a<2
    return a

def dual_map():
    tr=[trace(i) for i in range(4096)]
    res=[None]*4096
    for z in range(4096):
        word=sum(tr[m(z,1<<i)]<<i for i in range(12))
        assert res[word] is None
        res[word]=z
    return tr,res

def sha(mod):
    return hashlib.sha256(Path(mod.__file__).read_bytes()).hexdigest()

def run():
    spec=vd.ProblemSpecDQI.benchmark_instance()
    tables=vd.FieldTables(km.GF2Field(12))
    assert tables.antilog.tolist()==EX[:4095]
    n=1024
    seed=20261212
    rng=np.random.default_rng(seed)
    w=vd.optimal_dqi_weights(4095,35,12,2016)**2
    # Vectorization for polynomial evaluation and binary-linear mask conversion.
    ex,lg=np.array(EX),np.array(LG)
    def mul(a,b):
        return np.where((a==0)|(b==0),0,ex[lg[a]+lg[b]])
    tr,dual=dual_map()
    tr=np.array(tr)
    dual=np.array(dual)
    # 70 nonzero anchors in integer order, covering all 69 active zeros of U.
    nodes=list(range(1,71))
    H=prod(nodes)
    L=[]
    for x in nodes:
        p=divide(H,x)
        c=inverse(m(x,value(p,x)))
        L.append([m(c,a) for a in p])
    L=np.array(L)
    pos=np.array([LG[x] for x in nodes])
    stats=Counter()
    calls=[]
    for block in range(n//256):
        S,M,Y=vd.sample_shots(spec,tables,rng,256,w)
        coeff=np.bitwise_xor.reduce(mul(dual[M[:,pos]][:,:,None],L[None,:,:]),axis=1)
        baseline=np.bitwise_xor.reduce(tr[mul(coeff,S)],axis=1)
        for si,mask,phase_true,g,flip in zip(S,M,Y,coeff.tolist(),baseline.tolist()):
            s=si.tolist()
            D,N,c=decode(s,32)
            calls.append(c)
            # Only S and public mask enter recovery. Find roots by explicit evaluation.
            a=0
            for b in reversed(D): a=mul(a,ex[:4095])^b
            xs=ex[np.flatnonzero(a==0)].tolist()
            assert len(xs)==len(D)-1
            post=amplitudes(D,N,U,xs)
            # Auxiliary validation from original moments, not used in the corrected phase.
            e=amplitudes(D,transform(s,D),[1],xs)
            assert moments(xs,e)==s
            assert post==[z if x>=70 else 0 for x,z in zip(xs,e)]
            public=[int(mask[LG[x]]) for x in xs]
            assert phase(public,e)==int(phase_true)
            raw=phase(public,post)
            corrected=flip
            for x,z,word in zip(xs,post,public):
                adjusted=int(dual[word])^m(x,value(g,x))
                if x<=70: assert adjusted==0
                corrected^=int(tr[m(z,adjusted)])
            stats.update(n=1,anchor_hits=int(any(x<70 for x in xs)),
                         exact_locator_and_NU=1,
                         phase_errors_without_compensation=int(raw!=phase_true),
                         phase_errors_with_compensation=int(corrected!=phase_true))
    out={'scope':'Classical CPU only. Verifier sampling, fixed seed, no circuit execution or score.',
         'seed':seed,'batch':256,'verifier_sha256':sha(vd),'kickmix_sha256':sha(km),
         'panel':stats,'leaf32_mean':{k:mean(c.get(k,0) for c in calls) for k in calls[0]}}
    print(json.dumps(out,indent=2))
if __name__=='__main__': run()
