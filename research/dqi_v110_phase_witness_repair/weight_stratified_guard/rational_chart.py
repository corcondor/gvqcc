"""Test candidate low-cost rational charts on independent held-out legal lanes."""
import argparse,hashlib,json
from pathlib import Path
import numpy as np
import kickmix as km
from adjoint_native import execute,v
from bridge import H, bm, conv, fir, pmod, mul, inv

def residue_inverse_R(R,k):
    f=[mul(c,inv(836)) for c in (1,418,836)]
    a,b=pmod(R,f)
    denom=mul(a,a)^mul(f[1],mul(a,b))^mul(f[0],mul(b,b))
    den=inv(denom)
    u=mul(a^mul(f[1],b),den);w=mul(b,den)
    out=pmod(conv([mul(u,u),0,mul(w,w)],pmod(R,k)),k)
    assert pmod(conv(out,R),k)==[1,0,0,0]
    return out

def bits(word):
    return sum(int(x)<<(12*i) for i,x in enumerate(word))

def solve(train,test):
    piv={}
    bad=0
    def eliminate(x,y):
        while x:
            i=x.bit_length()-1
            if i not in piv:break
            a,b=piv[i];x^=a;y^=b
        return x,y
    for f,t in train:
        x,y=eliminate(f,t)
        if x:piv[x.bit_length()-1]=(x,y)
        else:bad+=int(y!=0)
    checks=[eliminate(x,z) for x,z in test]
    return dict(rank=len(piv),train_conflicts=bad,heldout_cases=len(checks),
        heldout_outside_training_span=sum(bool(x) for x,y in checks),
        heldout_exact=sum(not x and not y for x,y in checks))

def run(path,seed,n):
    sp=v.ProblemSpecDQI.benchmark_instance();tb=v.FieldTables(km.GF2Field(12))
    S,e,p=v.sample_shots(sp,tb,np.random.default_rng(seed),n,np.eye(36)[17])
    s=v.to_bits(S,12); e=v.to_bits(e,12)
    replay=execute(path,s,[('random',seed+1,e,p)],(3131123,))['random']
    assert replay[0]['guard'].all()
    y=replay[-1]['syndrome']^s
    D=(y.reshape(70,12,n)*(1<<np.arange(12))[None,:,None]).sum(axis=1).T
    k=[mul(c,inv(H[0])) for c in H[::-1]]
    columns={t:[] for t in ('seed_from_S','numerator_from_A','rational_residue','affine_rational','augmented_rational')}
    for sw,dw in zip(S,D,strict=True):
        sw=list(map(int,sw));dw=list(map(int,dw))
        assert any(dw) and not any(fir(H,dw))
        R=bm(sw)[::-1];assert len(R)==18
        A=conv(R,sw)[:17]; Ra=pmod(R,k); Aa=pmod(A,k)
        T=pmod(conv(Aa,residue_inverse_R(R,k)),k)
        U=conv(H[::-1],dw)[:4]
        target=bits(U)
        xs=(bits(sw[:4]),bits(Aa),bits(T),bits(T)^ (1<<48), bits(T)+(bits(Ra)<<48))
        for t,x in zip(columns,xs):columns[t].append((x,target))
    results={t:solve(r[:n//2],r[n//2:]) for t,r in columns.items()}
    with path.open('rb') as f: sha=hashlib.file_digest(f,'sha256').hexdigest()
    return dict(scope='native values paired with exact classical features; no circuit edits',seed=seed,sha256=sha,rows=results)
if __name__=='__main__':
    r=argparse.ArgumentParser();r.add_argument('kmb',type=Path);r.add_argument('--seed',type=int,default=202611290526);r.add_argument('--shots',type=int,default=256);a=r.parse_args()
    print(json.dumps(run(a.kmb,a.seed,a.shots),indent=2))
