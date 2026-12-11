"""One-pass phase scan, ordinary polynomial coefficients D*,V with V(x)=x^2 e.
No direct syndrome conversion here. HMR is followed by an exact sign correction.
"""
import sys
sys.dont_write_bytecode=True
import phase as p
from phase import m,inverse,bits,LG,prod,cc,X
from pathlib import Path
import json,time
HERE=Path(__file__).resolve().parent
def build():
    st=time.monotonic()
    # Neither evaluation requires a derivative; a standard subspace basis
    # can be used for both. Its i-th factor is constant on 2^i-element blocks.
    p.lambdas=[prod(range(1<<i)) for i in range(6)]
    p.F=[1<<i for i in range(12)]
    p.fi=p.coords(p.F)
    p.scalar.cache_clear()
    wr=p.Writer()
    pre=p.prelude();wr.emit(pre)
    flip=[X(i) for i in range(12)]
    ladder=[cc(0,1,840)]+[cc(839+i,1+i,840+i) for i in range(1,11)]
    cleanup=[]
    for _,u,v,r in reversed(ladder):
        cleanup.extend([(80,r,49140),(160,u,v,49140)])
    def walk(k,start,end):
        last=0;stride=1<<k
        for x in range(start,end,stride):
            wr.emit(p.step(k,x^last));last=x
            if k:walk(k-1,x,x+stride)
            elif x:
                wr.emit(flip);wr.emit(ladder)
                r=inverse(m(x,x));offset=12*LG[x]
                wr.emit((160,850,420+i,offset+j) for i,j in p.scalar(r))
                wr.emit(cleanup);wr.emit(flip)
        wr.emit(p.step(k,last))
    walk(5,0,4096)
    wr.emit(pre[::-1]);wr.emit([(64,49140)])
    info=wr.finish(HERE/'low.kmb',851,49141)
    info['counts']['HMR']=wr.cols[1].count(80)
    info['counts']['BIT_STORE0']=wr.cols[1].count(64)
    assert info['paid']==info['counts']['HMR']==45045
    assert sum(info['counts'].values())==info['ops']
    print('build',time.monotonic()-st,info,flush=True)
    (HERE/'low_build.json').write_text(json.dumps(info,indent=2)+'\n')
if __name__=='__main__':build()
