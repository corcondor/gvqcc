"""Relaxed two-wire routing obstruction and exact arithmetic reachability."""
from scans import *
from bench import red
import subprocess
def run():
    M=target()
    O=tuple(sum((int(x[k])>>j&1)<<(i+11*(k-1))for i,x in enumerate(M) for k in (1,2) if k<len(x)) for j in (0,1))
    Bs=families()
    Z0={rref(b+(prod(a,c),)) for b in Bs for a,c in combinations(span(b),2)}-Bs.keys()
    sets0=all6()
    Vs=sorted(set(Bs)|sets0)
    inp=' '.join(map(str,O))+'\n'
    for V in Vs:
        m=sorted(tolev(w) for w in span(V)[1:])
        inp+=' '.join(map(str,[len(m)]+m))+'\n'
    out=subprocess.check_output(['./fastlow'],input=inp.encode()).decode().splitlines()
    assert len(out)==len(Vs)
    valid=[];table=[]
    for v,row in zip(Vs,out):
        hit,*visits=map(int,row.split())
        if hit:valid.append(v)
        table.append(dict(V=v,actual_generator=v in Bs or v in Z0,contains_q9=60 in span(v),low_map_feasible=hit,nodes=visits))
    for v in [F,G,(512,*A0)]:assert (v in valid)==(check3(v,M)[1]!=None)
    print('two products',len(Bs),'one more arbitrary direction',len(sets0),'one more product',len(Z0))
    print('pass',len(valid),'including q9',sum(60 in span(v) for v in valid),'outside q9',sum(60 not in span(v) for v in valid))
    print('reachable',len(set(valid)&(Bs.keys()|Z0)))
    print('novel',[(v,v in Z0) for v in valid if 60 not in span(v)])
    Path('codes.json').write_text(json.dumps(dict(inputs=sym.N,Meval=M,targets=O,states=table),indent=1)+'\n')
if __name__=='__main__':
    from pathlib import Path
    run()
