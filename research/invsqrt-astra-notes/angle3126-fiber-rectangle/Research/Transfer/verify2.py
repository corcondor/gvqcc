"""Relate the W31 limited test and a 47-dimensional prefix to Bank 2."""
from two import prep2
from entry import apply, bs, express, dot, rx, mx, C, high, rank
from pathlib import Path
import json
from hashlib import sha256
here=Path(__file__).resolve().parent
def test():
    p,_,_=prep2(2)
    s=json.loads((here/'k2.json').read_text())
    d=json.loads((here/'../Bank2/checks/parameter2.json').read_text())
    assert sha256(Path('parent/angle_k_2.kmb').read_bytes()).hexdigest()==d['parent']
    assert d['H']==p.HH and d['W']==s['values'] and p.I==d['I'] and p.ex==d['ex']
    assert d['ID']==p.hi and d['Q']==p.t and d['M']==[list(m[-2:]) for m in p.M]
    assert d['low']==[rx(t,0)|sum((rx(t,a)&C)<<(77+76*j)for j,a in enumerate(p.ex))for t in p.G]
    assert d['S']==p.S and d['g0']==p.g and d['loss']==p.loss and d['tail']==p.U
    assert d['pure']==[i for i in p.U if all(not ((rx(p.M[i][3],0)^rx(p.M[i][3],x))&C)for x in p.good)]
    assert d['g']==s['g'] and d['h']==s['h']
    states=[[] for _ in range(76)]
    for part,subset in enumerate(p.parts):
        for row in (here/f'd2_{part}.out').read_text().splitlines():
            i,v=map(int,row.split())
            if v: states[subset[i]].append(apply(p.n,v))
    assert list(map(sorted,states))==list(map(sorted,d['labels']))
    L={int(i):k for i,k in s['assignment'].items()}
    assert sorted(L)==d['targets'] and all(a in states[y] for y,a in L.items())
    assert s['sequence']==s['deep'][:11]
    B=bs(p.HH)
    seq=[high(h)for h in p.HH[:20]]
    for i,(u,v,z)in enumerate(s['deep']):
        assert max(u,v)<1<<len(seq)
        a,b=apply(seq,u),apply(seq,v)
        if i==11:
            assert rx(a,0)==s['g'] and a&b==high(s['g']&s['h'])
            b ^= mx[p.b]
        seq.append(a&b)
        assert rx(seq[-1],0)==z
    assert [rx(t,0)for t in seq[:31]]==d['W']
    assert rank(seq)==len(seq)==rank([rx(t,0)for t in seq])==47
    for t in seq:
        e=express(B,rx(t,0))
        assert rx(t,p.b)==((rx(t,0)&C)^sum(dot(e,l)<<y for y,l in L.items()))
    idle=sorted(y for y in L if all(((rx(t,p.b)^rx(t,0))>>y)&1==0 for t in seq))
    assert idle==[1,20,23,60,70]
    return dict(bank=2,seed=s['seed'],kernel=31,constructed=len(seq),labels=sum(map(len,states)),inactive=idle,complete=False)
if __name__=='__main__':
    if not __debug__:raise RuntimeError("Run without -O")
    print(json.dumps(test(),indent=2))
