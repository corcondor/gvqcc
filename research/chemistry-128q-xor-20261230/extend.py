"""Solve all rank-one survivors. Quotient by constant shifts of B."""
from words import *
import json
def investigate(g,w,d,a):
    n=len(g)
    K=kernel(d+[x&app(d,a)for x in g])
    assert len(K)<17
    out=[]
    for j in range(1,1<<len(K)):
        m=app(K,j)
        c=m&((1<<30)-1)
        b=m>>30
        if b&1:continue
        B=app(g,b)
        assert app(d,c)==B&app(d,a)
        terms=g+[B&x for x in g]
        A=basis(terms)
        r,z=reduce2(A,(B&app(w,a))^app(w,c))
        if r:out.append(dict(weight=B.bit_count(),consistent=False));continue
        mask=(1<<n)-1
        tgt=z&mask
        assert (B&(app(w,a)^app(g,z>>n)))==app(w,c)^app(g,tgt)
        # Direction-independent residues after adding an arbitrary known A.
        L=basis([b]+[t&mask for t in kernel(terms)])
        rem=reduce2(L,tgt)[0]
        out.append(dict(weight=B.bit_count(),consistent=True,b=hex(b),c=hex(c),dim=len(L),residue=hex(rem),A=hex(z>>n)))
    return out
if __name__=='__main__':
    docs=json.loads(Path(sys.argv[2]).read_text())
    out=[]
    for row in docs:
        if not row['survivors']:continue
        g,w,d=load(sys.argv[1],row['bank'])
        for a,b,r in row['survivors']:
            if b:raise ValueError('rank two case requires direct solve')
            ext=investigate(g,w,d,a)
            out.append(dict(bank=row['bank'],a=hex(a),tests=ext))
    for item in out:
        for t in item['tests']:
            if t['consistent'] and (t['dim']!=1 or t['residue']!='0x0' or t['c']!='0x0'):
                raise ValueError('nontrivial product needs further analysis')
    print(json.dumps(out,indent=2))
