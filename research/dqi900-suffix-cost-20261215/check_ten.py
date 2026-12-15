"""Check width, overwrite, data, and measurement phase for ten inverse windows and one with a different final bit.
Needs the public check_last, check_projection, check_suffix and check_penultimate.
"""
from itertools import combinations_with_replacement
from check_last import TEMPLATE, ONES, rank, linear, products, basis,reduce_mod,inputs
from check_penultimate import controls
from check_suffix import solve
A=[57,39,56,6,5,15]
B=[0x9b89d2450d61c94,0x828b497cf2cde706,0x2681f97c9e3eae4,0x397de0d925c4de0c,0x12c7550581c856fa,0x41eed0dbd695dc8,0x55aaaa55aa5555aa,0x6de73bba4acb0e]
Z=[0xf00ff00f0ff00ff0,0xaaaa55555555aaaa,0x6996966969969668,0xaaaa5555aaaa5554,0x9999666666669998,0xc3433c1c2c38c7c2,0xf00f0ff00ff0f00e,0x33b3ccec2337c8cc]
cols=[4,8,16,32,64,1,229,2]
E=[1801,16933]
sequence=[0,1,2,5,7,9,10,4,6,3,8,11,12,13,14]
def delete(x):
    assert not x&1<<17
    return (x&((1<<17)-1))|((x>>18)<<17)
U=[(delete(a),delete(b))for j,(a,b)in enumerate(controls)if j!=11]
Y=inputs+TEMPLATE[:11]+TEMPLATE[12:]
V=[sum(((v>>linear(A,j))&1)<<j for j in range(64))for v in Y]
def val(x):return linear(V,x)
T=[solve(basis(V+[ONES]),v)&((1<<21)-1) for v in B]
def plus(L):return [x for x,m in basis(L).values()]
def required(mask):
    return plus([x&mask for x in T+E+[u for k,p in enumerate(U)if not mask>>(k+6)&1 for u in p]])
def audit(extra=False):
    columns = [4,8,16,32,64,1,2,231] if extra else cols
    assert __debug__ and rank(columns)==8
    assert all(bool(m&128)==bool(j==(7 if extra else 6))for j,m in enumerate(columns))
    assert rank(V+[ONES])==22 and all(v^val(t) in(0,ONES) for t,v in zip(T,B))
    rows=[];events=[];mask=63;L=required(mask)
    for j in sequence:
        a,b=U[j];bit=1<<(j+6)
        assert not (mask&bit or (a|b)&~mask)
        assert val(a)&val(b)==val(bit)
        mask|=bit
        N=required(mask)
        f=next(v for v in N if v&bit)
        keep=plus([x^f if x&bit else x for x in N if x!=f]+[a,b])
        pre=keep+[f^bit];post=keep+[f]
        assert rank(pre)==len(L)==rank(pre+L)
        assert rank(post)==len(post)<=14
        if j==14:
            N=T
            drop=[12800,6440,1801,16933] if extra else [12800,6440,16933,1801]
        else:
            drop=[]
            for h in post:
                if (x:=reduce_mod(h,basis(N+drop))):drop.append(x)
        assert rank(post+N+drop)==len(post)==len(N)+len(drop)==rank(N+drop)
        rows.append((j,pre,post,N,drop));L=N
        for i,w in enumerate(drop):
            after=N+drop[i+1:]
            quads=products([ONES]+list(map(val,after)))
            column=columns[len(events)]
            f=val(w)^linear(Z,column)
            terms=solve(basis(quads),f)
            assert terms!=None and linear(quads,terms)==f
            events.append((j,w,column,len(after),rank(quads),terms))
    assert len(events)==8 and L==T
    assert [e[1]for e in events]==[4,37,2157,805,12800,6440]+([1801,16933] if extra else [16933,1801])
    return rows,events
if __name__=='__main__':
    for extra in (False, True):
        rows,events=audit(extra)
        print('CCX',len(rows),'peak',max(len(r[2]) for r in rows),'HMR',len(events))
        for e in events:print(*e[:-1],hex(e[-1]))
