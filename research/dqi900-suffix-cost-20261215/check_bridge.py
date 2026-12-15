"""A 14-wire, 16-product exact schedule for the exceptional GF64 chart.
Uses check_last.py, check_projection.py, check_penultimate.py, check_suffix.py.
This certificate excludes the 12 spectator variables, certified separately.
"""
from itertools import combinations_with_replacement
from check_last import TEMPLATE, ONES, charts, inputs, output, rank, linear, products, basis, phase, reduce_mod
from check_penultimate import controls
from check_suffix import solve
chart=(15,40,61,27,43,54)
order=[linear(chart,x) for x in range(64)]
values=[sum(((v>>x)&1)<<i for i,x in enumerate(order)) for v in inputs + TEMPLATE]+[ONES]
def val(w):return linear(values,w)
ALL=(1<<22)-1
T=[solve(basis(values),v)&ALL for v in output]
last,previous=17,16941
sequence=[0,1,2,5,7,9,10,4,6,3,8,13,14,12,15,11]
columns=[8,32,64,2,4,1,17,260,148,564]  # from physical n to logical parent m
tail=[4108,15405,13384,323,16941,17]
delayed=[2149,4108]
def span(V):return [x for x,p in basis(V).values()]
def required(mask):
    future=[k for j,ab in enumerate(controls) if not (mask>>(j+6))&1 for k in ab]
    return span([x&mask for x in T+[last,previous]+future])
def audit():
    assert __debug__ and chart in charts() and len(set(order))==64
    assert rank(columns)==10 and [i for i,t in enumerate(columns) if t&512]==[9]
    assert sorted(linear(columns,x)for x in range(1024))==list(range(1024))
    assert rank(values)==23 and all(v^val(k) in (0,ONES)for k,v in zip(T,output))
    rows=[]
    mask=63;live=required(mask);events=[];n=0
    for j in sequence:
        a,b=controls[j]
        z=1<<(j+6)
        assert not (mask&z or (a|b)&~mask)
        offset=ONES if j==11 else 0
        assert (val(a)^offset)&(val(b)^offset)==val(z)
        available=required(mask)+(delayed if j==11 else [])
        assert rank(available)==len(live)==rank(available+live)
        mask|=z
        after=required(mask)
        f=next(x for x in after if x&z)
        H=[x^f if x&z else x for x in after if x!=f]
        keep=span(H+[a,b]+(delayed if j==11 else []))
        pre=keep+[f^z];post=keep+[f]
        assert rank(pre+live)==rank(pre)==len(live)
        assert rank(post)==len(post)<=14
        if j==15:after+=delayed
        if j==11:after=T
        if j==11:drop=tail[:]
        elif j==15:drop=[]
        else:
            drop=[]
            for h in post:
                t=reduce_mod(h,basis(after+drop))
                if t:drop.append(t)
        assert rank(after+drop+post)==len(post)==len(after)+len(drop)
        assert rank(after+drop)==len(post)
        rows.append((j,pre,post,after,drop))
        for i,w in enumerate(drop):
            L=after+drop[i+1:]
            f0=val(w)^linear(phase,columns[n])
            pair=products([ONES]+list(map(val,L)))
            solution=solve(basis(pair),f0)
            assert solution!=None and linear(pair,solution)==f0
            events.append((j,w,columns[n],len(L),rank(pair),solution))
            n+=1
        live=after
    assert n==10 and live==T and mask==ALL
    assert [x[1] for x in events]==[4,37,620,1125]+tail
    # Test the fourth obstruction and the changed phase cut using its dual vector.
    witness=0xbd6005f661c4cb8c
    L=[ONES]+output+list(map(val,[17,16941,323]))
    A=products(L)+phase
    assert rank(A)==62 and all((v&witness).bit_count()%2==0 for v in A)
    assert (val(15405)&witness).bit_count()%2==1
    assert 15405^2149==13384
    assert (val(2149)&witness).bit_count()%2==1
    assert rank(products(L+[val(13384)])+phase)==64
    return rows,events
if __name__=='__main__':
    rows,events=audit()
    print('products',len(rows),'peak',max(len(v[2])for v in rows),'measurements',len(events))
    print('event - product, mask, column, remaining rank, correction rank, quadratic solution')
    for e in events:print(*e[:-1],hex(e[-1]))
