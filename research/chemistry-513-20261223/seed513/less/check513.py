"""Independent address, tensor, and 31/5 ordering checks of a chemistry seed."""
from init513 import *
from collections import Counter

def canonical(cols):
    B=bs(cols)
    ordered=[]
    for j in sorted(B):
        v=B[j][0]
        for x in ordered:
            if (v>>(x.bit_length()-1))&1:v^=x
        ordered.append(v)
    return tuple(ordered)

def inspect(D):
    assert D['bank']==BANK and D['fix14_211']==fix14_211
    assert D['rows']==json.loads(json.dumps(rows))
    G=D['gates']
    P=D['P']
    assert rank(P)==len(P)==22
    assert all(not (p&v).bit_count()%2 for p in P for v in diffs)
    assert all(not (p&tensor(x,t)).bit_count()%2 for p in P for a,b,t in G for x in (a,b))
    assert len(G)==94 and rank([tensor(u,t)for a,b,t in G for u in (a,b)])==188
    assert all((pt2L7(x)&8)==0 for a,b,_ in G[:36]for x in (a,b))
    assert all((a&7)==0 for a,b,_ in G)
    assert sorted(D['original_order'])==list(range(94)) and D['original_order'][36:]==list(range(36,94))
    assert D['p1_211']==to_rows(p1_1219,211)
    assert D['p2_211']==to_rows(p2_1219,211)
    assert D['p3_211']==to_rows(p3_1219,211)
    assert len(D['x_s4'])==4
    xs={int(i):x for i,x in D['x_s4'].items()}
    def extend(v):
        return v|sum(((v&x).bit_count()&1)<<j for j,x in xs.items())
    assert [extend(x)for x in fix14_f8]==fix14_136
    mask=0; low=[0]*7;high=[]
    for cells in rows[:136]:
        high.append(sum(1<<a for a in cells.values()))
        for i,a in cells.items():
            mask|=1<<a
            if i:low[i-1]|=1<<a
    assert mask.bit_count()==1072
    def lift(z):
        return apply(high,extend(z))
    controls=[(lift(a)^apply(low,p),lift(b)^apply(low,q)) for a,b,(p,q,t)in zip(D['hu_f8'],D['hv_f8'],G)]
    for j,v in enumerate(data30):
        y=lift(D['coeff_H_f8'][j])^apply(low,(D['coeff_L']>>(7*j))&127)
        y^=XX(a&b for (a,b),(_,_,t)in zip(controls,G)if t>>j&1)
        assert y==v&mask
    f=fix14_f8+[1<<(132+j) for j in range(3)]
    pairs=[(a|(pt2L7(p)<<132),b|(pt2L7(q)<<132))for a,b,(p,q,t)in zip(D['hu_f8'],D['hv_f8'],G)]
    f+=[x for p in pairs[36:]for x in p]
    ann=orth(f,139)
    assert len(ann)>=4
    def proj(v):return sum(((v&q).bit_count()&1)<<i for i,q in enumerate(ann))
    A=[(proj(a),proj(b)) for a,b in pairs[:36]]
    count=[Counter({():1})]+[Counter()for _ in range(5)]
    for p in A:
        for k in reversed(range(5)):
            for B,z in count[k].items():
                count[k+1][canonical(B+p)]+=z
    hist=Counter()
    for B,z in count[5].items():
        hist[rank(f)+len(B)]+=z
    assert sum(hist.values())==376992 and min(hist)<=138
    rk=lambda pairs:rank(f+[v for p in pairs for v in p])
    before=rk([p for i,p in enumerate(pairs[:36])if D['original_order'][i]>=31])
    assert rk(pairs[31:36])==D['rk_r']<=138
    return dict(bank=BANK,seed=D['sd'],shuffle=D['sh'],address_count=mask.bit_count(),bits=30,
                ranks=hist,initial_rank=before,selected_rank=D['rk_r'],ann_dimension=len(ann))

if __name__=='__main__':
    print(json.dumps(inspect(json.loads((SCR/f'bank{BANK}.json').read_text()))))
