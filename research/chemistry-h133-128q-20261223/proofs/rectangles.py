"""Verify the anchored mixed differences and the previously removed row and point terms."""
import os,sys,json
from pathlib import Path
os.environ['ANGLE_PARENT']=str(Path(sys.argv[1]).resolve())
root=Path(__file__).resolve().parent.parent
sys.path.insert(0,str(root/'bank0'))
from inner import XX,word,bs,rank,add,apply,red,ids
def run(p):
    d=json.loads(p.read_text());k=d['bank']
    truth=[v^w for j,(v,w) in enumerate(zip(word(k),word(k-1))) if j%7!=6]
    def at(V,index):return sum(((v>>index)&1)<<i for i,v in enumerate(V))
    u=d['hu_199'];v=d['hv_199'];C=d['coeff_H_199']
    triples=d['gates'];A,B,T=zip(*triples)
    # Each bit represents the corresponding low control in one of the 94 pairs.
    r0=d['rows'][0];assert len(r0)==8
    hu0=at(u,0);hv0=at(v,0);y0=at(truth,r0['0'])
    ps=[0]+[at(A,l)for l in range(7)]
    qs=[0]+[at(B,l)for l in range(7)]
    base=[at(truth,r0[str(l)]) for l in range(8)]
    removed=[0]+[sum(((d['coeff_L']>>(7*j+l))&1)<<j for j in range(30))for l in range(7)]
    mixed=checks=0
    for i,row in enumerate(d['rows']):
        r=at(u,i);s=at(v,i);b=at(truth,row['0'])
        for l,a in row.items():
            j=int(l)
            y=at(truth,a)
            assert at(C,i)^removed[j]^apply(T,(r^ps[j])&(s^qs[j]))==y
            checks+=1
            if not i or not j:continue
            delta=y^b^base[j]^y0
            assert delta==apply(T,((r^hu0)&qs[j])^((s^hv0)&ps[j]))
            mixed+=1
    assert checks==1219 and mixed==1219-len(d['rows'])-7
    # Directly evaluate every rectangle on the support, also those away from row 0, point 0.
    from itertools import combinations
    expanded=0
    values=[{int(l):at(truth,a)for l,a in row.items()}for row in d['rows']]
    bits=[(at(u,i),at(v,i))for i in range(len(values))]
    cache={}
    for i in range(len(values)):
        for j in range(i):
            du=bits[i][0]^bits[j][0]
            dv=bits[i][1]^bits[j][1]
            for a,b in combinations(values[i].keys()&values[j].keys(),2):
                z=(du&(qs[a]^qs[b]))^(dv&(ps[a]^ps[b]))
                if z not in cache:cache[z]=apply(T,z)
                assert cache[z]==values[i][a]^values[j][a]^values[i][b]^values[j][b]
                expanded+=1
    X=d['U81_199'];W=[d[key][g]for g in d['first_gates'] for key in ('hu_199','hv_199')]+d['partial_controls']
    pairs=[]
    for m in range(14,len(X)-1):
        S=bs(W+X[:m])
        ab,cd=X[m:m+2]
        assert rank(X[:m+2])==m+2
        # red() stops at an unused pivot, so test coset equality by reducing the difference.
        if not (red(S,ab)[0] and red(S,cd)[0] and not red(S,ab^cd)[0]):continue
        ar,br,_=d['U144_gates'][m-14]
        cr,dr,_=d['U144_gates'][m-13]
        if max(ar,br,cr,dr)>=1<<m:continue
        assert ab==apply(X,ar)&apply(X,br) and cd==apply(X,cr)&apply(X,dr)
        assert X[0]==(1<<d['nr'])-1
        ranks=[]
        for mask in (ar,cr):
            a=apply(X,mask)
            assert a not in (0,X[0])
            r=rank(W+X[:m]+[a&b for b in X[:m]])-len(S)
            assert r<=m-2
            ranks.append(r)
        pairs.append(dict(U=m,T0=len(S),left_map_ranks=ranks))
    return dict(bank=k,anchored_rectangles=mixed,all_rectangles=expanded,all_values=checks,output_bits=30,paired_gains=pairs)
files=[root/'bank0/angle_k_0.json']+sorted((root/'solver/certs').glob('angle_k_*.json'))
print(json.dumps(sorted(map(run,files),key=lambda r:r['bank']),indent=2))
