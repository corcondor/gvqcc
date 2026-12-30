"""Verify a Bank 0 split-row H130 prefix and the associated interpolation.
Run with python check71.py witness.json [path-to-batch85.json]. No external code.
The last 18 (or fewer) directions are formal inputs, not generated wires.
"""
from pathlib import Path
import argparse, json, hashlib, functools, operator
def need(condition, message):
    if not condition:
        raise ValueError(message)
def bits(z):
    while z:
        m=z&-z
        yield m.bit_length()-1
        z-=m
def xor(seq):
    return functools.reduce(operator.xor,seq,0)
def apply(v,t):
    return xor(v[i] for i in bits(t))
def add(B,v):
    while v:
        k=v.bit_length()-1
        if k not in B:
            B[k]=v
            return True
        v ^= B[k]
    return False
def basis(v):
    B={}
    for x in v:
        add(B,x)
    return B
def rank(v):
    return len(basis(v))
def main():
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument('witness',type=Path)
    a.add_argument('source',type=Path,nargs='?',default=Path(__file__).with_name('batch85.json'))
    args=a.parse_args()
    raw=args.source.read_bytes()
    need(hashlib.sha256(raw).hexdigest()=='3c8496dfe139af322701a9f1b93b35de9bfe38000d726183c1af50c29f2ff567','unexpected source')
    src=json.loads(raw)
    proof=json.loads(args.witness.read_bytes())
    masks=proof['choice']
    full=((1<<128)-1)^6
    need(len(masks)==107 and all(x>=0 and x&~full==0 for x in masks),'mask range')
    old=src['rows']
    new=old[:128]+old[128:224]+[{str(b):old[r][str(j+b)] for b in range(2)} for r in (1,2) for j in (0,2,4,6)]+old[224:]
    new[1]=new[2]={}
    def check_rows(rows):
        need(sorted(a for row in rows for a in row.values())==list(range(1219)),'address partition')
    check_rows(old)
    check_rows(new)
    def lift(rows,x,u=0):
        return sum(1<<a for i,row in enumerate(rows) for j,a in row.items()
                   if (x>>i&1)^((u>>int(j)-1)&1 if int(j) else 0))
    def extend(x):
        return (x&full)|sum(((x&m).bit_count()&1)<<(128+i) for i,m in enumerate(masks))
    def remap(x):
        return (x&full)|sum((x>>i&1)<<(128+j) for j,i in enumerate([*range(128,224)]+[1]*4+[2]*4+[224,225,226]))
    U=src['U81_199']
    X,Y=src['hu_199'],src['hv_199']
    Q=src['coeff_H_199']
    p=src['gates']
    order=src['ord_full']
    need(len(U)==63 and len(p)==94 and sorted(order)==list(range(94)),'bank dimensions')
    W=[remap(x) for x in U]
    need(all(lift(new,v)==lift(old,u) for v,u in zip(W,U)), 'initial remapping')
    addr=[sum((a>>i&1)<<a for a in range(1219)) for i in range(11)]
    need(list(map(lambda z:lift(new,z),W[:14]))==[(1<<1219)-1]+addr[:4]+addr[7:]+[addr[i]&addr[j]for i,j in ((0,1),(0,2),(1,2),(0,3),(1,3))], 'input features')
    for k,(a,b,z) in enumerate(src['U144_gates'],14):
        need(0<=a<1<<k and 0<=b<1<<k and W[k]==(apply(W,a)&apply(W,b)),f'prefix {k}')
    delta=W[14]&apply(W,344473109559)
    need(delta==remap(6),'split flag')
    flag=delta^W[8]
    p2,p3=[sum(1<<i for i,row in enumerate(new) if row and (flag>>i&1) and (row['0']>>b&1))for b in (5,6)]
    need(all(lift(new,z)==(lift(new,flag)&addr[i])for i,z in ((5,p2),(6,p3))),'short controls')
    need([lift(new,0,t) for t in (85,102,120)]==[addr[4],addr[5]^lift(new,p2),addr[6]^lift(new,p3)],'three-bit low chart')
    W += [delta,p2,p3]
    special=[W[8],delta,p2,p3]
    H=[extend(1<<i)for i in bits(full)]+special
    need(rank(H)==130,'ambient high rank')
    T=[extend(x)for x in U]+[extend(x)for i in order[:34]for x in (X[i],Y[i])]+special
    need(rank(T)==88 and rank(T+W)==88 and rank(W)==66,'prefix target')
    for k,(x,y) in enumerate(proof['gates'],67):
        need(0<=x<1<<235 and 0<=y<1<<235 and rank(W+[x,y])==k-1,f'input {k}')
        W.append(x&y)
        need(rank(W)==k and rank(T+W)==88,f'product {k}')
    out=[]
    for rows,change in [(old,lambda x:x),(new,extend)]:
        val=[lift(rows,change(u),src['coeff_L']>>(7*j)&127) for j,u in enumerate(Q)]
        for (u,v,t),x,y in zip(p,X,Y):
            z=lift(rows,change(x),u)&lift(rows,change(y),v)
            for j in bits(t):
                val[j]^=z
        out.append(val)
    need(out[0]==out[1] and len(out[0])==30,'30-bit words differ')
    print(f'Bank 0 | H130 | high 66 -> {len(W)}/88 | 1219 x 30 output bits match batch85')
    # Projection to two-point rows gives an obstruction specific to this choice.
    # Use one arbitrary constant per group, independently for each control.
    groups={}
    for i,row in enumerate(new):
        if len(row)==2:
            key=row['0']&~112
            groups[key]=groups.get(key,0)|(1<<i)
    G=list(groups.values())
    short=sum(G)
    J=[p2,p3,W[-1]]
    C=W[:64]+W[66:-1]
    need(len(G)==34 and len(C)==68 and rank([x&short for x in C]+G)==34,'group constants')
    need(rank([x&short for x in W])==37 and rank([x&short for x in T])==54,'short projection')
    need(rank(C+[proof['gates'][-1][0],proof['gates'][-1][1]^p3])==68,'gate 71 chart')
    # Up to a change of basis, zero, seven lines and seven planes.
    count=0
    for a in range(8):
        for b in range(a,8):
            if a and not (a<b<(a^b)):
                continue
            x,y=apply(J,a),apply(J,b)
            V=G+[x&g for g in G]+[y&g for g in G]+[v&short for v in J]
            B=basis(V+[v&short for v in T])
            if not add(B,x&y&short):
                need(rank(V)+17==len(B) and rank(V+[x&y&short])==rank(V),'possible new class')
            count+=1
    need(count==15,'plane count')
    print('Fixed interpolation only: no independent 72nd product in T for any two controls in W.')
    # First use outside the original 34-pair head. Retain all five tags.
    # These coordinates list pure high values and 7 independent low columns.
    # Values above bit 234 correspond to low columns 1...7, respectively.
    left=T+[1<<(235+j) for j in range(7)]
    inputs=W[:14]+[85<<235,p2^(102<<235),p3^(120<<235)]
    outside=[[extend(X[j])^(p[j][0]<<235),extend(Y[j])^(p[j][1]<<235)]
             for j in order[34:]]
    right=inputs+sum(outside,[])
    need(rank(left)==95 and rank(right)==136 and rank(left+right)==137,'width ranks')
    need(all(rank(left+pair)==97 for pair in outside),'outside pair ranks')
    print('Fixed 34-pair head, tags retained and separate outputs: first outside cut >= 96+34 = 130 qubits.')
    print('Partial algebraic construction only. No KMB, width, phase or cost claim.')
if __name__=='__main__':
    main()
