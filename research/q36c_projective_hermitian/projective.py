"""Recover an exact projective RS chart from affine cell forms, not samples.
Fail closed if any required matrix equality is false. No KMB is changed.
"""
import json,sys,collections,itertools
from pathlib import Path
N=12
MASK=(1<<N)-1
I=tuple(1<<i for i in range(N))
def xor(xs):
    r=0
    for x in xs:r^=x
    return r
def bits(x):
    while x:
        l=x&-x;yield l.bit_length()-1;x^=l
def mv(A,x):return sum(((a&x).bit_count()&1)<<i for i,a in enumerate(A))
def rowmul(x,B):return xor(B[j] for j in bits(x))
def mm(A,B):return tuple(rowmul(x,B) for x in A)
def inv(A):
    a=[x|(1<<(N+i)) for i,x in enumerate(A)]
    for j in range(N):
        p=next((p for p in range(j,N) if (a[p]>>j)&1),None)
        if p is None:return None
        a[p],a[j]=a[j],a[p]
        for i in range(N):
            if i!=j and (a[i]>>j)&1:a[i]^=a[j]
    return tuple(x>>N for x in a)
def rank(rows):
    b={}
    for x in rows:
        while x:
            p=x.bit_length()-1
            if p in b:x^=b[p]
            else:b[p]=x;break
    return len(b)
def powmat(A,n):
    B=I
    while n:
        if n&1:B=mm(B,A)
        A=mm(A,A);n>>=1
    return B
def canon_aff(rows):
    a=list(rows);k=0
    for j in range(max((x.bit_length() for x in a),default=0)-1,0,-1):
        p=next((p for p in range(k,len(a)) if a[p]>>j&1),None)
        if p is None:continue
        a[k],a[p]=a[p],a[k]
        for i in range(len(a)):
            if i!=k and a[i]>>j&1:a[i]^=a[k]
        k+=1
    assert not any(a[k:])
    return tuple(a[:k])
def load(path):
    cells=[]
    with open(path) as f:
        while True:
            line=f.readline()
            if not line:break
            h=list(map(int,line.split()));assert len(h)==15 and h[0]==len(cells)
            rows=[]
            for j in range(13):
                x=list(map(int,f.readline().split()));assert len(x)==x[1]+2
                rows.append((x[0],xor(1<<i for i in x[2:])))
            cells.append((h,rows))
    assert len(cells)==4026
    return cells
def basis_add(b,x,c):
    while x:
        p=x.bit_length()-1
        if p in b:
            y,d=b[p];x^=y;c^=d
        else:b[p]=(x,c);return True
    return False
def coord(b,x):
    c=0
    while x:
        p=x.bit_length()-1
        if p not in b:return None
        y,d=b[p];x^=y;c^=d
    return c
def blocks(rows,k):return [tuple((r>>(12*j))&MASK for r in rows) for j in range(k)]
def shortest_dependencies(columns):
    # Latest-start elimination; each zero reduction gives an exact relation.
    b={};spans=[];rels=[]
    for i,x in enumerate(columns):
        z=1<<i
        while x:
            p=x.bit_length()-1
            if p not in b:b[p]=(x,z);break
            y,w=b[p]
            if (z&-z)>(w&-w):
                b[p]=(x,z);x,z=y,w;y,w=b[p]
            x^=y;z^=w
        if not x:
            assert z
            lo=(z&-z).bit_length()-1;hi=z.bit_length()-1
            spans.append(hi-lo+1);rels.append((lo,hi,z))
    return len(b),spans,rels
def schedule_count(rel,k):
    ends=[-1]*k;count=0
    for a,b,_ in sorted(rel,key=lambda x:(x[1],x[0])):
        eligible=[i for i,e in enumerate(ends) if e<a]
        if eligible:
            q=max(eligible,key=lambda i:ends[i]);ends[q]=b;count+=1
    return count
def main():
    cells=load(sys.argv[1]);out=Path(sys.argv[2])
    # Atom zero is constant. Every other atom is treated as independent.
    forms=[[r for _,r in x[1][:12]] for x in cells]
    flags=[x[1][12][1] for x in cells]
    linear=[[r>>1 for r in f] for f in forms]
    raw_rank=rank(itertools.chain.from_iterable(linear))
    print("AFFINE_CHART_RANK",raw_rank,flush=True)
    # Exact predicate duplicates or shared homogeneous spans; no probabilistic equality.
    groups=collections.defaultdict(list)
    for i,f in enumerate(forms):
        # Predicate is all 12 wires zero and positive flag one.
        key=canon_aff(f+[flags[i]^1])
        groups[tuple(x>>1 for x in key)].append((i,key))
    same=[v for v in groups.values() if len(v)>1]
    dup=sum(len(v)-len({k for _,k in v}) for v in same)
    cosets=sum(len({k for _,k in v})-1 for v in same)
    print("PHASE_PREDICATES equal_span_groups",len(same),"duplicate",dup,"different_coset",cosets,flush=True)
    # Pick disjoint 12-dimensional anchor subspaces.
    b={};anchors=[];aforms=[];partial=[]
    for i,f in enumerate(linear):
        t=b.copy();k=len(aforms)
        for j,x in enumerate(f):basis_add(t,x,1<<(k+j))
        d=len(t)-len(b)
        if d==12:
            b=t;anchors.append(i);aforms+=forms[i]
        elif d:partial.append((i,d))
    assert len(aforms)==len(b)
    print("ANCHORS",len(anchors),anchors,"partial",partial[:20],"basis_rank",len(b),flush=True)
    if len(b)!=raw_rank or len(anchors)<3:raise RuntimeError("not a complete independent word basis")
    K=len(anchors);anch=set(anchors);rows=[]
    for i,f in enumerate(linear):
        c=[coord(b,x) for x in f];assert all(x is not None for x in c)
        rows.append(blocks(c,K))
    # The reference has all coefficients invertible. Matrix normalizations
    # remove the unknown local coordinate basis and align all anchor bases.
    candidates=[i for i in range(len(cells)) if i not in anch and all(inv(x) is not None for x in rows[i])]
    print("FULL_INVERTIBLE_NONANCHORS",len(candidates),flush=True)
    if not candidates:raise RuntimeError("no common reference")
    ref=candidates[0];ir0=inv(rows[ref][0]);Aref=[mm(ir0,x) for x in rows[ref]];RI=[inv(x) for x in Aref]
    assert all(x is not None for x in RI)
    mats={};badi=[];norm={}
    for i in range(len(cells)):
        if i in anch:continue
        i0=inv(rows[i][0])
        if i0 is None:
            badi.append(i);continue
        norm[i]=i0
        mats[i]=[mm(mm(i0,x),RI[j]) for j,x in enumerate(rows[i])]
        assert mats[i][0]==I
    print("NORMALIZED_NONANCHORS",len(mats),"noninvertible_anchor0",len(badi),flush=True)
    unique=set(itertools.chain.from_iterable(mats.values()))
    print("DISTINCT_NORMALIZED_MATRICES",len(unique),flush=True)
    # Identify a primitive field matrix by exact order, no supplied point labels.
    G=None
    for g in sorted(unique):
        if g==I or inv(g) is None:continue
        if powmat(g,4095)==I and all(powmat(g,4095//p)!=I for p in (3,5,7,13)):
            G=g;break
    if G is None:
        raise RuntimeError("no primitive normalized field matrix")
    powers=[];g=I
    for e in range(4095):powers.append(g);g=mm(g,G)
    assert g==I and len(set(powers))==4095
    mexp={g:e for e,g in enumerate(powers)}
    bad=sum(g not in mexp for g in unique)
    print("FIELD_MATRIX_CERTIFICATE",len(mexp),"outside_field",bad,flush=True)
    if bad or badi:raise RuntimeError("nonprojective matrix or exceptional anchor0 coefficient")
    # In field coordinates use the orbit of the vector 1 (any nonzero v).
    unit=1
    exp=[mv(g,unit) for g in powers];assert len(set(exp))==4095 and 0 not in exp
    log={x:i for i,x in enumerate(exp)}
    def mul(a,b):return 0 if not a or not b else exp[(log[a]+log[b])%4095]
    def div(a,b):
        assert b
        return 0 if not a else exp[(log[a]-log[b])%4095]
    def inverse(a):return div(unit,a)
    def fprod(xs):
        z=unit
        for x in xs:z=mul(z,x)
        return z
    # M_i1 is a cross ratio. Set alpha0=0, alpha1=infinity, reference=1.
    vals={i:[exp[mexp[x]] for x in m] for i,m in mats.items()}
    points={anchors[0]:0,anchors[1]:None};points.update({i:v[1] for i,v in vals.items()})
    assert vals[ref][1]==unit
    others=[i for i in vals if i!=ref]
    if not others:raise RuntimeError("no second point")
    second=next(i for i in others if vals[i][1]!=unit)
    x=inverse(vals[second][1])
    for j in range(2,K):
        # m_j^-1 = A+B/u. At u=1, A+B=1.
        B=div(inverse(vals[second][j])^unit,x^unit);A=unit^B
        assert A and B
        points[anchors[j]]=div(B,A)
        for i,v in vals.items():assert inverse(v[j])==(A^mul(B,inverse(v[1])))
    assert len(points)==len(cells)
    distinct=len(set(points.values()))
    print("PROJECTIVE_POINTS",distinct,"of",len(points),flush=True)
    if distinct!=len(points):raise RuntimeError("duplicate projective evaluation points; inspect special cells")
    # Use an unused pole to put every point in the finite chart.
    pole=next(x for x in range(4096) if x not in set(points.values()))
    ts=[0 if points[i] is None else inverse(points[i]^pole) for i in range(len(cells))]
    assert len(set(ts))==len(ts)
    at=[ts[i] for i in anchors];tr=ts[ref]
    # Lagrange weights, compare EVERY original block after rebase.
    denominators=[fprod(at[j]^at[k] for k in range(K) if k!=j) for j in range(K)]
    def lag(t):
        if t in at:return [unit if t==a else 0 for a in at]
        prod=fprod(t^a for a in at)
        return [div(prod,mul(t^a,d)) for a,d in zip(at,denominators)]
    lref=lag(tr);kap=[div(lref[0],x) for x in lref]
    charts={};affine=[];checks=0
    for i in range(len(cells)):
        if i in anch:
            j=anchors.index(i)
            C=mm(powers[log[kap[j]]],Aref[j])
        else:
            l=lag(ts[i])
            for j in range(K):
                assert vals[i][j]==div(mul(l[j],kap[j]),l[0])
                checks+=1
            C=mm(powers[log[l[0]]],norm[i])
        assert inv(C) is not None
        charts[i]=C
        # Constant residual after treating each anchor's actual physical word
        # as a coordinate. It can be paid back by an affine XOR contribution.
        c=0
        for j,r in enumerate(forms[i]):
            coords=coord(b,r>>1);v=(r&1)^xor(aforms[t]&1 for t in bits(coords))
            c|=v<<j
        affine.append(mv(C,c))
    print("LAGRANGE_MATRIX_CHECKS",checks,"affine_offset_nonzero",sum(x!=0 for x in affine),flush=True)
    # Hermitian H(z)=Tr(z^3) Fourier support: exponents i+2j and Frobenius orbits.
    degree=K-1
    support={0}
    for a in range(K):
        for b0 in range(K):
            e=(a+2*b0)%4095
            for _ in range(12):support.add(e);e=2*e%4095
    orbit=[];seen=set()
    for e in sorted(support):
        if e in seen:continue
        orbit.append(e);a=e
        while a not in seen:seen.add(a);a=2*a%4095
    def col(t):
        z=0
        for j,e in enumerate(orbit):
            v=unit if e==0 else (0 if not t else exp[(log[t]*e)%4095])
            z|=v<<(12*j)
        return z
    columns=[col(t) for t in ts]
    tests={}
    for name,order in [("physical",list(range(len(ts)))),("field_additive",sorted(range(len(ts)),key=lambda i:ts[i])),("field_multiplicative",sorted(range(len(ts)),key=lambda i:log.get(ts[i],-1)))]:
        r,spans,rels=shortest_dependencies([columns[i] for i in order])
        assert all(xor(columns[order[j]] for j in bits(z))==0 for _,_,z in rels)
        tests[name]={"rank":r,"relations":len(rels),"minimum_span":min(spans) if spans else None,"one_bank":schedule_count(rels,1),"four_banks":schedule_count(rels,4),"fourteen_banks":schedule_count(rels,14)}
        print("HERMITIAN_SCHEDULE",name,tests[name],flush=True)
    receipt={"status":"exact_chart_only_no_KMB_rewrite","raw_rank":raw_rank,"anchors":anchors,"reference":ref,"distinct_points":distinct,"matrix_checks":checks,"affine_nonzero":sum(x!=0 for x in affine),"degree":degree,"Fourier_support":len(support),"orbit_representatives":orbit,"tests":tests,"predicate_duplicate":dup,"predicate_cosets":cosets,"point_labels":ts,"field_primitive_matrix":G,"chart_matrices":[charts[i] for i in range(len(ts))],"affine_offsets":affine}
    out.write_text(json.dumps(receipt,indent=2)+"\n")
    print("CERTIFIED_PROJECTIVE_CHART",json.dumps({k:v for k,v in receipt.items() if k not in ("point_labels","chart_matrices","affine_offsets","orbit_representatives")}),flush=True)
if __name__=="__main__":main()
