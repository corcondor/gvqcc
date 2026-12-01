# SPDX-License-Identifier: Apache-2.0
"""Recover an intrinsic finite-field evaluation chart from the real circuit,
rather than assuming a fixed physical bit order across the phase cells.
All accepted interpolation identities are exact over the independent affine
atoms emitted by extract.cpp. Sampled fingerprints are not used.
"""
from pathlib import Path
import json,sys,random,itertools
N=12
I=tuple(1<<i for i in range(N))
def inds(x):
    while x:
        b=x&-x;yield b.bit_length()-1;x^=b
def xor(xs):
    z=0
    for x in xs:z^=x
    return z
def mv(A,x):return xor(A[j] for j in inds(x))
def mm(A,B):return tuple(mv(A,x) for x in B)
def basis(xs):
    d={}
    for i,x in enumerate(xs):
        v=1<<i
        while x:
            p=x.bit_length()-1
            if p not in d:d[p]=x,v;break
            a,b=d[p];x^=a;v^=b
    return d
def express(x,d):
    v=0
    while x:
        p=x.bit_length()-1
        if p not in d:return None
        a,b=d[p];x^=a;v^=b
    return v
def inv(A):
    d=basis(A)
    if len(d)!=len(A):return None
    return tuple(express(1<<j,d) for j in range(len(A)))
def trans(A,n):
    return tuple(sum(((a>>j)&1)<<i for i,a in enumerate(A)) for j in range(n))
def apply_forms(A,forms):
    return tuple(xor(forms[j] for j in inds(row)) for row in trans(A,N))
def m_pow(G,n):
    x=I
    while n:
        if n&1:x=mm(G,x)
        G=mm(G,G);n//=2
    return x
def read(path):
    c=[];atoms=set()
    with open(path) as f:
        while h:=f.readline():
            h=h.split();assert h[0]=='CELL'
            idx,lo,hi,g,coin,pos=map(int,h[1:])
            w=[];forms=[]
            for _ in range(12):
                a,n,*v=map(int,f.readline().split());assert n==len(v)
                w.append(a);forms.append(v);atoms.update(v)
            c.append(dict(idx=idx,lo=lo,hi=hi,guard=g,coin=coin,pos=pos,w=w,raw=forms))
    index={a:i for i,a in enumerate(sorted(atoms|{0}))};assert index[0]==0
    for d in c:d['f']=tuple(sum(1<<index[a] for a in v) for v in d.pop('raw'))
    print('AFFINE_ATOMS',len(index),'homogeneous_rank',len(basis([x>>1 for d in c for x in d['f']])),flush=True)
    return c
def attempt(c,first,last):
    pool=c[first:last];total=len(basis([x>>1 for d in pool for x in d['f']]))
    if total%12 or total//12 not in range(2,37):return None
    anchors=[];forms=[];d={}
    # Choose complete evaluation blocks, never individual rows.
    for a in pool:
        v=[x>>1 for x in a['f']]
        t=basis([*forms,*v])
        if len(t)==len(forms)+12:
            anchors.append(a);forms+=v;d=t
        if len(forms)==total:break
    if len(forms)!=total:return None
    n=len(anchors);aid={a['idx']:j for j,a in enumerate(anchors)}
    print('ANCHORS',n,list(aid),flush=True)
    affine=[f for a in anchors for f in a['f']]
    mat={}
    for a in pool:
        if a['idx'] in aid:continue
        coeff=[express(f>>1,d) for f in a['f']]
        if any(x is None for x in coeff):continue
        # Exact affine consistency, not just homogeneous equality.
        if any(xor(affine[j] for j in inds(x))!=f for x,f in zip(coeff,a['f'])):continue
        M=[trans(tuple((x>>(j*12))&4095 for x in coeff),12) for j in range(n)]
        P=inv(M[0])
        if P is None:continue
        B=[mm(P,m) for m in M]
        if any(inv(m) is None for m in B):continue
        mat[a['idx']]=(P,B)
    if len(mat)<2:return None
    print('PROJECTIVE_ELIGIBLE',len(mat),flush=True)
    idx0=next(iter(mat));ref=mat[idx0][1];iref=[inv(m) for m in ref]
    C1={i:mm(B[1],iref[1]) for i,(P,B) in mat.items()}
    G=None
    for i,A in C1.items():
        if m_pow(A,4095)==I and all(m_pow(A,4095//p)!=I for p in [3,5,7,13]):
            X=[1]
            for _ in range(11):X.append(mv(A,X[-1]))
            Pinv=inv(X)
            if Pinv is not None:G=A;break
    if G is None:print('NO_FIELD_GENERATOR',flush=True);return None
    X=tuple(X)
    modulus=4096|mv(Pinv,mv(G,X[-1]))
    def mul(a,b):
        z=0
        while b:
            if b&1:z^=a
            b>>=1;a<<=1
            if a&4096:a^=modulus
        return z
    exp=[1]
    for _ in range(4094):exp.append(mul(exp[-1],2))
    assert len(set(exp))==4095 and mul(exp[-1],2)==1
    log={v:i for i,v in enumerate(exp)}
    def div(a,b):
        if not b:raise ZeroDivisionError()
        return 0 if not a else exp[(log[a]-log[b])%4095]
    def pow_(a,n):
        return 1 if n==0 else (0 if not a else exp[(log[a]*n)%4095])
    def scalar(A):
        a=mv(Pinv,mv(A,1))
        if mm(A,G)!=mm(G,A):return None
        assert mm(Pinv,mm(A,X))==tuple(mul(a,1<<j) for j in range(12))
        return a
    def smul(a):return tuple(mul(a,1<<j) for j in range(12))
    points={i:scalar(A) for i,A in C1.items()}
    points={i:t for i,t in points.items() if t not in (None,0)}
    if len(points)<2:return None
    ts=[0,None]
    i1=next(i for i,t in points.items() if t!=1)
    t=points[i1];B=mat[i1][1]
    for j in range(2,n):
        r=scalar(mm(B[j],iref[j]))
        if r is None or r==t:return None
        u=div(mul(t,1^r),r^t)
        if not u or u==1:return None
        ts.append(u)
    if len(set(ts))!=n:return None
    print('FIELD_CHART modulus',hex(modulus),'reference',idx0,'anchors',ts,flush=True)
    # Lagrange interpolation on the projective line: finite anchors plus
    # infinity whose basis polynomial is the monic product of finite roots.
    finite=[u for u in ts if u is not None]
    def pr(a):
        z=1
        for u in a:z=mul(z,u)
        return z
    den=[pr(v^u for u in finite if u!=v) if v is not None else 1 for v in ts]
    def L(t):
        if t is None:return [int(u is None) for u in ts]
        return [pr(t^u for u in finite) if v is None else div(pr(t^u for u in finite if u!=v),den[j]) for j,v in enumerate(ts)]
    l=L(1);assert all(l)
    anchorforms=[];out={}
    for j,a in enumerate(anchors):
        A=mm(smul(div(l[0],l[j])),mm(Pinv,ref[j]))
        f=apply_forms(A,a['f']);anchorforms.append(f)
        out[a['idx']]=(ts[j],A,f)
    rejected=0;coeff_checks=0
    for i,t in points.items():
        if t in ts:rejected+=1;continue
        P,B=mat[i];ls=L(t)
        if not all(ls):rejected+=1;continue
        A=mm(smul(ls[0]),mm(Pinv,P))
        ok=True
        # Validate every block of the interpolation map, not just one
        # sampled coordinate or the scalar cross-ratio.
        for j in range(n):
            lhs=mm(A,mm(inv(P),B[j]))
            R=out[anchors[j]['idx']][1]
            rhs=mm(smul(ls[j]),R)
            if lhs!=rhs:ok=False;break
            coeff_checks+=144
        if not ok:rejected+=1;continue
        f=apply_forms(A,c[i]['f'])
        out[i]=(t,A,f)
    # The point set must consist of distinct evaluation points.
    if len({t for t,A,f in out.values()})!=len(out):return None
    print('INTERPOLATION_CERTIFIED',len(out),'rejected',rejected,'binary_coefficients',coeff_checks,'degree',n-1,flush=True)
    return (out,mul,pow_,div,n-1,modulus)
def plan(c,result,path):
    out,mul,pow_,div,deg,mod=result
    if len(out)<100:return
    def H(a):
        z=pow_(a,3);v=0
        for _ in range(12):v^=z;z=mul(z,z)
        assert v in (0,1)
        return v
    omega=pow_(2,1365);assert omega not in (0,1) and mul(omega,omega)^omega==1
    h=[H(a) for a in range(4096)]
    def polar(a,b):return h[a^b]^h[a]^h[b]
    W=list(range(4096));columns=[]
    for _ in range(5):
        v=next(v for v in W if h[v]);w=mul(omega,v)
        assert w in W and h[w] and polar(v,w)
        columns.extend([v,w]);W=[a for a in W if not polar(a,v) and not polar(a,w)]
    assert len(W)==4 and not any(h[a] for a in W)
    columns.extend([next(a for a in W if a),next(a for a in W if a not in (0,next(a for a in W if a)))])
    C=inv(columns);assert C
    for a in range(4096):
        z=mv(C,a)
        assert h[a]==xor(int(bool(z>>(2*j)&3)) for j in range(5))
        assert (1^h[a])==xor(int((z>>(2*j)&3)==0) for j in range(5))
    # Exact binary moment code, including the homogeneous infinity term
    # and the constant in the XOR of five negative pair products.
    rows={};rels=[];ordered=sorted(out)
    for idx in ordered:
        t,A,f=out[idx];m=1<<(12*(3*deg+1))
        if t is None:m|=1<<(12*3*deg)
        else:
            z=1
            for j in range(3*deg+1):m|=z<<(12*j);z=mul(z,t)
        r=1<<idx;first=idx
        while m:
            p=m.bit_length()-1
            if p not in rows:rows[p]=m,r,first;break
            a,b,s=rows[p]
            if first>s:rows[p]=(m,r,first);m,r,first=a,b,s;a,b,s=rows[p]
            m^=a;r^=b
            first=(r&-r).bit_length()-1
        if not m:
            v=list(inds(r));assert v and v[-1]==idx;rels.append(v)
    # Certificate by evaluating the actual quadratic ANF on all opaque atoms.
    # Only small support relations are scheduled; verify with full ANF vectors.
    def product(a,b):
        z=0
        for i in inds(a):
            for j in inds(b):
                u,v=sorted((i,j))
                if u==0:u=v
                z^=1<<(v*(v+1)//2+u)
        return z
    plans=[]
    for idx,(t,A,f) in out.items():
        B=mm(C,A)
        ff=apply_forms(B,c[idx]['f'])
        assert ff==apply_forms(C,f)
        plans.append((idx,t,list(trans(B,12))))
    rels.sort(key=lambda r:(r[-1]-r[0],len(r),r))
    # Min-span basis interval coloring. Preserve exact endpoints and select
    # at most one consumer per terminal cell.
    def pack(k):
        ends=[-1]*k;sel=[];piv=set()
        for r in sorted(rels,key=lambda r:(r[-1],-r[0],len(r))):
            if r[-1] in piv:continue
            hs=[i for i,v in enumerate(ends) if v<r[0]]
            if not hs:continue
            h=max(hs,key=lambda i:ends[i]);ends[h]=r[-1];piv.add(r[-1]);sel.append((h,r))
        return sel
    selected=pack(14)
    need={i for _,r in selected for i in r}
    anf={}
    for idx in need:
        ff=apply_forms(C,out[idx][2]);anf[idx]=xor(product(ff[2*j]^1,ff[2*j+1]^1) for j in range(5))
    for h,r in selected:assert xor(anf[i] for i in r)==0
    print('PROJECTIVE_MOMENT_CODE rank',len(rows),'nullity',len(rels),'min_span',min((r[-1]-r[0]+1 for r in rels),default=0),'exact_selected',len(selected),flush=True)
    print('INTERVAL_CAPACITY',[(k,len(pack(k))) for k in [1,2,4,8,14,20]],flush=True)
    # This is a physical chart and scheduling certificate, not an emitted
    # replacement KMB. No bank is treated as clean merely from this plan.
    Path(path).write_text(json.dumps(dict(modulus=mod,degree=deg,rank=len(rows),relations=len(rels),all_relations=rels,charts=plans,selected=selected,capacity=[(k,len(pack(k))) for k in [1,2,4,8,14,20]])))
def main():
    c=read(sys.argv[1]);best=None
    for first,last in [(1,len(c)),(1,len(c)-1),(2,len(c)),(0,len(c))]:
        try:r=attempt(c,first,last)
        except (ValueError,StopIteration,ZeroDivisionError,AssertionError) as e:
            print('CHART_REJECT',first,last,type(e).__name__,str(e),flush=True);continue
        if r is not None and (best is None or len(r[0])>len(best[0])):best=r
        if best and len(best[0])>=4024:break
    if best:plan(c,best,sys.argv[2])
    else:print('NO_CERTIFIED_PROJECTIVE_CHART',flush=True)
if __name__=='__main__':main()
