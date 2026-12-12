"""Quadratic decoder tests on all spans. Monomial 36 means the constant 1.
Vanish on exit states + derivative 1 along a dropped direction is necessary
and sufficient for an unrestricted quadratic decoder from a codim-1 projection.
"""
from hull import *
def radical(poly,D):
    M=[0]*36;lin=0
    for a,b in poly:
        if a==36:continue
        if b==36:lin^=1<<a
        else:M[a]^=1<<b;M[b]^=1<<a
    # Pack column of polar matrix with constant term of derivative.
    # Check the derivative on the kernel of the polar matrix only.
    piv={}
    for a in D:
        v=M[a];d=1<<a
        while v and (k:=v.bit_length()) in piv:
            w,t=piv[k];v^=w;d^=t
        if v:piv[k]=(v,d);continue
        if ((lin&d).bit_count()+sum((d>>x)&(d>>y)&1 for x,y in poly if y<36))&1:return d
    return 0
def rank(poly):
    M=[0]*36;B={}
    for a,b in poly:
        if b<36:M[a]^=1<<b;M[b]^=1<<a
    for v in M:
        while v and (k:=v.bit_length()) in B:v^=B[k]
        if v:B[v.bit_length()]=v
    return len(B)
def search(z,D):
    z=[set(map(tuple,y)) for y in z]
    if len(z)<15:
        best=None;t=set()
        for n in range(1,1<<len(z)):
            t^=z[(n&-n).bit_length()-1]
            d=radical(t,D)
            if d:
                r=rank(t)
                if best is None or best[0]>r:best=(r,lines(d),sorted(t))
        return best
    # Larger identity space, smaller set of directions. Search by direction.
    used={k for y in z for ab in y for k in ab if k in D}
    cols=[1<<a for a in sorted(used)];d=0
    found=None
    for n in range(1,1<<len(cols)):
        d^=cols[(n&-n).bit_length()-1];B={};S=[]
        for i,P in enumerate(z):
            v=0;r=1<<i
            for a,b in P:
                if d>>a&1:v^=1<<b
                if d>>b&1:v^=(1<<a)|(((d>>a)&1)<<36)
            # Keep the constant as the least significant bit.
            v=((v&ALL)<<1)|(v>>36)
            while v>1 and (k:=v.bit_length()) in B:
                w,t=B[k];v^=w;r^=t
            if v>1:B[k]=(v,r)
            else:S.append((v,r))
        if not any(v for v,r in S):continue
        a=next(r for v,r in S if v)
        ker=[r^(v*a) for v,r in S if not v or r!=a]
        for x in range(1<<len(ker)):
            u=a;P=set()
            for k in bits(x):u^=ker[k]
            for k in bits(u):P^=z[k]
            assert radical(P,D)
            r=rank(P)
            if found is None or r<found[0]:found=(r,lines(d),sorted(P))
            if r==2 and all(rank(v)>0 for v in z):
                # Only need a rank-2 witness here when there is no affine identity.
                if no_affine(z):return found
    return found
def no_affine(z):
    B={}
    for P in z:
        v=sum(1<<(a*36+b) for a,b in P if b<36)
        while v and (k:=v.bit_length()) in B:v^=B[k]
        if not v:return False
        B[v.bit_length()]=v
    return True
def run():
    cuts=json.load(open('spans.json'));rels=json.load(open('hull.json'))
    assert cuts['sha256']==rels['sha256']==SHA
    ans=[];total=0
    for r in cuts['records']:
        if not r['capacity']:continue
        total+=1;z=rels['exits'][r['last']-1]['ker']
        assert no_affine(z)
        t=search(z,r['dormant'])
        if t:ans.append(dict(span=[r['first'],r['last']],cut=r['cut'],gross=r['gross_saving'],min_polar_rank=t[0],direction=t[1],identity=t[2]))
    print(json.dumps(dict(sha256=SHA,passing_capacity=total,affine=0,quadratic=len(ans),
        quadratic_possible=ans,one_product=sum(r['min_polar_rank']==2 for r in ans)),indent=1))
if __name__=='__main__':run()
