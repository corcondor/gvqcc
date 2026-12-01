# SPDX-License-Identifier: Apache-2.0
"""Exact large-layer tensor relation forest, not an increased rank-99 search.
Each factor triple a+b+c=0 gives a common matrix update in three channels.
Find rank-one downdates by intersection of whole row/column spaces."""
from collections import defaultdict,Counter
from pathlib import Path
import sys,struct,json
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'q36c_physical_tensor_flip'))
from rewrite import Tape,sha,PARENT,inds,xor,basis,express,mv,term_gates,QMASK,CONST

def select(xs):
    bs=[];rows={}
    for x in xs:
        v=x;c=1<<len(bs)
        while v:
            p=v.bit_length()-1
            if p not in rows:break
            w,k=rows[p];v^=w;c^=k
        if v:rows[p]=(v,c);bs.append(x)
    return bs,rows

def factor(pairs):
    if not pairs:return []
    vs,vb=select([v for u,v in pairs])
    cols=[0]*len(vs)
    for u,v in pairs:
        c=express(v,vb);assert c is not None
        for i in inds(c):cols[i]^=u
    us,ub=select(cols);out=[0]*len(us)
    for j,u in enumerate(cols):
        c=express(u,ub);assert c is not None
        for i in inds(c):out[i]^=vs[j]
    assert len(select(out)[0])==len(us)
    return list(zip(us,out))

class Group:
    def __init__(self,pairs):
        self.pairs=factor(pairs)
        self.u=[a for a,b in self.pairs];self.v=[b for a,b in self.pairs]
        self.ub=basis(self.u);self.vb=basis(self.v)
        self.us=0;self.vs=0
        for a,b in self.pairs:self.us|=a;self.vs|=b
    def __len__(self):return len(self.pairs)
    def delta(self,u,v):
        a=express(u,self.ub);b=express(v,self.vb)
        if a is None:return 1 if b is None else 0
        if b is None:return 0
        return -((a&b).bit_count()&1)
    def update(self,u,v):
        z=Group(self.pairs+[(u,v)])
        assert len(z)-len(self)==self.delta(u,v)
        return z

def intersect(A,B,Ab,Bb):
    # Kernel of the A -> ambient/B map. The reduction keeps the whole
    # residual rather than stopping at its first non-pivot.
    if len(A)>len(B):A,B,Ab,Bb=B,A,Bb,Ab
    if len(A)==1:return A if express(A[0],Bb) is not None else []
    rows={};rel=[]
    order=sorted(Bb,reverse=True)
    for j,x in enumerate(A):
        for p in order:
            if x>>p&1:x^=Bb[p][0]
        c=1<<j
        while x:
            p=x.bit_length()-1
            if p not in rows:rows[p]=(x,c);break
            y,z=rows[p];x^=y;c^=z
        if not x:rel.append(mv(A,c))
    assert all(express(x,Ab) is not None and express(x,Bb) is not None for x in rel)
    return rel

def double_drop(g,h):
    if not g.us&h.us or not g.vs&h.vs:return None
    U=intersect(g.u,h.u,g.ub,h.ub)
    if not U:return None
    V=intersect(g.v,h.v,g.vb,h.vb)
    if not V:return None
    vg=[express(v,g.vb) for v in V];vh=[express(v,h.vb) for v in V]
    first=None;second=None
    def make(u,a,b):
        if a&b:v=V[next(inds(a&b))]
        else:v=V[next(inds(a))]^V[next(inds(b))]
        assert g.delta(u,v)==h.delta(u,v)==-1
        return u,v
    for u in U:
        a=express(u,g.ub);b=express(u,h.ub)
        x=sum(((a&z).bit_count()&1)<<i for i,z in enumerate(vg))
        y=sum(((b&z).bit_count()&1)<<i for i,z in enumerate(vh))
        if x and y:return make(u,x,y)
        if x and first is None:first=(u,x)
        if y and second is None:second=(u,y)
    if first and second:return make(first[0]^second[0],first[1],second[1])
    return None

def tensor(terms,n,m):
    T=[0]*(n*m)
    for a,b,d in terms:
        js=list(inds(b))
        for i in inds(a):
            for j in js:T[i*m+j]^=d
    return T

def optimize(src,shape,limit=100):
    terms=list(src);n0=len(terms);moves=0;tests=0
    for iteration in range(3):
        before=len(terms)
        for axis in (0,1,2):
            b,c=(axis+1)%3,(axis+2)%3
            buckets=defaultdict(list)
            for x in terms:buckets[x[axis]].append((x[b],x[c]))
            groups={a:Group(bc) for a,bc in buckets.items()}
            # Factor-space relations are exact over the physical coordinate
            # chart. They need not be present as explicit rank-one terms.
            for step in range(limit):
                keys=sorted(groups,key=lambda k:(-len(groups[k]),k))
                found=None
                for i,a in enumerate(keys):
                    g=groups[a]
                    for z in keys[i+1:]:
                        h=groups[z]
                        if len(g)==len(h)==1:continue
                        tests+=1
                        p=double_drop(g,h)
                        if p is not None:found=(a,z,*p);break
                    if found:break
                if not found:break
                a,z,u,v=found;w=a^z;assert w and w not in (a,z)
                old=len(groups[a])+len(groups[z])+len(groups.get(w,Group([])))
                for k in (a,z,w):
                    groups[k]=groups.get(k,Group([])).update(u,v)
                    if not len(groups[k]):del groups[k]
                new=sum(len(groups[k]) for k in (a,z,w) if k in groups)
                assert new<old;moves+=1
                if moves<=10:print('RELATION_MOVE',shape,'axis',axis,'rank_sum',old,'->',new,flush=True)
            terms=[]
            for a,g in groups.items():
                for u,v in g.pairs:
                    x=[0,0,0];x[axis]=a;x[b]=u;x[c]=v;terms.append(tuple(x))
        if len(terms)==before:break
    print('LARGE_RELATION_RESULT',shape,n0,'->',len(terms),'moves',moves,'pair_tests',tests,flush=True)
    return tuple(sorted(terms))

def extract(t,lo,hi,n):
    rr=t.read(lo,hi)
    q=[1<<(w+1) for w in range(900)];products=[]
    for op,a,b,d,bit,c in rr:
        if op==17:q[a]^=1
        elif op==33:q[b]^=q[a]
        elif op==34:q[a],q[b]=q[b],q[a]
        elif op==49:
            if q[a]>>901 or q[b]>>901:return None
            products.append((q[a],q[b]));q[d]^=1<<(900+len(products))
        else:return None
    if len(products)!=n:return None
    A=[x&((1<<901)-1) for x in q];bb=basis(A+[1])
    if len(bb)!=901:return None
    aa=[express(a,bb) for a,b in products];ab=[express(b,bb) for a,b in products]
    D=[0]*n
    for w,z in enumerate(q):
        for j in inds(z>>901):D[j]|=1<<w
    if any(a is None or not a for a in aa+ab) or not all(D):return None
    L,lb=select(aa);R,rb=select(ab);O,ob=select(D)
    if any((a&d).bit_count()&1 for a in L+R for d in O):return None
    terms=tuple(sorted((express(a,lb),express(b,rb),express(d,ob)) for a,b,d in zip(aa,ab,D)))
    assert all(a and b and d for a,b,d in terms)
    return L,R,O,terms

def equation_basis(fs):
    # Canonical affine equations f(x)=1, augmented RHS as bit 900.
    rows={}
    for f in fs:
        f^=CONST
        while f:
            p=(f&QMASK).bit_length()-1
            if p<0:return None
            if p not in rows:rows[p]=f;break
            f^=rows[p]
    for p in sorted(rows):
        for j in list(rows):
            if j>p and rows[j]>>p&1:rows[j]^=rows[p]
    return tuple(rows[j] for j in sorted(rows))

def certify_emission(a,b,d,ops):
    q=[1<<j for j in range(900)];delta=0;seen=0
    for o,x,y,z,_,_ in ops:
        if o==17:q[x]^=CONST
        elif o==33:
            q[y]^=q[x]
            if delta>>x&1:delta^=1<<y
        elif o==49:
            assert not seen and equation_basis([q[x],q[y]])==equation_basis([a,b])
            seen=1;delta=1<<z
        else:raise AssertionError(o)
    if seen:
        assert delta==d and all(v==1<<j for j,v in enumerate(q))
    else:
        ah,bh=a&QMASK,b&QMASK
        if not ah:f=b if a&CONST else 0
        elif not bh:f=a if b&CONST else 0
        elif ah==bh:f=a if a==b else 0
        else:raise AssertionError('nonlinear term lost')
        assert all(v==((1<<j)^(f if d>>j&1 else 0)) for j,v in enumerate(q))
    return seen

def main():
    src,dst,work=sys.argv[1:];work=Path(work);assert sha(src)==PARENT
    t=Tape(src);ws=[tuple(map(int,l.split())) for l in (work/'windows.txt').read_text().splitlines()]
    assert all(a[1]<=b[0] for a,b in zip(ws,ws[1:]))
    groups=defaultdict(list);count=paid=0
    for lo,hi,n in ws:
        x=extract(t,lo,hi,n)
        if x is None:continue
        L,R,O,terms=x;key=(len(L),len(R),len(O),terms)
        groups[key].append((lo,hi,L,R,O));count+=1;paid+=n
    print('LARGE_EXTRACTED',count,'covered_CCX',paid,'unique',len(groups),flush=True)
    patches=[];rec=[];saving=0;certificates=0
    for k,sites in sorted(groups.items(),key=lambda kv:(-len(kv[0][3])*len(kv[1]),kv[1][0][0])):
        n,m,o,terms=k;sid=sites[0][0]
        print('LARGE_SHAPE',sid,'rank',n,m,o,'terms',len(terms),'occurrences',len(sites),flush=True)
        p=optimize(terms,sid,24)
        if len(p)>=len(terms):continue
        assert tensor(terms,n,m)==tensor(p,n,m)
        for lo,hi,L,R,O in sites:
            new=[g for g in t.read(lo,hi) if g[0]!=49];npay=0
            for a,b,d in p:
                A,B,D=mv(L,a),mv(R,b),mv(O,d)
                rows=term_gates(A,B,D)
                npay+=certify_emission(A,B,D,rows);certificates+=1
                new+=rows
            if npay>=len(terms) or len(new)>2000000:continue
            patches.append((lo,hi,new));saving+=len(terms)-npay
            rec.append(dict(start=lo,end=hi,paid_before=len(terms),paid_after=npay,ops_before=hi-lo,ops_after=len(new),shape=[n,m,o]))
            print('LARGE_REWRITE',lo,hi,len(terms),'->',npay,'ops',len(new),flush=True)
    patches.sort();assert all(a[1]<=b[0] for a,b in zip(patches,patches[1:]))
    nops=len(t.ops)+sum(len(rows)-(hi-lo) for lo,hi,rows in patches)
    assert nops<499000000
    receipt=dict(parent=PARENT,windows=count,covered_CCX=paid,shapes=len(groups),saved_CCX=saving,term_certificates=certificates,ops=nops,patches=rec)
    if saving:
        t.write(dst,patches)
        with open(dst,'r+b') as f:f.seek(24);f.write(struct.pack('<I',691866))
        receipt['candidate']=sha(dst)
        print('LARGE_CANDIDATE',receipt['candidate'],'CCX_saved',saving,'ops',nops,flush=True)
    else:print('NO_LARGE_GAIN',flush=True)
    (work/'summary.json').write_text(json.dumps(receipt,indent=2))
if __name__=='__main__':main()
