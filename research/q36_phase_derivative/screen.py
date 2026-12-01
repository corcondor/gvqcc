#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
"""Reconstruct exact #478 and reproduce temporal gate-derivative search.
Not official verification. Original builder Syed Asad Ali; maoxin123,
Elias T.-H. Shieh/team and Mizero. Retain inherited NOTICE/LICENSE."""
import importlib.util,base64,lzma,collections,json
from pathlib import Path
ROOT=Path(__file__).resolve().parent.parent
spec=importlib.util.spec_from_file_location("integrated",ROOT/"kaggle36_integrated_guard/reproduce.py")
R=importlib.util.module_from_spec(spec);spec.loader.exec_module(R)
def add(l,h,k,j):return l^k,h^j^(l&k)
class Basis:
    def __init__(self):self.d={};self.mask=0;self.terms=[]
    def project(self,x):
        t=0
        while y:=x&self.mask:
            j=y.bit_length()-1;z,r=self.d[j];x^=z;t^=r
        return x,t
    def add(self,x,label):
        z,t=self.project(x)
        if not z:return
        j=z.bit_length()-1;self.d[j]=(z,t^(1<<len(self.terms)));self.mask|=1<<j;self.terms.append(label)
    def solve(self,x):
        r,t=self.project(x)
        if r:return None
        return [w for i,w in enumerate(self.terms) if t>>i&1]
def capture(raw,xs,seed):
    h,_,rows=R.read(raw);r=R.Run(xs,seed,h[3]);D=[];targets=[]
    for i,o in enumerate(rows):
        op,w,_,c,_=o;t=op&127
        if t==48 and len(r.s)==1:
            g=r.guard(o);f=g
            for a in w:f&=r.q[a]
            targets.append((i,g,f,c))
        if t==49 and len(r.s)==1:
            q=r.q[:];z=w[-1];r.step(o);p=q[z]^r.q[z];D.append((i,z,p,p&q[z],q))
        else:r.step(o)
    assert not r.restore()
    return D,targets
def search(D,target,mode):
    a,g,f,cond=target
    D=[(i,z,p&g,h&g,q) for i,z,p,h,q in D if i>=a and p&g]
    seen=collections.defaultdict(dict);pair=None;npairs=0
    for i,z,p,h,q in D:
        prev=seen[p];npairs+=len(prev)
        if h^f in prev and pair is None:pair=[prev[h^f],(i,z)]
        prev.setdefault(h,(i,z))
    labels=[];low={};even=Basis();fit=None;cycles=0;known=set()
    def put(v,cl,ch):
        if v:even.add(v,(cl,ch))
    def label(l):
        labels.append(l);return 1<<(len(labels)-1)
    for i,z,p,h,q in D:
        k=label(('D',i,z));l=p;cl=k;ch=0
        while l:
            b=l.bit_length()-1
            if b not in low:low[b]=(l,h,cl,ch);break
            u,v,x,y=low[b];l,h=add(l,h,u,v);cl,ch=add(cl,ch,x,y)
        if not l:cycles+=1;put(h,cl,ch)
        put(p,0,k)
        if mode>=1:
            for j,w in enumerate(q):
                v=w&g
                if v and v not in known:known.add(v);put(v,0,label(('Z',i,j)))
        if mode>=2:
            for j,w in enumerate(q):
                if j==z:continue
                v=p&w
                if v and v not in known:known.add(v);put(v,0,label(('CZdiff',i,z,j)))
        sol=even.solve(f)
        if sol is not None:
            cl=ch=0
            for u,v in sol:cl,ch=add(cl,ch,u,v)
            fit=[];w=cl|ch
            while w:
                b=(w&-w).bit_length()-1;w^=1<<b
                fit.append((labels[b],((cl>>b)&1)+2*((ch>>b)&1)))
            break
    return dict(index=a,guard=cond,guard_lanes=g.bit_count(),debt_lanes=f.bit_count(),derivatives=len(D),
                equal_low_pairs=npairs,pair=pair,mode=mode,low_rank=len(low),even_rank=len(even.terms),cycles=cycles,fit=fit)
def compile(raw,res):
    h,regs,rows=R.read(raw);a=res['index'];m=h[3];ed=collections.defaultdict(list)
    ed[a].append((194,(),m,rows[a][3],None))
    def phase(i,w,k):
        k%=4
        if k==2:ed[i].append((144,(w,),None,m,None))
        elif k:ed[i].append((147,(w,),None,m,(k*(1<<126)).to_bytes(16,'little')))
    for t,k in res['fit']:
        if t[0]=='D':_,i,z=t;phase(i,z,-k);phase(i+1,z,k)
        elif t[0]=='Z':_,i,z=t;assert k==2;phase(i,z,k)
        else:
            _,i,z,j=t;assert k==2
            for pos in (i,i+1):ed[pos].append((160,(z,j),None,m,None))
    out=[]
    for i,o in enumerate(rows):
        out.extend(ed[i])
        if i!=a:out.append(o)
    d=R.write(h,regs,out);assert R.read(d)[2]==out
    return d
def evaluate(raw,xs,seed):
    h,_,rows=R.read(raw);r=R.Run(xs,seed,h[3]);l=u=0;angles=[]
    for o in rows:
        if o[0]&127==19:
            a=int.from_bytes(o[4],'little');z=r.guard(o)&r.q[o[1][0]]
            if a%(1<<126)==0:
                k=a>>126;l,u=add(l,u,z if k&1 else 0,z if k&2 else 0)
            else:angles.append((o[4],z))
        r.step(o)
    return r,l,u^r.phase,angles
def paired(raw,d):
    xs=R.inputs(65536,412);u,l,h,aa=evaluate(raw,xs,412);v,k,j,bb=evaluate(d,xs,412);rot=0
    for (x,p),(y,q) in zip(aa,bb,strict=True):assert x==y;rot|=p^q
    return dict(n=len(xs),base_restore=u.restore(),new_restore=v.restore(),phase=((l^k)|(h^j)).bit_count(),
                rotation=rot.bit_count(),base_paid_sum=u.paid,new_paid_sum=v.paid)
if __name__=='__main__':
    c=R.reconstruct(lzma.decompress(base64.b64decode(R.DONOR_B64,validate=True)))
    raw=R.prune(R.adapt(R.fuse(c)));assert R.sha(raw)==R.T
    D,targets=capture(raw,R.inputs(32768,411),411);report={}
    for mode in (0,1):
        x=[search(D,t,mode) for t in targets];assert len(x)==7 and not any(a['fit'] for a in x)
        report[str(mode)]=x
    f=search(D,targets[0],2);assert len(f['fit'])==79
    d=compile(raw,f);assert R.sha(d)=='1eb5deb02749e8bdef3fbdadb6df14fb3114744c94059f1a7e35d50f998b853a'
    v=paired(raw,d);assert v==dict(n=65536,base_restore=0,new_restore=0,phase=34,rotation=0,base_paid_sum=94046658,new_paid_sum=94013964),v
    report['rejected']=dict(fit=f,candidate=R.sha(d),holdout=v)
    report['accepted']=False
    Path('phase_derivative_receipt.json').write_text(json.dumps(report,indent=2))
    print(json.dumps({k:v for k,v in report.items() if k!='rejected'},indent=2))
    print(json.dumps(report['rejected']['holdout']))
