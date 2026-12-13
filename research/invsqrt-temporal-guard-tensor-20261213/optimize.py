"""Temporal guard-tensor phase synthesis for InvSqrt, research only.

Original circuit builder: Syed Asad Ali (Apache-2.0); retain upstream NOTICE.
No claim of gain until full symbolic miter and official verification succeed.
"""
import argparse, collections, functools, hashlib, itertools, json, math, sys
from pathlib import Path
import numpy as np

N=3133452
OLD="b1bf192354e906b5f4dde5d3efb1f5baa58fedd314f9613e65c832739cefe183"
LATEST_PREFIX="aac3cb2d1db27327"
LATEST_PAID=1421.4375

def sha(data): return hashlib.sha256(data).hexdigest()

def add(a,b):
    c=a.copy()
    for m,v in b.items():
        z=c.get(m,0)^v
        if z: c[m]=z
        else: c.pop(m,None)
    return c

def mul(a,b):
    if not a or not b: return {}
    c={}
    for m,v in a.items():
        for n,w in b.items():
            k=m|n; z=c.get(k,0)^(v&w)
            if z: c[k]=z
            else: c.pop(k,None)
    return c

def indices(mask):
    while mask:
        v=mask&-mask; yield v.bit_length()-1; mask^=v

def bitbasis_add(B,x,witness):
    while x:
        p=x.bit_length()-1
        if p not in B: B[p]=(x,witness); return True
        v,u=B[p];x^=v;witness^=u
    return False

def bitbasis_solve(B,x):
    s=0
    while x:
        p=x.bit_length()-1
        if p not in B: return None
        v,u=B[p];x^=v;s^=u
    return s

class Meta:
    """Exact BDDs for classical values; HMR variables are fresh independent coins."""
    def __init__(self,k):
        self.B=B=BDD(); b=[0]*k.header[2]; last=[-1]*len(b); stack=[1]
        self.guards=[]; self.depth=[]; self.coins={}; self.paid=0.
        for i,o in enumerate(k.ops):
            c=o.raw&127; co=o.condition; g=stack[-1]
            if co is not None:
                v=b[co&0x7fffffff]
                if co>>31: v=B.NOT(v)
                g=B.AND(g,v)
            self.guards.append(g);self.depth.append(len(stack)-1)
            if c==1:
                if co is None: stack.pop()
                else: stack.append(g)
                continue
            if c in (48,49,50): self.paid+=B.prob(g)
            if not g: continue
            if c==80:
                fresh=B.fresh();self.coins[i]=B.nodes[fresh][0]
                b[o.measurement]=B.mux(g,fresh,b[o.measurement]);last[o.measurement]=i
            elif c in (64,65,66):
                m=o.measurement
                b[m]=B.XOR(b[m],g) if c==66 else B.mux(g,c-64,b[m]);last[m]=i
        assert len(stack)==1
        self.depth.append(0); self.stable={1:(0,())}
        for j,g in enumerate(b):
            if g and (g not in self.stable or last[j]+1<self.stable[g][0]):
                self.stable[g]=(last[j]+1,(j,))

    @functools.lru_cache(None)
    def anf(self,i):
        if i<2:return frozenset([0]) if i else frozenset()
        v,l,h=self.B.nodes[i];a,b=self.anf(l),self.anf(h)
        return a^frozenset(t|(1<<v) for t in a^b)

    def guard_poly(self,g,allbits):
        return {m:allbits for m in self.anf(g)}

def phase(meta,g,q,w,allbits):
    z=meta.guard_poly(g,allbits)
    for j in w: z=mul(z,q[j])
    return z

def replay(k,meta,xs,visit=None,full_phase=False):
    """Exact Boolean-ring replay over x bitsets and all formal measurement histories."""
    a=(1<<len(xs))-1; one={0:a}
    ini=[{0:int.from_bytes(np.packbits((xs>>j)&1,bitorder="little"),"little")} for j in range(22)]+[{} for _ in range(k.header[1]-22)]
    ini=[{m:v for m,v in f.items() if v} for f in ini];q=ini[:]
    sign={};rot=[];measurements=[]
    for i,o in enumerate(k.ops):
        c=o.raw&127;w=o.wires;g=meta.guard_poly(meta.guards[i],a)
        if visit is not None: visit(i,q,a)
        if c in (0,16,32,48):
            if full_phase: sign=add(sign,phase(meta,meta.guards[i],q,w,a))
        elif c==19:
            if full_phase: rot.append(mul(g,q[w[0]]))
        elif c==80:
            if full_phase:
                measurements.append((o.measurement,meta.anf(meta.guards[i])))
                if i in meta.coins:
                    sign=add(sign,mul(mul(g,q[w[0]]),{1<<meta.coins[i]:a}))
            q[w[0]]=mul(q[w[0]],add(one,g))
        elif c==17: q[w[0]]=add(q[w[0]],g)
        elif c==33: q[w[1]]=add(q[w[1]],mul(q[w[0]],g))
        elif c==49: q[w[2]]=add(q[w[2]],mul(mul(q[w[0]],q[w[1]]),g))
        elif c in (34,50):
            u,v=w[-2:];z=add(q[u],q[v])
            if c==50:z=mul(z,q[w[0]])
            z=mul(z,g);q[u]=add(q[u],z);q[v]=add(q[v],z)
        elif c not in (1,64,65,66): raise ValueError((i,c))
    if visit is not None: visit(len(k.ops),q,a)
    assert q==ini,"scratch/data restoration failure"
    return sign,rot,measurements

def joint5(k):
    """Four simultaneous arithmetic changes from #688; not independently adopted."""
    assert sha(k.to_bytes())==OLD
    edits={
        13593:(49,(20,9,7),[(-1,7),(20,7),(9,7)]),
        13620:(49,(23,8,15),[(8,15),(20,15),(24,15),(30,15)]),
        13654:(49,(20,15,30),[(-1,30),(15,30),(20,30)]),
        13719:(48,(23,8,20),[(8,23)]),
    }
    for i,(c,w,terms) in sorted(edits.items(),reverse=True):
        o=k.ops[i]
        assert o.raw&127==c and (o.wires==w or (o.wires[-1]==w[-1] and set(o.wires[:-1])==set(w[:-1]))),(i,o)
        flag=o.raw&128
        if c==48: new=[Op(32|flag,terms[0],condition=o.condition)]
        else:new=[Op((17 if u==-1 else 33)|flag,(v,) if u==-1 else (u,v),condition=o.condition) for u,v in terms]
        k.ops[i:i+1]=new
    return k

def debt(parent,pm,k,meta,xs):
    if parent.to_bytes()==k.to_bytes():return {}
    a,r,h=replay(parent,pm,xs,full_phase=True);b,s,j=replay(k,meta,xs,full_phase=True)
    assert r==s and h==j,"changed rotation predicate or measurement guard"
    assert dict(parent.sections)[10]==dict(k.sections)[10]
    # Classical tape and HMR order must be byte-for-byte invariant.
    assert [o for o in parent.ops if o.raw&127 in (1,64,65,66,80)]==[o for o in k.ops if o.raw&127 in (1,64,65,66,80)]
    return add(a,b)

def sample_scan(k,meta,xs):
    snapshots=[]; targets=[]
    def visit(i,q,a):
        if meta.depth[i]==0:
            v=tuple(f.get(0,0) if set(f)<={0} else None for f in q)
            if snapshots and v==snapshots[-1][1]:snapshots[-1]=(i,v)
            else:snapshots.append((i,v))
        if i<len(k.ops) and k.ops[i].raw&127==48:
            g=meta.guards[i]
            if g:
                p=phase(meta,g,q,k.ops[i].wires,a)
                targets.append((i,meta.B.prob(g),p))
    replay(k,meta,xs,visit)
    # Latest exact sample occurrence of every live deterministic Z/CZ column.
    # Reverse incremental traversal avoids re-enumerating unchanged wire pairs.
    d={};prev=[None]*k.header[1]
    for t,v in reversed(snapshots):
        changed=[j for j in range(len(v)) if v[j]!=prev[j]]
        for j in changed:
            x=v[j]
            if x:
                d.setdefault(x,(t,(j,)))
                for l,y in enumerate(v):
                    if l!=j and y:
                        z=x&y
                        if z:d.setdefault(z,(t,tuple(sorted((j,l)))))
        prev=v
    print("sample",len(xs),"cuts",len(snapshots),"quadratic_columns",len(d),"paid_phase_targets",len(targets),flush=True)
    return d,targets

class Guards:
    """Classical factor basis with causal, physical guard expressions.

    Single stable bits plus AND of relevant stable bits, realized as nested
    PUSH_CONDITIONs; no future coin or hidden input value is read.
    """
    def __init__(self,meta,polys):
        self.meta=meta;self.gs=dict(meta.stable)
        active=0
        for p in polys:
            for m in p:active|=m
        relevant=[]
        for g,(t,b) in self.gs.items():
            u=0
            for m in meta.anf(g):u|=m
            if u and not (u&~active):relevant.append(g)
        relevant.sort(key=lambda g:(self.gs[g][0],len(meta.anf(g))))
        # Generate products only within the active coin support; cap is explicit.
        relevant=relevant[:96]
        for order,group in ((2,relevant),(3,relevant[:24])):
            for cs in itertools.combinations(group,order):
                g=1;bits=set();t=0
                for c in cs:
                    g=meta.B.AND(g,c);u,b=self.gs[c];t=max(t,u);bits.update(b)
                if not g:continue
                rec=(t,tuple(sorted(bits)))
                if g not in self.gs or (t,len(bits))<(self.gs[g][0],len(self.gs[g][1])):self.gs[g]=rec
        self.list=sorted(self.gs,key=lambda g:(self.gs[g][0],len(self.gs[g][1]),g))
        self.by_terms={meta.anf(g):g for g in self.list}
        self.B={}
        for idx,g in enumerate(self.list):
            f=set(meta.anf(g));w=1<<idx
            while f:
                m=max(f)
                if m not in self.B:self.B[m]=(f,w);break
                v,u=self.B[m];f^=v;w^=u

    def split(self,p):
        if not p:return {},{}
        g=self.by_terms.get(frozenset(p))
        if g is not None and len(set(p.values()))==1:return {g:next(iter(p.values()))},{}
        p=p.copy();res={};bad={}
        while p:
            m=max(p);x=p[m]
            if m not in self.B:bad[m]=x;del p[m];continue
            v,u=self.B[m]
            for n in v:
                z=p.get(n,0)^x
                if z:p[n]=z
                else:p.pop(n,None)
            for i in indices(u):
                g=self.list[i];z=res.get(g,0)^x
                if z:res[g]=z
                else:res.pop(g,None)
        return res,bad

class Dictionary:
    def __init__(self,d):
        self.d=d;self.late=list(d)[:8000]
        self.low=sorted(d,key=lambda f:(f.bit_count(),-d[f][0]))[:8000]
        self.pool=list(dict.fromkeys(self.late+self.low));self.cache={}
    def get(self,f,t,mode=0):
        if not f:return []
        x=self.d.get(f)
        if x and x[0]>=t:return [x]
        if not mode:return None
        key=f,t,mode
        if key in self.cache:return self.cache[key]
        for a in self.pool:
            x=self.d[a];y=self.d.get(a^f)
            if x[0]>=t and y and y[0]>=t:
                self.cache[key]=[x,y];return [x,y]
        if mode>=2:
            # Sparse projected elimination, not a proof: candidate is checked
            # against the full truth table and all formal histories below.
            ranked=sorted(self.pool,key=lambda a:((a&~f).bit_count(),-(a&f).bit_count(),-self.d[a][0]))[:384]
            B={};cols=[]
            for a in ranked:
                if self.d[a][0]>=t:
                    j=len(cols);cols.append(a);bitbasis_add(B,a,1<<j)
            w=bitbasis_solve(B,f)
            if w is not None and w.bit_count()<=24:
                v=[self.d[cols[j]] for j in indices(w)];self.cache[key]=v;return v
        self.cache[key]=None;return None

def guard_plan(coefs,guards,d,mode):
    free=[]
    for g,f in coefs.items():
        t,b=guards.gs[g];v=d.get(f,t,mode)
        if v is None:return None
        free.extend((s,g,w,b) for s,w in v)
    return free

def row_plan(p,guards,d,mode):
    """Choose a new basis of the entire phase-debt row space, not one repair per coin."""
    if not p:return []
    B={};rows=[];coeff=[]
    for m,f in sorted(p.items()):
        if bitbasis_solve(B,f) is None:
            j=len(rows);rows.append(f);bitbasis_add(B,f,1<<j)
        coeff.append((m,bitbasis_solve(B,f)))
    r=len(rows)
    if r>10 or (mode==2 and r>6):return None
    combos=[]
    for v in range(1,1<<r):
        f=0
        for j in indices(v):f^=rows[j]
        rec=d.get(f,0,mode)
        if rec is not None:combos.append((len(rec),-min(t for t,_ in rec),v,f))
    if not combos:return None
    for ordering in (sorted(combos),sorted(combos,key=lambda a:(a[1],a[0],a[2]))):
        bb={};chosen=[]
        for _,_,v,f in ordering:
            j=len(chosen)
            if bitbasis_add(bb,v,1<<j):chosen.append(f)
            if len(chosen)==r:break
        if len(chosen)!=r:continue
        cs=[{} for _ in chosen]
        for m,v in coeff:
            for j in indices(bitbasis_solve(bb,v)):cs[j][m]=1
        free=[];ok=True
        for f,c in zip(chosen,cs):
            split,bad=guards.split(c)
            if bad:ok=False;break
            for g in split:
                t,b=guards.gs[g];v=d.get(f,t,mode)
                if v is None:ok=False;break
                free.extend((s,g,w,b) for s,w in v)
            if not ok:break
        if ok:return free
    return None

def find_plans(k,meta,d,targets,base_debt,base_gain,max_depth,beam_size):
    guards=Guards(meta,[base_debt]+[p for _,_,p in targets]);dd=Dictionary(d)
    plans=[];near=[];seen=set();per_depth=collections.Counter()
    # Include variant debt once, then combine with arbitrary paid CCZ groups.
    root=((),base_debt,base_gain,-1)
    states=[root]
    for dep in range(max_depth+1):
        new=[];count=0
        for ids,p,gain,last in states:
            if gain>0:
                c,bad=guards.split(p)
                missing=sum(dd.get(f,guards.gs[g][0]) is None for g,f in c.items())
                direct=guard_plan(c,guards,dd,0) if not bad and missing==0 else None
                if direct is not None:
                    plans.append(dict(ids=ids,free=direct,gain=gain,kind="guard-direct"))
                elif not bad:
                    near.append((missing,len(c),-gain,ids,p,gain))
                # Keep non-observable residual directions in beam: later debts
                # can cancel them. This is deliberately not monotone pruning.
                metric=(len(bad),missing,len(c),-gain)
                new.append((metric,ids,p,gain,last))
            elif dep==0:new.append(((0,0,0,0),ids,p,gain,last))
        if dep==max_depth:break
        new.sort(key=lambda x:x[0]);best=new[:beam_size]
        states=[]
        for _,ids,p,gain,last in best:
            for j in range(last+1,len(targets)):
                i,g,q=targets[j];states.append((ids+(i,),add(p,q),gain+g,j))
        print("beam",dep,"states",len(new),"next",len(states),"direct",len(plans),flush=True)
        if not states:break
    # Always try variant debt alone using row-space rebasing.
    prioritized=[]
    if base_gain>0:prioritized.append(((),base_debt,base_gain))
    near.sort(key=lambda a:a[:4])
    prioritized.extend((ids,p,gain) for _,_,_,ids,p,gain in near[:48])
    for ids,p,gain in prioritized:
        if ids in seen:continue
        seen.add(ids);c,bad=guards.split(p)
        v=None if bad else guard_plan(c,guards,dd,1)
        if v is None:v=row_plan(p,guards,dd,1)
        if v is None and len(ids)<=2:v=row_plan(p,guards,dd,2)
        if v is not None:plans.append(dict(ids=ids,free=v,gain=gain,kind="joint-row-or-sparse"))
    # Keep both short and long candidates; exact proof, not sample, decides.
    plans.sort(key=lambda a:(-a["gain"],len(a["free"])))
    keep=[];seen=set()
    for p in plans:
        key=(p["ids"],tuple(p["free"]))
        if key in seen:continue
        seen.add(key)
        n=len(p["ids"])
        if per_depth[n]>=16:continue
        per_depth[n]+=1;keep.append(p)
        if len(keep)>=96:break
    print("observable_guards",len(guards.gs),"plans",len(keep),"near",len(near),flush=True)
    return keep,guards

def certify(parent,pm,k,meta,plans,chunk):
    """Full-domain proof. The coefficient of every formal coin monomial must vanish."""
    alive=set(range(len(plans)));events=collections.defaultdict(list)
    for j,p in enumerate(plans):
        for i in p["ids"]:events[i].append((j,meta.guards[i],k.ops[i].wires))
        for t,g,w,b in p["free"]:events[t].append((j,g,w))
    badxs=[];checked=0
    for start in range(1,N+1,chunk):
        if not alive:break
        xs=np.arange(start,min(start+chunk,N+1),dtype=np.uint32)
        e=debt(parent,pm,k,meta,xs)
        residual={j:e.copy() for j in alive}
        def visit(i,q,a):
            if i not in events:return
            cache={}
            for j,g,w in events[i]:
                if j not in alive:continue
                key=g,w
                if key not in cache:cache[key]=phase(meta,g,q,w,a)
                residual[j]=add(residual[j],cache[key])
        replay(k,meta,xs,visit)
        for j in list(alive):
            if residual[j]:
                f=next(iter(residual[j].values()))
                badxs.append(int(xs[(f&-f).bit_length()-1]));alive.remove(j)
        checked+=len(xs)
        print("exact",checked,"survivors",len(alive),flush=True)
    assert not alive or checked==N
    return [plans[j] for j in sorted(alive)],badxs,checked

def emit(k,plans):
    remove=set();insert=collections.defaultdict(set)
    for p in plans:
        assert not (remove&set(p["ids"]));remove.update(p["ids"])
        for t,g,w,b in p["free"]:
            key=(w,b)
            if key in insert[t]:insert[t].remove(key)
            else:insert[t].add(key)
    out=[]
    for i in range(len(k.ops)+1):
        for w,b in sorted(insert[i]):
            c=16 if len(w)==1 else 32
            if len(b)==1:out.append(Op(c|128,w,condition=b[0]))
            elif len(b)>1:
                out.extend(Op(129,(),condition=j) for j in b)
                out.append(Op(c,w))
                out.extend(Op(1,()) for j in b)
            else:out.append(Op(c,w))
        if i<len(k.ops) and i not in remove:out.append(k.ops[i])
    k.ops=out
    return k

def selftest():
    B={};assert bitbasis_add(B,0b110,1);assert bitbasis_add(B,0b101,2)
    assert bitbasis_solve(B,0b011)==3 and bitbasis_solve(B,0b100) is None
    assert mul({1:0b11},{1:0b10})=={1:0b10}
    assert add({1:0b10},{1:0b10})=={}
    # synthetic temporal example: a paid phase debt needs two different times,
    # and two coin coefficients share a new row-space basis.
    class Fake:
        def __init__(self):
            self.B=BDD();g=self.B.fresh();h=self.B.fresh()
            self.stable={1:(0,()),g:(3,(0,)),h:(7,(1,))}
            self._a={0:frozenset(),1:frozenset([0]),g:frozenset([1]),h:frozenset([2])}
        def anf(self,g):
            if g not in self._a:
                v,l,h=self.B.nodes[g];a,b=self.anf(l),self.anf(h)
                self._a[g]=a^frozenset(t|(1<<v) for t in a^b)
            return self._a[g]
    f=Fake();p={1:0b1100,2:0b1010}
    G=Guards(f,[p]);D=Dictionary({0b1100:(8,(1,)),0b0110:(9,(2,))})
    ans=row_plan(p,G,D,0);assert ans is not None and len(ans)==3
    assert row_plan(p,G,Dictionary({0b1100:(2,(1,)),0b0110:(9,(2,))}),0) is None
    print("selftest PASS",flush=True)

def main():
    global BDD,NativeKMB,Op
    ap=argparse.ArgumentParser()
    ap.add_argument("--native-dir",type=Path,required=True)
    ap.add_argument("--parent",type=Path,required=True)
    ap.add_argument("--out",type=Path,required=True)
    ap.add_argument("--variant",choices=("none","joint5"),default="none")
    ap.add_argument("--sample",type=int,default=2048)
    ap.add_argument("--rounds",type=int,default=3)
    ap.add_argument("--depth",type=int,default=8)
    ap.add_argument("--beam",type=int,default=96)
    ap.add_argument("--chunk",type=int,default=262144)
    args=ap.parse_args()
    sys.path.insert(0,str(args.native_dir.resolve()))
    from inv_guard import BDD
    from native_kmb import NativeKMB,Op
    selftest()
    raw=args.parent.read_bytes();digest=sha(raw)
    assert digest==OLD or digest.startswith(LATEST_PREFIX),"unrecognized parent SHA"
    parent=NativeKMB.parse(raw);assert parent.to_bytes()==raw and parent.header[1]==36
    pm=Meta(parent);k=NativeKMB.parse(raw)
    if args.variant=="joint5":k=joint5(k)
    meta=Meta(k);base_gain=pm.paid-meta.paid
    args.out.mkdir(parents=True,exist_ok=True)
    report=dict(parent_sha256=digest,variant=args.variant,parent_paid=pm.paid,variant_paid=meta.paid,gemini_reported_paid=LATEST_PAID,rounds=[],status="SEARCHING")
    def save():(args.out/"result.json").write_text(json.dumps(report,indent=2))
    save();rng=np.random.default_rng(20261213)
    extra=np.arange(1,1025,dtype=np.uint32)
    accepted=[]
    for it in range(args.rounds):
        xs=np.unique(np.r_[extra,rng.integers(1,N+1,args.sample,dtype=np.uint32)])
        e=debt(parent,pm,k,meta,xs)
        d,targets=sample_scan(k,meta,xs)
        plans,guards=find_plans(k,meta,d,targets,e,base_gain,args.depth,args.beam)
        good,bad,checked=certify(parent,pm,k,meta,plans,args.chunk)
        report["rounds"].append(dict(sample_inputs=len(xs),dictionary_columns=len(d),paid_phase_targets=len(targets),guard_functions=len(guards.gs),candidate_plans=len(plans),certified_plans=len(good),exact_inputs_until_all_failed_or_certified=checked,counterexamples=sorted(set(bad)),sample_debt_terms=len(e)))
        save()
        if good:
            # For a changed arithmetic variant the common debt must be
            # repaid exactly once. For the original parent, disjoint certified
            # zero-debt phase groups can all be combined.
            good.sort(key=lambda p:(-p["gain"],len(p["free"])))
            if args.variant=="joint5":accepted=[good[0]]
            else:
                used=set()
                for p in good:
                    if not used&set(p["ids"]):accepted.append(p);used.update(p["ids"])
            break
        extra=np.unique(np.r_[extra,np.asarray(bad,dtype=np.uint32)])
    if not accepted:
        report["status"]="NO_CERTIFIED_GAIN_IN_TESTED_SEARCH";save();return
    out=emit(k,accepted);cm=Meta(out);data=out.to_bytes()
    assert NativeKMB.parse(data).to_bytes()==data
    assert cm.paid<pm.paid and math.isclose(pm.paid-cm.paid,sum(p["gain"] for p in accepted),abs_tol=1e-9)
    # Independent serialized end-to-end exact miter, including HMR phase and
    # all rotation predicates, not merely the candidate certificate.
    for start in range(1,N+1,args.chunk):
        xs=np.arange(start,min(start+args.chunk,N+1),dtype=np.uint32)
        a,r,h=replay(parent,pm,xs,full_phase=True);b,s,j=replay(out,cm,xs,full_phase=True)
        assert a==b and r==s and h==j,("serialized miter",start)
    assert dict(parent.sections)[10]==dict(out.sections)[10]
    (args.out/"candidate.kmb").write_bytes(data)
    report.update(status="EXACT_SYMBOLIC_PASS_OFFICIAL_PENDING",candidate_sha256=sha(data),candidate_paid=cm.paid,paid_gain=pm.paid-cm.paid,estimated_cost_delta=36*(cm.paid-pm.paid),instructions=len(out.ops),beats_reported_gemini_paid=cm.paid<LATEST_PAID,exact_inputs=N,all_formal_measurement_histories=True,plans=accepted)
    save()
    print(json.dumps(report,indent=2),flush=True)

if __name__=="__main__":main()
