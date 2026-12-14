# 5積以上を含む積の関係 p_j = A(s) + Σ p_i を、CX の写しで縮約し、途中で HMR に当たった差分は位相として
# ビット条件の CCZ（0.5^L）で払う。差分が全部消えて、補正の費用 < 1 なら得
import sys,pickle,random,itertools
sys.argv=[sys.argv[0],'single']
import del3b as D
from multiprocessing import Pool
rows=D.rows; OPS=D.OPS; ONES=D.ONES; NS=D.NS; W=D.W; step=D.step; basis=D.basis; red=D.red
R={}
for L in (200,500,1000,2000):
    for j,(k,s,sup) in pickle.load(open(f'/home/claude/b1/rel/rel_L{L}.pkl','rb')).items(): R[(j,s,tuple(sup))]=1
for e in pickle.load(open('/home/claude/b1/rel/life_found.pkl','rb')):
    R[(e[0],e[1],tuple(e[2]))]=1
RELS=sorted(R)
NEED=set(s for j,s,sup in RELS)
ST={}; PV={}
GATES=set(j for j,s,sup in RELS)|set(i for j,s,sup in RELS for i in sup)
for sd in D.SEEDS:
    R0=random.Random(sd); q=[D.pack((D.xs>>jj)&1) for jj in range(22)]+[0]*14; bits={}; stack=[]; names=[]
    for n in range(D.H,len(rows)):
        if n in NEED: ST[(sd,n)]=(list(q),dict(bits),list(stack),list(names),R0.getstate())
        if n in GATES:
            t=OPS[n][1][-1] if OPS[n][0]=='CCX' else None
            before=q[t] if t is not None else None
        step(q,bits,stack,names,n,R0)
        if n in GATES and before is not None: PV[(sd,n)]=before^q[t]
def trial(rel,sd,HOR=4000,QH=500,dw=None):
    j,s,sup=rel
    if OPS[j][0]!='CCX' or any(OPS[i][0]!='CCX' for i in sup): return ('notccx',)
    tj=OPS[j][1][2]; dl=tj if dw is None else dw
    if any(OPS[i][1][2]==dl for i in sup): return ('sametarget',)
    if dl in OPS[j][1][:2]: return ('dctl',)
    q0,b0,s0,n0,rs=ST[(sd,s)]
    h=PV[(sd,j)]
    for i in sup: h^=PV[(sd,i)]
    # A(s) を線の組で求める
    piv={}
    def add(v,tag):
        while v:
            p=v.bit_length()-1
            if p in piv: v^=piv[p][0]; tag^=piv[p][1]
            else: piv[p]=(v,tag); return None
        return tag
    add(ONES,1<<36)
    for w in range(36):
        if q0[w]: add(q0[w],1<<w)
    tag=add(h,0)
    if tag is None: return ('noA',)
    Aw=[w for w in range(36) if tag>>w&1]; Ac=bool(tag>>36&1)
    if dl in Aw: return ('A-uses-target',)
    qa=list(q0); qb=list(q0); ba=dict(b0); bb=dict(b0); sa=list(s0); sb=list(s0); na=list(n0); nb=list(n0)
    Ra=random.Random(); Ra.setstate(rs); Rb=random.Random(); Rb.setstate(rs)
    for w in Aw: qb[dl]^=qb[w]
    if Ac: qb[dl]^=ONES
    psi={}; sups=set(sup)
    for n in range(s,min(len(rows),j+HOR)):
        if n in sups:
            ti=OPS[n][1][2]; qb[dl]^=qb[ti]
        pa,ka=step(qa,ba,sa,na,n,Ra); pb,kb=step(qb,bb,sb,nb,n,Rb,skip=(n==j))
        if n in sups:
            ti=OPS[n][1][2]; qb[dl]^=qb[ti]
        if n==j and dl!=tj: qb[tj]^=qb[dl]
        op,idx,a=OPS[n]
        if op=='Z_POW' and any(qa[w]!=qb[w] for w in idx): return ('rotation',n)
        k=ka if ka is not None else kb
        if k is not None:
            d=pa^pb
            if d: psi[k]=psi.get(k,0)^d
        if ba!=bb: return ('bits',n)
        if n>=j:
            Dd=[w for w in range(36) if qa[w]!=qb[w]]
            if not Dd:
                psi={k:v for k,v in psi.items() if v}
                if not psi: return ('free',n)
                qa2=list(qa); ba2=dict(ba); sa2=list(sa); na2=list(na); Ra2=random.Random(); Ra2.setstate(Ra.getstate())
                best={k:None for k in psi}; snaps=[]
                for m in range(n+1,min(len(rows),n+QH)):
                    if not sa2 and (m-n)%3==1:
                        live=[v for v in qa2 if v and v!=ONES]
                        Q=basis([ONES]+live+[x&y for x,y in itertools.combinations(live,2)]); snaps.append((Q,live))
                        for k,v in psi.items():
                            if best[k]!=0 and red(Q,v)==0: best[k]=0
                        if all(b==0 for b in best.values()): break
                    step(qa2,ba2,sa2,na2,m,Ra2)
                nf=[k for k in psi if best[k]!=0]
                c=sum(0.5**len(k) for k in nf)
                return ('phase',n,round(c,4),len(nf))
    return ('long',n)
def job(arg):
    rel,dw=arg; return (rel,dw),[trial(rel,sd,dw=dw) for sd in D.SEEDS]
if __name__=='__main__':
    import collections
    print('relations',len(RELS),'>=5 products',sum(1 for r in RELS if len(r[2])>=4),flush=True)
    cnt=collections.Counter(); out=[]
    with Pool(4) as p:
        for (rel,dw),res in p.imap_unordered(job,[(r,d) for r in RELS for d in [None]+list(range(36))],chunksize=4):
            cnt[tuple(r[0] for r in res)]+=1; out.append((rel,res))
            if all(r[0] in('free','phase') for r in res):
                c=max(r[2] if r[0]=='phase' else 0 for r in res); wj=W[rel[0]-23]
                print('CAND',rel[0],'d',dw,rel[1],len(rel[2]),'w',round(wj,3),'phasecost>=',c,res,flush=True)
    print(cnt.most_common())
    pickle.dump(out,open('rel3.pkl','wb'))
