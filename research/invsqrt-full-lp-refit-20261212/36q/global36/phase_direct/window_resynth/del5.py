# ゲートを消し（広がりの上限なし）、差分が全部 HMR で消えるまで追う。位相差をビット条件ごとに分け、
# 各条件の位相が「後の時点の 2 次式」か「2 次式＋3 線積 1 個」かを調べ、補正の費用（条件確率×3 次項の数）と比べる
import sys,pickle,random,itertools,json; sys.path.insert(0,'/home/claude/b1/q24')
from sim2 import load,sample,pack,H
from multiprocessing import Pool
rows=load('/home/claude/b1/data/parent.kmb')
W=json.load(open('/tmp/b1_w19.json'))['w']
def parse(n):
    op,*a=rows[n].split(); return op,[int(t[1:]) for t in a if t.startswith('q')],a
OPS=[parse(n) for n in range(len(rows))]
P=[n for n in range(H,len(rows)) if OPS[n][0] in('CCX','CSWAP')]
SEEDS=[1,2]
xs=sample(2500,seed=41); NS=len(xs); ONES=(1<<NS)-1
def step(q,bits,stack,names,n,R,skip=False):
    op,idx,a=OPS[n]; c=ONES
    for s in stack: c&=s
    key=list(names)
    if 'if' in a: c&=bits.get(a[-1],0); key.append(a[-1])
    if op=='PUSH_CONDITION': stack.append(bits.get(a[-1],0)); names.append(a[-1]); return 0,None
    if op=='POP_CONDITION': stack.pop(); names.pop(); return 0,None
    if op=='BIT_INVERT': bits[a[0]]=bits.get(a[0],0)^c; return 0,None
    if skip: return 0,None
    k=tuple(sorted(key))
    if op=='Z': return q[idx[0]]&c,k
    if op=='CZ': return q[idx[0]]&q[idx[1]]&c,k
    if op=='CCZ': return q[idx[0]]&q[idx[1]]&q[idx[2]]&c,k
    if op=='CX': q[idx[1]]^=q[idx[0]]&c
    elif op=='CCX': q[idx[2]]^=q[idx[0]]&q[idx[1]]&c
    elif op=='X': q[idx[0]]^=c
    elif op=='SWAP':
        x,y=idx; m=(q[x]^q[y])&c; q[x]^=m; q[y]^=m
    elif op=='CSWAP':
        kk,x,y=idx; m=(q[x]^q[y])&q[kk]&c; q[x]^=m; q[y]^=m
    elif op=='HMR':
        w=idx[0]; r=R.getrandbits(NS); bits[a[1]]=(bits.get(a[1],0)&~c)|(r&c)
        v=q[w]&c; q[w]&=~c; return v,tuple(sorted(key+[a[1]]))   # 位相は m·v（m はビット a[1]）
    return 0,None
STATE={}
for sd in SEEDS:
    R0=random.Random(sd); q=[pack((xs>>j)&1) for j in range(22)]+[0]*14; bits={}; stack=[]; names=[]
    Pset=set(P)
    for n in range(H,len(rows)):
        if n in Pset: STATE[(sd,n)]=(list(q),dict(bits),list(stack),list(names),R0.getstate())
        step(q,bits,stack,names,n,R0)
def basis(vecs):
    piv={}
    for v in vecs:
        while v:
            p=v.bit_length()-1
            if p in piv: v^=piv[p]
            else: piv[p]=v; break
    return piv
def red(piv,t):
    while t:
        p=t.bit_length()-1
        if p in piv: t^=piv[p]
        else: return t
    return 0
def trial(S,sd,HOR=4000,QH=500):
    S=sorted(S); g=S[0]; WS=sum(W[n-23] for n in S)
    q0,b0,s0,n0,rs=STATE[(sd,g)]
    qa=list(q0); qb=list(q0); ba=dict(b0); bb=dict(b0); sa=list(s0); sb=list(s0); na=list(n0); nb=list(n0)
    Ra=random.Random(); Ra.setstate(rs); Rb=random.Random(); Rb.setstate(rs)
    psi={}; Sset=set(S); last=S[-1]; maxD=0
    for n in range(g,min(len(rows),last+HOR)):
        pa,ka=step(qa,ba,sa,na,n,Ra); pb,kb=step(qb,bb,sb,nb,n,Rb,skip=(n in Sset))
        op,idx,a=OPS[n]
        if op=='Z_POW' and any(qa[w]!=qb[w] for w in idx): return ('rotation',n,None)
        if ka is not None or kb is not None:
            k=ka if ka is not None else kb
            # HMR の位相は m·v：m は両方で同じ乱数なので、v の差を条件付きで数える
            d=pa^pb
            if d: psi[k]=psi.get(k,0)^d
        if ba!=bb: return ('bits',n,None)
        if n>=last:
            D=[w for w in range(36) if qa[w]!=qb[w]]; maxD=max(maxD,len(D))
            if len(D)==2 and not sb and n+1<len(rows) and REPAIR and len(S)>=3:
                fx=[]
                for t in D:
                    u=[w for w in D if w!=t][0]
                    dl=qa[t]^qb[t]
                    oth=[w for w in range(36) if w not in D and qb[w]]
                    Lb=basis([ONES]+[qb[w] for w in oth])
                    f=None
                    if red(Lb,dl)==0: f=('lin',)
                    else:
                        for a_,b_ in itertools.combinations(oth,2):
                            for al in (0,ONES):
                                for be in (0,ONES):
                                    if f is None and red(Lb,dl^((qb[a_]^al)&(qb[b_]^be)))==0: f=(a_,b_,al!=0,be!=0)
                    if f is None: break
                    fx.append((t,)+f)
                else:
                    nc=sum(1 for f in fx if f[1]!='lin')
                    return ('ccxfix2',n,(fx,nc,{k:v for k,v in psi.items() if v}))
            if len(D)==1 and not sb and n+1<len(rows) and REPAIR:
                t=D[0]; dl=qa[t]^qb[t]
                oth=[w for w in range(36) if w!=t and qb[w]]
                Lb=basis([ONES]+[qb[w] for w in oth])
                if red(Lb,dl)==0: return ('linfix',n,{k:v for k,v in psi.items() if v})
                for a_,b_ in itertools.combinations(oth,2):
                    for al in (0,ONES):
                        for be in (0,ONES):
                            if red(Lb,dl^((qb[a_]^al)&(qb[b_]^be)))==0:
                                return ('ccxfix',n,(t,a_,b_,al!=0,be!=0,{k:v for k,v in psi.items() if v}))
            if not D:
                psi={k:v for k,v in psi.items() if v}
                if not psi: return ('free',n,{})
                # 各条件の位相：後の時点の 2 次式か、＋3 線積 1 個か
                qa2=list(qa); ba2=dict(ba); sa2=list(sa); na2=list(na); Ra2=random.Random(); Ra2.setstate(Ra.getstate())
                todo=dict(psi); best={k:None for k in todo}; snaps=[]
                for m in range(n+1,min(len(rows),n+QH)):
                    if not sa2 and (m-n)%3==1:
                        live=[v for v in qa2 if v and v!=ONES]
                        Q=basis([ONES]+live+[x&y for x,y in itertools.combinations(live,2)])
                        snaps.append((Q,live))
                        for k,v in todo.items():
                            if best[k]!=0 and red(Q,v)==0: best[k]=0
                        if all(b==0 for b in best.values()): break
                    step(qa2,ba2,sa2,na2,m,Ra2)
                nf=[k for k in todo if best[k]!=0]
                if sum(0.5**len(k) for k in nf)>=WS-1e-9: return ('phase-dear',n,{k:best[k] for k in todo})
                for k in nf:
                    for Q,live in snaps[::5]:
                        r=red(Q,todo[k]); hit=False
                        for x,y,z in itertools.combinations(live,3):
                            if red(Q,x&y&z)==r: hit=True; break
                        if hit: best[k]=1; break
                return ('phase',n,{k:best[k] for k in todo})
    return ('long',n,maxD)
def cost(info):
    c=0.0
    for k,b in info.items():
        if b==0: continue
        if b is None: return None
        c+=0.5**len(k)
    return c
REPAIR=True
def job(S):
    return S,[trial(S,sd) for sd in SEEDS]
if __name__=='__main__':
    import collections
    import os
    mode=sys.argv[1]
    if mode=='single': cands=[(g,) for g in P]
    elif mode=='consec':
        K=int(sys.argv[2]); cands=[tuple(P[i:i+K]) for i in range(len(P)-K+1)]
    elif mode=='triple':
        Wd=int(sys.argv[2]); cands=[(P[i],P[j],P[k]) for i in range(len(P)) for j in range(i+1,len(P)) if P[j]-P[i]<=Wd for k in range(j+1,len(P)) if P[k]-P[i]<=Wd]
        mw=int(os.environ.get('MINW',0)); cands=[c for c in cands if c[-1]-c[0]>mw]
    elif mode=='quad':
        import bisect
        Wd=int(sys.argv[2]); cands=[]
        for i in range(len(P)):
            j=bisect.bisect_right(P,P[i]+Wd)
            for c3 in itertools.combinations(P[i+1:j],3): cands.append((P[i],)+c3)
    elif mode=='list':
        import ast; cands=[tuple(x) for x in ast.literal_eval(open(sys.argv[2]).read())]
    else:
        Wd=int(sys.argv[2]); cands=[(P[i],P[j]) for i in range(len(P)) for j in range(i+1,len(P)) if P[j]-P[i]<=Wd]
    import os
    lo,hi=int(os.environ.get('LO',0)),int(os.environ.get('HI',10**9)); cands=cands[lo:hi]
    print('candidates',len(cands),flush=True)
    good=[]; cnt=collections.Counter(); done_n=[0]
    with Pool(4) as p:
        for S,out in p.imap_unordered(job,cands,chunksize=8):
            cnt[tuple(o[0] for o in out)]+=1; done_n[0]+=1
            if done_n[0]%100==0: print('progress',done_n[0],flush=True)
            if all(o[0]=='ccxfix2' for o in out):
                wS=sum(W[n-23] for n in S); nc=max(o[2][1] for o in out)
                cs=[cost(o[2][2]) for o in out]
                print('REPAIR2',round(wS-nc,4),S,nc,cs,flush=True)
                if all(c is not None for c in cs) and wS-nc-max(cs)>1e-9: good.append((round(wS-nc-max(cs),4),S,out)); print('GOOD-R2',S,flush=True)
            if all(o[0] in('ccxfix','linfix') for o in out):
                ps=[o[2][-1] if o[0]=='ccxfix' else o[2] for o in out]
                wS=sum(W[n-23] for n in S); ins=1.0 if out[0][0]=='ccxfix' else 0.0
                print('REPAIR',round(wS-ins,4),S,[rows[n] for n in S],[(o[0],o[1],o[2][:5] if o[0]=='ccxfix' else None,len(p)) for o,p in zip(out,ps)],flush=True)
                if wS-ins>1e-9 and all(len(p)==0 for p in ps): good.append((round(wS-ins,4),S,out)); print('GOOD-REPAIR',S,flush=True)
                elif wS-ins>1e-9:
                    cs=[cost(p) for p in ps]
                    print('PRICED',S,round(wS-ins,4),cs,flush=True)
                    if all(c is not None for c in cs) and wS-ins-max(cs)>1e-9:
                        good.append((round(wS-ins-max(cs),4),S,out)); print('GOOD-PRICED',S,flush=True)
            if all(o[0] in('free','phase') for o in out):
                cs=[cost(o[2]) if o[0]=='phase' else 0.0 for o in out]
                if all(c is not None for c in cs):
                    wS=sum(W[n-23] for n in S); sav=wS-max(cs)
                    if sav>1e-9: good.append((round(sav,4),S,[rows[n] for n in S],out)); print('GOOD',good[-1],flush=True)
    print(cnt.most_common(15))
    good.sort(reverse=True)
    print('positive-saving candidates',len(good))
    pickle.dump(good,open('del3_%s_%d.pkl'%('_'.join(sys.argv[1:]),lo),'wb'))
