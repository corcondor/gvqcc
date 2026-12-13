# del4p の値付けを直したもの。
# 位相差は「実際に効く条件の標本集合（マスク）」ごとに集める。HMR の位相 m·v は v に測定ビット m のマスクを掛ける。
# 判定は条件マスク M に絞って行う：v が後の時点 t の 2 次式（M 上で）なら無料、2 次式＋3 線積 1 個なら CCZ 1 個（費用 |M|/N）。
import sys,os,pickle,random,itertools,json,collections,bisect; sys.path.insert(0,'/home/claude/b1/q24')
from sim2 import load,sample,pack,H
from multiprocessing import Pool
rows=load('/home/claude/b1/data/parent.kmb')
W=json.load(open('/tmp/b1_w19.json'))['w']
def parse(n):
    op,*a=rows[n].split(); return op,[int(t[1:]) for t in a if t.startswith('q')],a
OPS=[parse(n) for n in range(len(rows))]
P=[n for n in range(H,len(rows)) if OPS[n][0] in('CCX','CSWAP')]
SEEDS=[1,2]
NSAMP=int(os.environ.get('NSAMP',2500))
xs=sample(NSAMP,seed=41); NS=len(xs); ONES=(1<<NS)-1
def step(q,bits,stack,n,R,skip=False):
    op,idx,a=OPS[n]; c=ONES
    for s in stack: c&=s
    if 'if' in a: c&=bits.get(a[-1],0)
    if op=='PUSH_CONDITION': stack.append(bits.get(a[-1],0)); return 0,None
    if op=='POP_CONDITION': stack.pop(); return 0,None
    if op=='BIT_INVERT': bits[a[0]]=bits.get(a[0],0)^c; return 0,None
    if skip: return 0,None
    if op=='Z': return q[idx[0]]&c,c
    if op=='CZ': return q[idx[0]]&q[idx[1]]&c,c
    if op=='CCZ': return q[idx[0]]&q[idx[1]]&q[idx[2]]&c,c
    if op=='CX': q[idx[1]]^=q[idx[0]]&c
    elif op=='CCX': q[idx[2]]^=q[idx[0]]&q[idx[1]]&c
    elif op=='X': q[idx[0]]^=c
    elif op=='SWAP':
        x,y=idx; m=(q[x]^q[y])&c; q[x]^=m; q[y]^=m
    elif op=='CSWAP':
        kk,x,y=idx; m=(q[x]^q[y])&q[kk]&c; q[x]^=m; q[y]^=m
    elif op=='HMR':
        w=idx[0]; r=R.getrandbits(NS); bits[a[1]]=(bits.get(a[1],0)&~c)|(r&c)
        M=r&c; v=q[w]&M; q[w]&=~c; return v,M
    return 0,None
STATE={}
for sd in SEEDS:
    R0=random.Random(sd); q=[pack((xs>>j)&1) for j in range(22)]+[0]*14; bits={}; stack=[]
    Pset=set(P)
    for n in range(H,len(rows)):
        if n in Pset: STATE[(sd,n)]=(list(q),dict(bits),list(stack),R0.getstate())
        step(q,bits,stack,n,R0)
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
def addkey(psi,M,d):
    if d: psi[M]=psi.get(M,0)^d
MARGIN=int(os.environ.get('MARGIN',100))
UNDER=set()
THIN=int(os.environ.get('THIN',900))
def price(psi,qa,ba,sa,Ra,n,budget,QH=600):
    UNDER.clear()
    # psi: {マスク: 位相差}。qa…は n 行直後の状態（両回路で同じ）。費用を返す（None=不可）
    psi={k:v for k,v in psi.items() if v}
    if not psi: return 0.0,{'under':0}
    q2=list(qa); b2=dict(ba); s2=list(sa); R2=random.Random(); R2.setstate(Ra.getstate())
    best={k:None for k in psi}; snaps=[]
    for m in range(n+1,min(len(rows),n+QH)):
        if not s2 and ((m-n)%2==1 if m-n<100 else (m-n)%10==1):
            live=[v for v in q2 if v and v!=ONES]
            gens=[ONES]+live+[x&y for x,y in itertools.combinations(live,2)]
            for k,v in psi.items():
                if best[k]==0: continue
                Q=basis([g&k for g in gens])
                if red(Q,v)==0:
                    best[k]=0
                    if len(Q)+MARGIN>bin(k).count('1'): UNDER.add(k)
            if (m-n)%10==1: snaps.append(live)
            if all(b==0 for b in best.values()): break
        step(q2,b2,s2,m,R2)
    nf=[k for k in psi if best[k]!=0]
    c=sum(bin(k).count('1')/NS for k in nf)
    if c>=budget-1e-9: return None,{'dear':round(c,4)}
    for k in nf:
        if bin(k).count('1')<THIN:
            UNDER.add(k); best[k]=1; continue
        for live in snaps[::2]:
            gens=[ONES]+live+[x&y for x,y in itertools.combinations(live,2)]
            Q=basis([g&k for g in gens]); r=red(Q,psi[k]); hit=False
            if len(Q)+MARGIN>bin(k).count('1'): UNDER.add(k)
            for x,y,z in itertools.combinations(live,3):
                if red(Q,x&y&z&k)==r: hit=True; break
            if hit: best[k]=1; break
        if best[k] is None: return None,{'unpriceable':bin(k).count('1')/NS}
    return c,{'under':len(UNDER),**{round(bin(k).count('1')/NS,4):best[k] for k in psi}}
def trial(S,sd,HOR=4000):
    S=sorted(S); g=S[0]; WS=sum(W[n-23] for n in S)
    q0,b0,s0,rs=STATE[(sd,g)]
    qa=list(q0); qb=list(q0); ba=dict(b0); bb=dict(b0); sa=list(s0); sb=list(s0)
    Ra=random.Random(); Ra.setstate(rs); Rb=random.Random(); Rb.setstate(rs)
    psi={}; Sset=set(S); last=S[-1]
    for n in range(g,min(len(rows),last+HOR)):
        pa,ka=step(qa,ba,sa,n,Ra); pb,kb=step(qb,bb,sb,n,Rb,skip=(n in Sset))
        op,idx,a=OPS[n]
        if op=='Z_POW' and any(qa[w]!=qb[w] for w in idx): return ('rotation',n,None)
        if ka is not None or kb is not None:
            k=ka if ka is not None else kb
            addkey(psi,k,pa^pb)
        if ba!=bb: return ('bits',n,None)
        if n>=last:
            D=[w for w in range(36) if qa[w]!=qb[w]]
            if not D:
                c,info=price(psi,qa,ba,sa,Ra,n,WS)
                return ('free' if c==0 else 'phase',n,(0.0 if c is None and False else c,info))
            if 1<=len(D)<=2 and not sb and n+1<len(rows):
                nc=0; ok=True
                for t in D:
                    dl=qa[t]^qb[t]; oth=[w for w in range(36) if w not in D and qb[w]]
                    Lb=basis([ONES]+[qb[w] for w in oth])
                    if red(Lb,dl)==0: continue
                    f=False
                    for a_,b_ in itertools.combinations(oth,2):
                        for al in (0,ONES):
                            for be in (0,ONES):
                                if not f and red(Lb,dl^((qb[a_]^al)&(qb[b_]^be)))==0: f=True
                        if f: break
                    if not f: ok=False; break
                    nc+=1
                if ok and WS-nc>1e-9:
                    c,info=price(psi,qa,ba,sa,Ra,n,WS-nc)
                    return ('fix%d'%nc,n,(c,info))
    return ('long',n,None)
def job(S):
    return S,[trial(S,sd) for sd in SEEDS]
if __name__=='__main__':
    mode=sys.argv[1]
    if mode=='single': cands=[(g,) for g in P]
    elif mode=='consec':
        K=int(sys.argv[2]); cands=[tuple(P[i:i+K]) for i in range(len(P)-K+1)]
    elif mode=='pair':
        Wd=int(sys.argv[2]); cands=[(P[i],P[j]) for i in range(len(P)) for j in range(i+1,len(P)) if P[j]-P[i]<=Wd]
    elif mode=='triple':
        Wd=int(sys.argv[2]); cands=[]
        for i in range(len(P)):
            j=bisect.bisect_right(P,P[i]+Wd)
            for c2 in itertools.combinations(P[i+1:j],2): cands.append((P[i],)+c2)
    elif mode=='list':
        import ast; cands=[tuple(x) for x in ast.literal_eval(open(sys.argv[2]).read())]
    lo,hi=int(os.environ.get('LO',0)),int(os.environ.get('HI',10**9)); cands=cands[lo:hi]
    print('candidates',len(cands),flush=True)
    good=[]; cnt=collections.Counter(); done=0
    with Pool(int(os.environ.get('NP',4))) as p:
        for S,out in p.imap_unordered(job,cands,chunksize=4):
            cnt[tuple(o[0] for o in out)]+=1; done+=1
            if done%100==0: print('progress',done,flush=True)
            if all(o[0] in('free','phase','fix0','fix1','fix2') for o in out) and all(o[2][0] is not None for o in out):
                wS=sum(W[n-23] for n in S)
                nc=max(int(o[0][3]) if o[0].startswith('fix') else 0 for o in out)
                sav=wS-nc-max(o[2][0] for o in out)
                print('CAND',round(sav,4),S,[(o[0],o[1],o[2]) for o in out],flush=True)
                und=any(o[2][1].get('under',0) for o in out)
                if sav>1e-9 and not und: good.append((round(sav,4),S)); print('GOOD',round(sav,4),S,flush=True)
                elif sav>1e-9: print('UNDER',round(sav,4),S,flush=True)
    print(cnt.most_common(20))
    good.sort(reverse=True); print('positive-saving candidates',len(good),good[:20])
