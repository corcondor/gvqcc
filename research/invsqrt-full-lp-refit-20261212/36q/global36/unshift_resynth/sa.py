# 焼きなまし：入口座標の制御付き基本変換の列 (f,u,v) を変形し、出口と自由な線形写像で一致させたまま本数を減らす。
# 悪化（不一致や本数増）も確率的に受け入れる。
import sys, random, math, time, json
sys.path.insert(0,'/home/claude/e36s'); sys.path.insert(0,'/home/claude/e36q')
from tv import *
from cubic import simulate
A,B=19805,19935
seed=int(sys.argv[1]); ITER=int(sys.argv[2]); LAM=float(sys.argv[3]); T0=float(sys.argv[4])
rnd=random.Random(seed)
SEL=[9,13,17,23,25,28,29]
gates0,Qf=extract(A,B)
# 標本：選択値ごとに偏りなく取る
xs=sim.sample(1<<16); NS=len(xs)
S,E=simulate(xs,None,lo=A,hi=B,keep=True)
def unpack(v):
    return np.unpackbits(np.frombuffer(v.to_bytes((NS+7)//8,'little'),dtype=np.uint8),bitorder='little')[:NS]
In=np.array([unpack(v) for v in S[A]]); Out=np.array([unpack(v) for v in S[B]])
sel=In[SEL].T; keys,inv_=np.unique(sel,axis=0,return_inverse=True)
rows=[]
for k in range(len(keys)):
    idx=np.nonzero(inv_==k)[0]; rnd.shuffle(idx:=list(idx)); rows+=idx[:60]
rows=sorted(rows); R=len(rows)
def colbits(M):
    out=[]
    for i in range(M.shape[0]):
        b=M[i,rows]; out.append(int(''.join(map(str,b[::-1])),2) if b.any() else 0)
    return out
ONES=(1<<R)-1
Xc=colbits(In)+[ONES]       # 入口 36 線 + 定数
Yc=colbits(Out)
ACT=[i for i in range(36) if not np.array_equal(In[i],Out[i])]+[7,14]
DATA=sorted(set(ACT)-set(SEL))
print('rows',R,'data',DATA,flush=True)
def apply(gates):
    c=list(Xc)
    for f,u,v in gates:
        fx=0
        for i in f: fx^=c[i]
        vx=0
        for j in v: vx^=c[j]
        m=fx&vx
        if m:
            for i in u: c[i]^=m
    return c
def rank_cols(cols):
    # cols: list of R-bit ints（列）; 行簡約で階数
    basis={}
    r=0
    for x in cols:
        while x:
            p=x.bit_length()-1
            if p in basis: x^=basis[p]
            else: basis[p]=x; r+=1; break
    return r
def mismatch(gates):
    c=apply(gates)
    # 自由な写像：出口 Y を特徴 c の線形結合で表せるか。表せない次元の数
    rf=rank_cols(c)
    return rank_cols(c+Yc)-rf
def tolist(g):
    f,u,v=g
    return (tuple(int(i) for i in np.nonzero(f)[0]),tuple(int(i) for i in np.nonzero(u)[0]),tuple(int(i) for i in np.nonzero(v)[0]))
G=[tolist(g) for g in gates0]
m0=mismatch(G); print('initial gates',len(G),'mismatch',m0,flush=True)
FCH=SEL+[CONST]
def dot(a,b): return len(set(a)&set(b))%2
def valid(g):
    f,u,v=g
    if not u or not v: return False
    fl=[i for i in f if i!=CONST]
    if not fl: return False
    if dot(v,u) or dot(fl,u): return False
    if set(u)&set(SEL): return False
    return True
def symdiff(a,i): 
    s=set(a); s^={i}; return tuple(sorted(s))
def mutate(G):
    G=list(G); r=rnd.random()
    if r<0.12 and len(G)>0:
        del G[rnd.randrange(len(G))]
    elif r<0.22 and len(G)>1:
        k=rnd.randrange(len(G)-1); G[k],G[k+1]=G[k+1],G[k]
    elif r<0.30:
        # 新しいゲートを挿入
        for _ in range(50):
            f=tuple(sorted(rnd.sample(FCH,rnd.randint(1,4))))
            a=rnd.choice(DATA); b=rnd.choice(DATA)
            if a==b: continue
            g=(f,(b,),(a,)) if rnd.random()<0.5 else (f,tuple(sorted((a,b))),tuple(sorted((a,b))))
            if valid(g): G.insert(rnd.randrange(len(G)+1),g); break
    else:
        if not G: return G
        k=rnd.randrange(len(G)); f,u,v=G[k]
        for _ in range(50):
            t=rnd.random()
            if t<0.4: g=(symdiff(f,rnd.choice(FCH)),u,v)
            elif t<0.7: g=(f,symdiff(u,rnd.choice(DATA)),v)
            else: g=(f,u,symdiff(v,rnd.choice(DATA+[CONST])))
            if valid(g): G[k]=g; break
    return G
def energy(G,m): return len(G)+LAM*m
cur=G; cm=m0; ce=energy(cur,cm)
best={len(G):list(G)}
t0=time.time()
for it in range(ITER):
    T=T0
    nG=mutate(cur); nm=mismatch(nG); ne=energy(nG,nm)
    if ne<=ce or rnd.random()<math.exp(-(ne-ce)/T):
        cur,cm,ce=nG,nm,ne
        if cm==0 and (len(cur) not in best):
            nb=len(cur)<min(best); best[len(cur)]=list(cur)
            if nb:
                print('it',it,'exact with',len(cur),'gates',flush=True)
                json.dump({str(k):v for k,v in best.items()},open('sa_best_%d.json'%seed,'w'))
    if it%20000==0: print('it',it,'T %.2f'%T,'cur',len(cur),'mis',cm,'best',min(best),'%.0fs'%(time.time()-t0),flush=True)
json.dump({str(k):v for k,v in best.items()},open('sa_best_%d.json'%seed,'w'))
print('best exact',min(best))
