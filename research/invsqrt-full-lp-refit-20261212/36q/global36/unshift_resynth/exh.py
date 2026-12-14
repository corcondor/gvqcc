# ブロックの積を k 本の制御付き基本変換で置き換えられるかを総当たりで調べる（他のブロックの積はそのまま）
import sys, itertools, json, time
sys.path.insert(0,'/home/claude/e36s'); sys.path.insert(0,'/home/claude/e36q')
import numpy as np
from tv import extract, CONST, N
import sim
from cubic import simulate
A,B=19805,19935
BLK=tuple(int(x) for x in sys.argv[1].split(','))   # ブロックの線
K=int(sys.argv[2])
QUAD=len(sys.argv)>3 and sys.argv[3]=='quad'
SEL=[9,13,17,23,25,28,29]
gates0,Qf=extract(A,B)
G=[(tuple(np.nonzero(f)[0]),tuple(np.nonzero(u)[0]),tuple(np.nonzero(v)[0])) for f,u,v in gates0]
inblk=[i for i,(f,u,v) in enumerate(G) if set(u)<=set(BLK) and set(v)<=set(BLK)]
print('block gates',inblk)
pos=inblk[0]
rest=[g for i,g in enumerate(G) if i not in inblk]
xs=sim.sample(1<<16); NS=len(xs)
S,E=simulate(xs,None,lo=A,hi=B,keep=True)
def unpack(v): return np.unpackbits(np.frombuffer(v.to_bytes((NS+7)//8,'little'),dtype=np.uint8),bitorder='little')[:NS]
In=np.array([unpack(v) for v in S[A]]); Out=np.array([unpack(v) for v in S[B]])
sel=In[SEL].T; keys,inv_=np.unique(sel,axis=0,return_inverse=True)
import random; rnd=random.Random(5)
rows=[]
for k in range(len(keys)):
    idx=list(np.nonzero(inv_==k)[0]); rnd.shuffle(idx); rows+=idx[:80]
rows=sorted(rows); R=len(rows); ONES=(1<<R)-1
def colbits(M): return [int(''.join(map(str,M[i,rows][::-1])),2) if M[i,rows].any() else 0 for i in range(M.shape[0])]
Xc=colbits(In)+[ONES]; Yc=colbits(Out)
def apply(gates,c=None):
    c=list(Xc) if c is None else list(c)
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
    basis={}; r=0
    for x in cols:
        while x:
            p=x.bit_length()-1
            if p in basis: x^=basis[p]
            else: basis[p]=x; r+=1; break
    return r
def mismatch_state(c): return rank_cols(c+Yc)-rank_cols(c)
pre=apply(rest[:pos]); post=rest[pos:]
print('orig mismatch',mismatch_state(apply(post,apply([G[i] for i in inblk],pre))))
# f の候補：選択線の非定数アフィン関数を、11 点での値の型で重複除去
fcands={}
for mask in range(1,1<<8):
    f=tuple([SEL[i] for i in range(7) if mask>>i&1]+([CONST] if mask>>7&1 else []))
    if not any(i!=CONST for i in f): continue
    pat=tuple(int(sum(keys[k][SEL.index(i)] for i in f if i!=CONST)+(CONST in f))%2 for k in range(len(keys)))
    if len(set(pat))==1: continue
    fcands.setdefault(pat,f)
FL=list(fcands.values())
if QUAD:
    # 2つのアフィン関数の積（1積で前計算し、使い回す想定）。費用は別に数える
    pass
print('distinct affine controls',len(FL))
# 基本変換：ブロック内の u, v（定数は v にのみ）
bl=list(BLK)
vecs=[tuple(x for x,b in zip(bl,bits) if b) for bits in itertools.product([0,1],repeat=len(bl)) if any(bits)]
TV=[]
for u in vecs:
    for v in vecs+[vv+(CONST,) for vv in vecs]:
        if len(set(u)&set(v) - {CONST})%2==0: TV.append((u,v))
print('transvections',len(TV))
cnt=0; found=[]
t0=time.time()
opts=[(f,u,v) for f in FL for (u,v) in TV]
print('options per gate',len(opts),flush=True)
def search(prefix_state,depth,seq):
    global cnt
    if depth==0:
        cnt+=1
        if mismatch_state(apply(post,prefix_state))==0:
            found.append(list(seq)); print('FOUND',seq,flush=True); return True
        return False
    for g in opts:
        st=apply([g],prefix_state)
        if search(st,depth-1,seq+[g]) and len(found)>=3: return True
    return False
search(pre,K,[])
print('checked',cnt,'found',len(found),'%.0fs'%(time.time()-t0))
json.dump(found,open('exh_%s_%d.json'%('_'.join(map(str,BLK)),K),'w'))
