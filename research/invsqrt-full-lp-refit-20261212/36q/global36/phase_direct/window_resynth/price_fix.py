# ccxfix 候補の正しい値付け：修正 CCX と CX を実際に入れて先まで進め、条件ごとの位相を
# 後の時点の 2 次式（無料）／2 次式＋3 線積 1 個（CCZ 1 個）／それ以外（不可）に分け、条件の確率を実測で掛ける
import sys,ast,itertools,random
sys.argv=[sys.argv[0]]+sys.argv[1:]
import del4 as D
from del4 import *
def solve_lin(Lvecs,target):
    # target を Lvecs の線形結合で表す係数を返す
    piv={}  # pivot -> (vec, mask)
    for i,v in enumerate(Lvecs):
        m=1<<i
        while v:
            p=v.bit_length()-1
            if p in piv: v^=piv[p][0]; m^=piv[p][1]
            else: piv[p]=(v,m); break
    t=target; m=0
    while t:
        p=t.bit_length()-1
        if p not in piv: return None
        t^=piv[p][0]; m^=piv[p][1]
    return m
def price(S,sd,QH=3000):
    res=trial(S,sd)
    if res[0]!='ccxfix': return res[0],None
    n=res[1]; t,a_,b_,al,be,psi=res[2]
    S=sorted(S); g=S[0]
    q0,b0,s0,n0,rs=STATE[(sd,g)]
    qa=list(q0); ba=dict(b0); sa=list(s0); na=list(n0); Ra=random.Random(); Ra.setstate(rs)
    for m in range(g,n+1): step(qa,ba,sa,na,m,Ra)
    # qa: 元の回路の n 行直後。以降は両者同じなので qa だけ進めて値付け
    probs={}
    out={}; todo=dict(psi)
    best={k:None for k in todo}; snaps=[]
    qa2=list(qa); ba2=dict(ba); sa2=list(sa); na2=list(na)
    for m in range(n+1,min(len(rows),n+QH)):
        if not sa2:
            live=[v for v in qa2 if v and v!=ONES]
            Q=basis([ONES]+live+[x&y for x,y in itertools.combinations(live,2)])
            for k,v in todo.items():
                if best[k]!=0 and red(Q,v)==0: best[k]=0
            if (m-n)%7==1: snaps.append((Q,live))
            if all(b==0 for b in best.values()): break
        step(qa2,ba2,sa2,na2,m,Ra)
    for k in todo:
        if best[k]==0: continue
        for Q,live in snaps:
            r=red(Q,todo[k]); hit=False
            for x,y,z in itertools.combinations(live,3):
                if red(Q,x&y&z)==r: hit=True; break
            if hit: best[k]=1; break
    c=0.0; detail=[]
    for k in todo:
        if best[k]==0: continue
        if best[k] is None: return 'unpriceable',(k,)
        pc=ONES
        for nm in k: pc&=ba2.get(nm,0) if nm in ba2 else 0
        # 条件ビットは後で反転されうるので、修理時点 n の値で数える
        pc=ONES
        for nm in k: pc&=ba.get(nm,0)
        p=bin(pc).count('1')/NS; c+=p; detail.append((k,round(p,3)))
    return 'priced',(round(c,4),detail,(n,t,a_,b_,al,be))
if __name__=='__main__':
    cands=ast.literal_eval(open(sys.argv[1]).read())
    for S in cands:
        wS=sum(W[n-23] for n in S)
        rs=[price(tuple(S),sd) for sd in SEEDS]
        print(S,round(wS-1,4),rs,flush=True)
