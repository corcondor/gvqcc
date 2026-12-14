# 4線以内に収まる有料ゲートの塊を、可換な範囲で寄せ集めて作り、3ゲート以内の表と照合して有料数が減るか調べる
import sys, pickle, itertools, collections
sys.path.insert(0,'/home/claude/e36t'); sys.path.insert(0,'/home/claude/e36q')
from rw import *
import sim
items=parse(sim.rows)
gates,DB=pickle.load(open('/home/claude/e36t/db4.pkl','rb'))
best={s:min(c for c,_ in v) for s,v in DB.items()}
OPN={'CCX','CX','X','SWAP','CSWAP','CZ','CCZ','Z'}
def ok(g): return (not g.block) and g.op in OPN and not g.cond
def signature(seq,U):
    m={w:k for k,w in enumerate(U)}
    perm=list(range(16)); sgn=[1]*16
    for g in seq:
        for s in range(16):
            st={w:(perm[s]>>m[w])&1 for w in U}
            sg=sim_small(g,st,0)
            perm[s]=sum(st[w]<<m[w] for w in U); sgn[s]*=sg
    return (tuple(perm),tuple(sgn))
WIN=int(sys.argv[1]) if len(sys.argv)>1 else 60
found=[]; nclus=0
for i,g in enumerate(items):
    if not (g.paid and ok(g)): continue
    S=[g]; U=set(wires(g)); skipped=[]
    for j in range(i+1,min(len(items),i+WIN)):
        h=items[j]
        wh=wires(h)
        if not (wh & U) and not (h.bits_w and any(x.bits_r for x in S)): 
            skipped.append(h); continue
        if ok(h) and len(U|wh)<=4 and all(commute(h,x) for x in skipped if wires(x)&wh or x.block or x.op in('HMR','Z_POW')):
            S.append(h); U|=wh
            if len(S)>=2 and sum(x.paid for x in S)>=2:
                UU=sorted(U)+[w for w in range(100,104)][:4-len(U)]
                sg=signature(S,sorted(U)) if len(U)==4 else None
                if sg is None:
                    # 4線に満たないときは空き線を足して判定
                    pad=[w for w in range(36) if w not in U][:4-len(U)]
                    sg=signature(S,sorted(U)+pad)
                nclus+=1
                c=sum(x.paid for x in S)
                if sg in best and best[sg]<c: found.append((i,j,c,best[sg],[x.text[0] for x in S]))
        else:
            skipped.append(h)
            if len(skipped)>WIN: break
print('clusters checked',nclus,'reductions',len(found))
for f in found[:20]: print(f)
