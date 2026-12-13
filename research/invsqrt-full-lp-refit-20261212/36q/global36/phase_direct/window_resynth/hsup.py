# 補正のある全 HMR ビットについて、消した値 h の台（全入力）を測る
import sys,pickle,collections,json; sys.path.insert(0,'/home/claude/b1/q24')
import numpy as np
from sim2 import load,run,H
rows=load('/home/claude/b1/data/parent.kmb')
w=json.load(open('/tmp/b1_w19.json'))['w']
stack=[]; cost=collections.defaultdict(float); hmr={}; gates=collections.defaultdict(list)
for n in range(H,len(rows)):
    op,*a=rows[n].split()
    if op=='HMR': hmr[a[1]]=n
    if op=='PUSH_CONDITION': stack.append(a[-1]); continue
    if op=='POP_CONDITION': stack.pop(); continue
    if op in('CCX','CCZ','CSWAP'):
        conds=list(stack)+([a[-1]] if 'if' in a else [])
        if conds: cost[conds[-1]]+=w[n-23]; gates[conds[-1]].append((n,op))
fix={b:c for b,c in cost.items() if b in hmr and any(op=='CCZ' for n,op in gates[b])}
xs=np.arange(1,3133453,dtype=np.uint32)
HM={hmr[b]:b for b in fix}
H_={}
def rec(n,q,bits):
    if n in HM:
        wire=int(rows[n].split()[1][1:]); H_[HM[n]]=q[wire]
run(rows,xs,record=rec,seed=1)
U=0; out=[]
for b in fix:
    h=H_[b]; U|=h; out.append((round(fix[b],3),b,hmr[b],bin(h).count('1'),[op for n,op in gates[b]].count('CCZ')))
out.sort(reverse=True)
for o in out: print(o)
print('bits',len(out),'fixcost',round(sum(fix.values()),2),'union support',bin(U).count('1'))
pickle.dump({'fix':fix,'gates':dict(gates),'hmr':hmr,'U':U},open('hsup.pkl','wb'))
