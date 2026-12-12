# 条件: 無条件HMRで消すワイヤの値が、他の生きているワイヤの線形結合(+定数)で書ける
# → HMRをCXで置き換えられ、その測定ビットに条件付けられた修正(paid)は確率0になる
import sys
s=open('/home/claude/b1/s/absorb.py').read(); s=s[:s.index("print('vars'")]
s=s.replace("KMB=sys.argv[1]; W=sys.argv[2]","KMB=sys.argv[1]; W=sys.argv[2]")
s=s.replace("    if op=='HMR':\n","    if op=='HMR' and not conds:\n        T=f[qs[0]]&~1\n        oth=[(i,f[i]) for i in range(NQ) if i!=qs[0]]\n        HM.append((n,a[1],T==0 or inspan(T,oth) is not None))\n    if op=='HMR':\n",1)
s=s.replace("fix=[]; gates=[]","fix=[]; gates=[]; HM=[]")
exec('def inspan(L,vecs):\n    # Lがvecs(と定数1)の線形結合か。返り値: 使うインデックス集合 or None\n    basis=[]  # (pivot, vec, combo)\n    for idx,v in vecs:\n        c=1<<idx\n        for p,bv,bc in basis:\n            if v>>p&1: v^=bv; c^=bc\n        if v:\n            p=v.bit_length()-1; basis.append((p,v,c))\n    c=0; v=L&~1\n    for p,bv,bc in sorted(basis,reverse=True):\n        if v>>p&1: v^=bv; c^=bc\n    if v: return None\n    return c\n'+s)
# 各ビットに条件付けられたpaidの期待値
import collections
paidbybit=collections.defaultdict(float); st=[]
for n in range(H,len(rows)):
    op,*a=rows[n].split(); cond=a[-1] if 'if' in a else None
    if op=='PUSH_CONDITION': st.append(cond); continue
    if op=='POP_CONDITION': st.pop(); continue
    if op in('CCX','CCZ','CSWAP'):
        for b in set(st+([cond] if cond else [])): paidbybit[b]+=w[n-H]
tot=0; k=0
for n,b,ok in HM:
    if ok:
        k+=1; tot+=paidbybit[b]
        if paidbybit[b]>0: print('removable HMR',n,rows[n],'cond paid',round(paidbybit[b],3))
print('unconditional HMR',len(HM),'removable',k,'paid conditioned on them',round(tot,3))
