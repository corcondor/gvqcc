# 各有料 CCX j について、標的線 t が最後にリセットされた直後 s を窓の始点にして、
# p_j = A(s) + Σ p_i（s<i<j）の関係を探し、CXの写しだけで実現できるか（delta2.check）を判定
import sys, pickle, collections; sys.path.insert(0,'.'); import sim2
from delta2 import check, parse, rows
H=23
xs=sim2.sample(int(sys.argv[1]),seed=13); NS=len(xs); ONES=(1<<NS)-1
paid=[]; st=0
for n in range(H,len(rows)):
    a=rows[n].split()
    if a[0]=='PUSH_CONDITION': st+=1
    elif a[0]=='POP_CONDITION': st-=1
    elif a[0] in('CCX','CSWAP') and not st and 'if' not in a: paid.append(n)
start={}
for j in paid:
    o,q,_=parse(j)
    if o!='CCX': continue
    t=q[2]; s=None
    for n in range(j-1,H,-1):
        a=rows[n].split()
        if a[0]=='HMR' and int(a[1][1:])==t: s=n+1; break
    start[j]=s if s else H
need=set(start.values()); P=set(paid); prod={}; snap={}
def rec(n,q,b):
    if n in need: snap[n]=list(q)
    if n in P:
        a=rows[n].split(); i=[int(x[1:]) for x in a if x.startswith('q')]
        prod[n]=q[i[0]]&q[i[1]] if a[0]=='CCX' else q[i[0]]&(q[i[1]]^q[i[2]])
sim2.run(rows,xs,rec,seed=1)
res=collections.Counter(); found=[]
for j,s in start.items():
    win=[n for n in paid if s<=n<j]
    piv={}; names=[]
    def add(v,tag):
        c=1<<len(names); names.append(tag)
        while v:
            p=v.bit_length()-1
            if p in piv: bv,bc=piv[p]; v^=bv; c^=bc
            else: piv[p]=(v,c); return None
        return c
    add(ONES,'1')
    for v in snap[s]:
        if v and v!=ONES: add(v,'w')
    for i in win: add(prod[i],i)
    c=add(prod[j],j)
    if c is None: res['no relation']+=1; continue
    sup=[names[k] for k in range(len(names)) if c>>k&1 and isinstance(names[k],int) and names[k]!=j]
    r=check(j,s,sup); res[('rel',min(len(sup),5),r[0])]+=1
    found.append((j,s,sup,r))
print('CCX gates',len(start)); 
for k,v in sorted(res.items(),key=str): print(k,v)
pickle.dump(found,open('life_found.pkl','wb'))
for f in found:
    if f[3][0]=='OK' or len(f[2])>=4: print(f[0],rows[f[0]],'s',f[1],'|S|',len(f[2]),f[3])
