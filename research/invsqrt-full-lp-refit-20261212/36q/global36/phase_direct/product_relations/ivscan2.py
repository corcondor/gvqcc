# 各有料積 p_j が、それより前のどの区間で生存線の線形結合（＝CXだけで作れる）だったかを調べる。
# 生存線の張る空間は CX/X/SWAP では変わらないので、非線形命令ごとの区間で判定する。
import sys, pickle; sys.path.insert(0,'.'); import sim2
rows=sim2.load('/home/claude/b1/data/parent.kmb'); H=23
xs=sim2.sample(int(sys.argv[1]),seed=9); NS=len(xs); ONES=(1<<NS)-1
BACK=int(sys.argv[2])
NL=('CCX','CSWAP','HMR')
paid=[]; st=0
for n in range(H,len(rows)):
    a=rows[n].split()
    if a[0]=='PUSH_CONDITION': st+=1
    elif a[0]=='POP_CONDITION': st-=1
    elif a[0] in('CCX','CSWAP') and not st and 'if' not in a: paid.append(n)
P=set(paid)
iv=[]   # (start line, pivots)
prod={}; prev=[None]
def basis(q):
    R={}
    for v in [ONES]+q:
        while v:
            p=v.bit_length()-1
            if p in R: v^=R[p]
            else: R[p]=v; break
    return R
cond_data=[0]
def rec(n,q,b):
    a=rows[n].split()
    if n in P:
        i=[int(t[1:]) for t in a if t.startswith('q')]
        prod[n]=q[i[0]]&q[i[1]] if a[0]=='CCX' else q[i[0]]&(q[i[1]]^q[i[2]])
    if prev[0] is None or rows[prev[0]].split()[0] in NL or ' if ' in rows[prev[0]] or rows[prev[0]].startswith(('PUSH','POP')):
        iv.append((n,basis([v for v in q])))
    prev[0]=n
sim2.run(rows,xs,rec,seed=1)
print('intervals',len(iv),flush=True)
starts=[s for s,_ in iv]
import bisect
def red(R,v):
    while v:
        p=v.bit_length()-1
        if p in R: v^=R[p]
        else: return v
    return 0
hits={}
for j in paid:
    k=bisect.bisect_right(starts,j)-1   # 区間で j を含むもの（j 直前の状態）
    if red(iv[k][1],prod[j])==0: hits[j]=('trim',j); continue
    L=[]
    for kk in range(k-1,-1,-1):
        if iv[kk][0]<j-BACK: break
        if red(iv[kk][1],prod[j])==0: L.append((iv[kk][0],iv[kk+1][0]-1))
    if L: hits[j]=('lin',L)
print('paid',len(paid),'hits',len(hits))
pickle.dump(dict(hits=hits),open('iv_hits.pkl','wb'))
for j,h in sorted(hits.items()): print(j,rows[j],len(h[1]) if h[0]=='lin' else h)
