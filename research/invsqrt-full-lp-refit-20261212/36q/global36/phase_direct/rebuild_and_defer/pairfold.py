# 条件付き3次修正 P_i を、後の修正 P_j の時点で P_i xor P_j が二次式になるなら、
# P_j の CCZ 1個（条件 m_i xor m_j）にまとめられる。標本で全組を調べる。
import sys, json; sys.path.insert(0,'.'); import sim2, itertools
rows=sim2.load('/home/claude/b1/data/parent.kmb'); H=23
w=json.load(open('/tmp/b1_w19.json'))['w']
xs=sim2.sample(3000,seed=11); NS=len(xs); ONES=(1<<NS)-1
FIX=[n for n in range(H,len(rows)) if rows[n].startswith('CCZ') and (' if ' in rows[n])]
# PUSH 内の無条件表記 CCZ も条件付き
st=[];inblk=set()
for n in range(H,len(rows)):
    r=rows[n]
    if r.startswith('PUSH_CONDITION'): st.append(n)
    elif r.startswith('POP_CONDITION'): st.pop()
    elif r.startswith('CCZ') and st: inblk.add(n)
FIX=sorted(set(FIX)|inblk); print('fixups',len(FIX),'w',round(sum(w[n-H] for n in FIX),3))
P={}; S={}
def rec(n,q,b):
    if n in P or n not in FIX: return
    a=[int(t[1:]) for t in rows[n].split() if t.startswith('q')]
    P[n]=q[a[0]]&q[a[1]]&q[a[2]]; S[n]=list(q)
sim2.run(rows,xs,rec)
def basis(vs):
    R={}
    for v in vs:
        while v:
            p=v.bit_length()-1
            if p in R: v^=R[p]
            else: R[p]=v; break
    return R
def red(R,v):
    while v:
        p=v.bit_length()-1
        if p in R: v^=R[p]
        else: return v
    return 0
hits=[]; selfq=[]
res={}
for j in FIX:
    q=S[j]; live=[v for v in q if v and v!=ONES]
    R=basis([ONES]+live+[a&b for a,b in itertools.combinations(live,2)])
    res[j]=red(R,P[j])
    for i in FIX:
        if i>=j: break
        r=red(R,P[i])
        if r==0: selfq.append((i,j))
        elif r==res[j]: hits.append((i,j))
print('P_i quadratic at later fixup time:',len(selfq), selfq[:10])
print('pairs foldable:',len(hits))
for i,j in hits[:60]: print(i,rows[i],round(w[i-H],3),'->',j,rows[j],round(w[j-H],3))
