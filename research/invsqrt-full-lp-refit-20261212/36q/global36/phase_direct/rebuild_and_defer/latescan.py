# 有料修正の条件ビットごとに、消した値 h が後のどこかの時点で生存線の二次式になるか（全区間、コイン依存も含む）
import sys, json, itertools; sys.path.insert(0,'.'); import sim2
rows=sim2.load('/home/claude/b1/data/parent.kmb'); H=23
w=json.load(open('/tmp/b1_w19.json'))['w']
xs=sim2.sample(3000,seed=11); NS=len(xs); ONES=(1<<NS)-1
st=[]; fixbits={}
for n in range(H,len(rows)):
    a=rows[n].split()
    if a[0]=='PUSH_CONDITION': st.append(a[-1])
    elif a[0]=='POP_CONDITION': st.pop()
    elif a[0]=='CCZ' and (st or 'if' in a):
        for b in st+([a[-1]] if 'if' in a else []): fixbits[b]=fixbits.get(b,0)+w[n-H]
hmr={}
for n in range(H,len(rows)):
    a=rows[n].split()
    if a[0]=='HMR' and a[2] in fixbits: hmr.setdefault(a[2],(n,int(a[1][1:])))
print('bits',len(fixbits),'with HMR',len(hmr),'no HMR:',[b for b in fixbits if b not in hmr])
STEP=int(sys.argv[1]) if len(sys.argv)>1 else 20
T=set(range(H,len(rows),STEP))
hval={}; snaps=[]
hn={n:b for b,(n,_) in hmr.items()}
def rec(n,q,b):
    if n in hn: hval[hn[n]]=(n,q[hmr[hn[n]][1]])
    if n in T: snaps.append((n,[v for v in q if v and v!=ONES]))
sim2.run(rows,xs,rec)
print('snaps',len(snaps),flush=True)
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
hits={}
for n,live in snaps:
    pend=[(b,t,h) for b,(t,h) in hval.items() if t<n and b not in hits]
    if not pend: continue
    R=basis([ONES]+live+[x&y for x,y in itertools.combinations(live,2)])
    for b,t,h in pend:
        if red(R,h)==0: hits[b]=(t,n); print('HIT',b,'erased',t,'quadratic at',n,'fix w',round(fixbits[b],3),flush=True)
    if n%1000<STEP: print('at',n,'hits',len(hits),flush=True)
print('done hits',len(hits),'weight',round(sum(fixbits[b] for b in hits),3))
