# コインに依存する消去値 h を、直前の分岐コインの値ごとに分けて、後の時点で二次式になるか調べる
import sys, json, itertools, numpy as np; sys.path.insert(0,'.'); import sim2
rows=sim2.load('/home/claude/b1/data/parent.kmb'); H=23
w=json.load(open('/tmp/b1_w19.json'))['w']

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
# データを条件付きで変える命令の条件ビット（PUSH 内のデータ命令も）
dcond=[]  # (line, bits)
st=[]
for n in range(H,len(rows)):
    a=rows[n].split()
    if a[0]=='PUSH_CONDITION': st.append(a[-1]); continue
    if a[0]=='POP_CONDITION': st.pop(); continue
    if a[0] in('CX','CCX','X','SWAP','CSWAP'):
        c=st+([a[-1]] if 'if' in a else [])
        if c: dcond.append((n,c))
xs=sim2.sample(12000,seed=21); NS=len(xs); ONES=(1<<NS)-1
hv={}
for seed in (1,2):
    d={}
    hn={n:b for b,(n,_) in hmr.items()}
    def rec(n,q,b):
        if n in hn: d[hn[n]]=q[hmr[hn[n]][1]]
    sim2.run(rows,xs,rec,seed=seed); hv[seed]=d
dep=[b for b in hmr if hv[1][b]!=hv[2][b]]
print('coin-dependent targets',len(dep),'weight',round(sum(fixbits[b] for b in dep),3),flush=True)
STEP=20; T=set(range(H,len(rows),STEP))
snaps=[]; bitsnap={}
hn={hmr[b][0]:b for b in dep}; hval={}
def rec(n,q,b):
    if n in hn: hval[hn[n]]=(n,q[hmr[hn[n]][1]])
    if n in T: snaps.append((n,[v for v in q if v and v!=ONES],dict(b)))
sim2.run(rows,xs,rec,seed=1)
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
for n,live,bits in snaps:
    pend=[(b,t,h) for b,(t,h) in hval.items() if t<n<=t+3000 and b not in hits]
    if not pend: continue
    Q=[ONES]+live+[x&y for x,y in itertools.combinations(live,2)]
    for b,t,h in pend:
        cb=[]
        for (m,c) in reversed(dcond):
            if m<n:
                for x in c:
                    if x not in cb and x in bits: cb.append(x)
            if len(cb)>=3: break
        ok=True
        for vals in itertools.product((0,1),repeat=len(cb)):
            mask=ONES
            for x,v in zip(cb,vals): mask&= bits[x] if v else ~bits[x]&ONES
            if bin(mask).count('1')<1200: continue
            R=basis([v&mask for v in Q])
            if red(R,h&mask): ok=False; break
        if ok: hits[b]=(t,n,cb); print('HIT',b,'erased',t,'at',n,'split by',cb,'w',round(fixbits[b],3),flush=True)
    if n%1000<STEP: print('at',n,'hits',len(hits),flush=True)
print('done',len(hits),round(sum(fixbits[b] for b in hits),3))
