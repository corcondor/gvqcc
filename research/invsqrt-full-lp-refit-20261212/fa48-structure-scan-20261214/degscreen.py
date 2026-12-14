import sys,numpy as np,pickle,itertools,gc; sys.path.insert(0,'/home/claude/q23'); import av
K=av.parse(open('/home/claude/fa/invsqrt36_1415_5000.kmb','rb').read()); ops=K[-1]; av.K=K
res=pickle.load(open('screen.pkl','rb'))
sel=sorted(res,key=lambda r:-r[3]); lo,hi=int(sys.argv[1]),int(sys.argv[2])
def mindeg(pts,n):
    for d in range(n+1):
        mons=[m for r in range(d+1) for m in itertools.combinations(range(n),r)]
        piv={}; ok=True
        for b,v in pts:
            r=0
            for i,m in enumerate(mons):
                if all(b[j] for j in m): r|=1<<i
            while r:
                L=r.bit_length()-1
                if L in piv: pr,pv=piv[L]; r^=pr; v^=pv
                else: piv[L]=(r,v); break
            if r==0 and v: ok=False; break
        if ok: return d
for (J,T,I0,cnt,paid,P) in sel[lo:hi]:
    tab={}; cdep=False
    for x0 in range(1,3133453,393216):
        xs=np.arange(x0,min(3133453,x0+393216),dtype=np.uint32); n=len(xs)
        st,_,_,_=av.trace(ops,xs,lo=I0,hi=J)
        q0=st[I0]; q1=st[J]
        if any(len(q0[k])>1 for k in P) or len(q1[T])>1: cdep=True
        bits=np.stack([np.unpackbits(np.frombuffer(q0[k].get(0,0).to_bytes((n+7)//8,'little'),dtype=np.uint8),bitorder='little')[:n] for k in P],1)
        tb=np.unpackbits(np.frombuffer(q1[T].get(0,0).to_bytes((n+7)//8,'little'),dtype=np.uint8),bitorder='little')[:n]
        code=(bits.astype(np.int64)<<np.arange(len(P))).sum(1)
        u,ix=np.unique(code*2+tb,return_index=True)
        for c in u: tab.setdefault(int(c)>>1,set()).add(int(c)&1)
        del st; gc.collect()
    conf=sum(1 for v in tab.values() if len(v)>1)
    var=[j for j in range(len(P)) if len(set((c>>j)&1 for c in tab))>1]
    pts=[([ (c>>j)&1 for j in var],next(iter(v))) for c,v in tab.items() if len(v)==1]
    d=mindeg(pts,len(var)) if conf==0 else None
    print(J,T,'from',I0,'coneCCX',cnt,'paid',paid,'live',[P[j] for j in var],'states',len(tab),'conflict',conf,'coin' if cdep else '','mindeg',d,flush=True)
