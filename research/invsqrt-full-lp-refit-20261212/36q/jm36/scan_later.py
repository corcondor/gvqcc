import pickle, itertools, sys
D=pickle.load(open("later.pkl","rb")); T=D["targets"]; S=D["snaps"]; NS=D["NS"]; ones=(1<<NS)-1
def basis(vs):
    rows={}
    for v in vs:
        while v:
            p=v.bit_length()-1
            if p in rows: v^=rows[p]
            else: rows[p]=v; break
    return rows
def red(rows,v):
    while v:
        p=v.bit_length()-1
        if p in rows: v^=rows[p]
        else: return v
    return 0
hits={}
lo,hi=int(sys.argv[1]),int(sys.argv[2])
for si,(n,q) in enumerate(S):
    if si<lo or si>=hi: continue
    pend=[(t,b,f) for (t,b,f) in T if t<n and b not in hits]
    if not pend: continue
    live=[v for v in q if v and v!=ones]
    rows=basis([ones]+live+[a&b for a,b in itertools.combinations(live,2)])
    for t,b,f in pend:
        if red(rows,f)==0: hits[b]=(t,n); print("HIT",b,"erased",t,"free at",n,flush=True)
print("done",lo,hi,len(hits))
