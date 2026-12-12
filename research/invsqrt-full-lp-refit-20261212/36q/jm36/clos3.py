import pickle,itertools
exec(open("ow.py").read().split("Yb=mk(Y)")[0])
Yb=mk(Y)
sols=pickle.load(open("finals3.pkl","rb"))
def D2(vs):
    vs=list(vs); return mk(vs+[a&b for a,b in itertools.combinations(vs,2)])
def inter(Fb,Ab):
    # F ∩ A
    fs=list(Fb.values()); 
    # solve: find combos of fs lying in A
    rows={}; res=[]
    for i,v in enumerate(fs):
        r=reduce_(Ab,v); m=1<<i
        for p in sorted(rows,reverse=True):
            if r>>p&1: r^=rows[p][0]; m^=rows[p][1]
        if r: rows[r.bit_length()-1]=(r,m)
        else:
            w=0
            for j in range(len(fs)):
                if m>>j&1: w^=fs[j]
            res.append(w)
    return mk(res)
from collections import Counter
cnt=Counter(); best=None
uniq={}
for g,f,tr,S in sols: uniq.setdefault(S,(g,tr))
print("unique finals",len(uniq))
for S,(g,tr) in uniq.items():
    Fb=mk(list(S)); U=dict(Yb)
    while True:
        U2=inter(Fb,D2(U.values()))
        if len(U2)==len(U): break
        U=U2
    miss=len(Fb)-len(U); cnt[(g,miss)]+=1
    if best is None or miss<best[0]: best=(miss,g,tr)
print(cnt); print(best)
