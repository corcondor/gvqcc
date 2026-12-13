exec(open('pairfold.py').read().split("hits=[]; selfq=[]")[0])
tot=0
for k,j in enumerate(FIX):
    q=S[j]; live=[v for v in q if v and v!=ONES]
    R=basis([ONES]+live+[a&b for a,b in itertools.combinations(live,2)])
    rs=[red(R,P[i]) for i in FIX[:k+1]]
    rs=[r for r in rs if r]
    rk=len(basis(rs))
    if rk<len(rs): print(j,rows[j],'count',len(rs),'rank',rk,flush=True)
print('done')
