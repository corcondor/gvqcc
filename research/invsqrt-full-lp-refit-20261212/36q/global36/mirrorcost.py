import sys; import os; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','early36'))
from cubic import *
import itertools, json, collections
lo,hi=int(sys.argv[1]),int(sys.argv[2])
xs=sim.sample(3000); NS=len(xs); ONES=(1<<NS)-1
S,E=simulate(xs,None,lo=lo,hi=hi+2,keep=True)
W=json.load(open(''+os.environ.get('WJSON','e36_w.json')+''))['w']
cat=collections.Counter(); detail=[]
def lin(t,excl):
    B={}; insert(B,ONES)
    for i in range(36):
        if i!=excl and S[t][i] and S[t][i]!=ONES: insert(B,S[t][i])
    return B
for (n,b),(g,m) in sorted(E.items()):
    if not (lo<=n<=hi): continue
    if g==0: cat['zero']+=1; continue
    t=n+1; k=OPS[n][1][0]; B=lin(t,k)
    if reduce(B,g)==0: cat['lin']+=1; continue
    vals=[i for i in range(36) if i!=k and S[t][i] and S[t][i]!=ONES]
    found=False
    for i,j in itertools.combinations(vals,2):
        if reduce(B,g^(S[t][i]&S[t][j]))==0: found=True; break
    if found: cat['and1']+=1; continue
    # quadratic span?
    B2=dict(B)
    for i,j in itertools.combinations(vals,2): insert(B2,S[t][i]&S[t][j])
    if reduce(B2,g)==0: cat['quad>1']+=1; detail.append((n,b,'quad')); continue
    cat['highdeg']+=1; detail.append((n,b,'high'))
# forward paid gates by class
inpl=0; comp=0; csw=0; other=0
q=None
print('HMR recompute classes',dict(cat))
print(detail[:40])
