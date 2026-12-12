"""Paired donor equations before the overwrite, keeping B6 as a control."""
from crossing import *
import joint
from multiprocessing import Pool
A=E[:-1]+[8]
def prior(m):return [L[k] for k in A+inds(m)]
@cache
def test(m,i,d):
 V=prior(m)
 return solve(basis(quad(V)if d==2 else prod(V,3))[0],L[i])!=None
def worker(arg):
 joint.col=prior
 return joint.search(arg)
if __name__=='__main__':
 p,_=enumcross()
 rows=[]
 for m in sorted(p):
  for i in inds(m):
   if i==6:continue
   t=m^1<<i
   if test(t,i,2) or not test(t,i,3):continue
   for j in inds(t):
    if j==6:continue
    u=t^1<<j
    if test(u,j,2) or not test(u,j,3):continue
    rows.append([m,i,j])
 print('pre overwrite rows',len(rows),flush=True)
 with Pool(5) as pool:
  results=list(pool.imap(worker,rows,chunksize=4))
 Path('before.json').write_text(json.dumps(results))
 print('hits',sum(int(bool(v[-1])) for v in results))
 print('pairs',sorted(Counter((i,j) for m,i,j,s,v in results if v).items()))
