"""A single CCX donor shared by two consecutive HMRs. Candidate enumeration on all rows."""
from donors import *
def forms(base,k=2):
 s=set()
 for n in range(1,k+1):
  for r in combinations(range(1,len(base)),n):s.add(sum(1<<i for i in r))
 basis0=basis(base)[0]
 for a,b,_ in EQS:
  for v in (a,b):
   z=solve(basis0,combine(B,v))
   if z is not None:s.add(z&~1)
 return sorted(s-{0},key=lambda n:(n.bit_count(),n))
def search(args):
 m,i,j=args
 fin=col(m^1<<i^1<<j);H=fin+[L[j]]
 G1=basis(quad(H))[0];G2=basis(quad(fin))[0]
 ri=rem(G1,L[i]);rj=rem(G2,L[j])
 assert ri and rj
 # If ij-kernel nontrivial allow using j in D. D must disappear for free.
 K=basis([rem(G2,v&L[j])for v in fin])[1]
 cand=forms(H);af=forms(fin)
 stats=[0]*6
 for f in af:
  a=lin(fin,f);stats[0]+=1
  v2=[rem(G2,a&x&y) for x,y in combinations(fin[1:],2)]
  if solve(basis(v2)[0],rj)==None:continue
  stats[1]+=1
  v1=[rem(G1,a&x&y) for x,y in combinations(H[1:],2)]
  if solve(basis(v1)[0],ri)==None:continue
  stats[2]+=1
  cold=[rem(G2,a&h)for h in H]
  def test(A,t,ts,G):
   tab=[[rem(G,a&x&y) for y in H] for x in A]
   for l in ts:
    cols=[combine([tab[k][p] for k in inds(l)],range(l.bit_count())) for p in range(len(H))]
    if solve(basis(cols)[0],t)!=None:yield l,cols
  for l2,c2 in test(fin,rj,af,G2):
   stats[3]+=1
   for l1,c1 in test(H,ri,cand,G1):
    stats[4]+=1
    mtx=[p^(q<<768)^(r<<1536)for p,q,r in zip(c1,c2,cold)]
    b=solve(basis(mtx)[0],ri^(rj<<768))
    if b is None:continue
    d=lin(H,b)&a
    assert solve(G1,L[i]^(lin(H,l1)&d))!=None and solve(G2,L[j]^(lin(fin,l2)&d))!=None and solve(G2,d)!=None
    stats[5]+=1
    return [m,i,j,stats,[f,b,l1,l2]]
 return [m,i,j,stats,None]
if __name__=='__main__':
 from multiprocessing import Pool
 entries=json.load(open('pairs.json'))
 with Pool(6) as p:
  out=[]
  for k,v in enumerate(p.imap(search,entries,chunksize=2)):
   out.append(v)
   if k%100==0:print(k,sum(bool(w[-1])for w in out),flush=True)
 Path('result.json').write_text(json.dumps(out))
 print('total',len(out),'matches',sum(bool(w[-1])for w in out))
 print('first',[(inds(m),i,j,d)for m,i,j,s,d in out if d][:8])
