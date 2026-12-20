from joint_bound import *
def spanproof(A,w,E,tol,budget,sz,allowed=None):
 cert=json.loads(Path('dual26_1.json').read_text())
 assert verify(A,w,E,tol,1,cert)<83934523
 K=len(cert);u,v=A[-2].astype(np.int64),A[-1].astype(np.int64)
 U,V=-w[-2],-w[-1]
 lo=E+math.floor(U)*u+math.floor(V)*v-math.ceil(U)*(1-u)-math.ceil(V)
 hi=E+math.ceil(U)*u+math.ceil(V)*v-math.floor(U)*(1-u)
 f=np.flatnonzero((lo-budget-1>tol-83934523)|(hi+budget+1< -tol+83934523))
 J=np.r_[[x-1 for x,s,t in cert],np.sort(np.random.default_rng(1226).choice(f,min(len(f),sz),replace=False))]
 Y=col(u[J])
 d=['']+str(km.Circuit.from_file('../archive/dac_final/R22.kmb')).splitlines()
 D={};cnt=0
 for j,Q in cuts(J,d):
  cnt+=1
  for t in Q:
   r=red(D,t)
   if r:D[r.bit_length()]=r
 print('budget',budget,'forced',len(f),'used',len(J)-K,'cuts',cnt,'global span',len(D),'unconstrained dual dimensions',sum(j<=K for j in D),'target remainder',red(D,Y).bit_length(),flush=True)
 if min(D)<=K:raise AssertionError('larger sample required')
 # Strengthen by one arbitrary product of two signals readable together.
 # Quotient by all affine observations first, then accumulate one cut at a time.
 assert not red(D,Y)
 from collections import Counter
 c=Counter();left=[]
 for j,Q in cuts(J,d):
  if allowed!=None and j not in allowed:continue
  B=D.copy()
  for a,b in combinations(Q,2):
   r=red(B,a&b)
   if r:B[r.bit_length()]=r
   if 0<r.bit_length()<=K:break
  if min(B)<=K:left.append(j)
  c[min(B)>K]+=1
 print('one quadratic cut plus any affine',dict(c),left[:6])
 Path('alltime_'+str(sz)+'.json').write_text(json.dumps(dict(remaining=left,cuts=cnt,budget=budget)))
 return left
def alltimes(A,w,E,tol):
 left=spanproof(A,w,E,tol,125000000,4500)
 for n in (18000,50000):
  if not left:break
  left=spanproof(A,w,E,tol,125000000,n,set(left))
 print('remaining',left)
if __name__=='__main__':
 A,w,E,tol=load()
 alltimes(A,w,E,tol)
