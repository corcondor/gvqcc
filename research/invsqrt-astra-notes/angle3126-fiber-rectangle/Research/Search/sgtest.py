from applysg import *
def filt(p,objs):
 B=bs(p.HH)
 for idx,x,w,tr,Q,W in objs:
  g=apply(p.HH,x);y=apply(p.HH,w)
  ix=[r[0]for r in Q.values()if len(r)==1]
  K=orth(ix,52);V=[apply(p.HH,v)&g for v in K];e,t=red(bs(V),y)
  if e:continue
  U=null(V);best=None;score=()
  for m in vals(U[:12]):
   h=apply(K,m^t);r={j:[i for i in u if not dot(h,i)]for j,u in Q.items()}
   if not all(r.values()):continue
   hy=apply(p.HH,h)
   d=52-rank([l[0]for l in r.values()])
   z=(d,sum(map(len,r.values())))
   if z>score:best=(idx,g,hy,tr,r,W,d);score=z
  if best:yield best
def doit(k,nn=6):
 p=read2(k);R=list(seeds(p,nn));T=list(filt(p,R))
 print(k,len(R),len(T),Counter((i[-1],i[1].bit_count())for i in T),flush=True)
 T.sort(key=lambda v:(v[-1],v[1].bit_count(),sum(map(len,v[4].values()))),reverse=True)
 pickle.dump(T,open(f'sf{k}_{nn}.pkl','wb'))
if __name__=='__main__':doit(*map(int,sys.argv[1:]))
