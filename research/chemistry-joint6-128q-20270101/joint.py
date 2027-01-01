"""Exhaust two-sided simultaneous lifts preserving each ordinary rectangle."""
from rectdata import *
def evaluate(k):
 A,D,S,l,g,H,B,U=local(k)
 assert len(B)==len(H)
 assert all(not red(B,x)[0] for _,_,u,v in g for x in (u,v))
 assert all((x&mask)==x>>N for x in H)
 lo=[c for c in range(16) if all(rect(x)[c]==0 for x in H)]
 assert len(lo)==13
 grid=sum(1<<(16*h+c) for h in range(76)for c in lo)
 K=[mult(H,t) for t in null([x&grid for x in H])]
 e=len(K);kb=basis(K)
 L=basis(K+[x&y for x in K for y in K])
 forced=H[:17];choices={};unchecked=[];surv=0
 for j,(_,_,a,b) in enumerate(g):
  if len(basis([rect(a&b)[i] for i in lo]))!=2:
   unchecked.append(j);continue
  # First solve in the quotient by K+K*K. Then restore the quadratic term.
  kernel=null([quotient(L,x&y) for x in [b,a] for y in K])
  good=[]
  for z in range(1,1<<len(kernel)):
   pair=mult(kernel,z)
   u=mult(K,pair&((1<<e)-1));v=mult(K,pair>>e)
   if not red(kb,(a&v)^(b&u)^(u&v))[0]:good.append(pair)
  surv+=len(good)
  if good:choices[j]=good
  else:forced.extend([a,b])
 return dict(bank=k,head=len(A),H=len(H),exceptional_kernel=e,tail=len(g),
             rank_other=unchecked,pair_space=(len(g)-len(unchecked))*(1<<(2*e)),
             nontrivial=surv,choices=choices,forced_rank=len(basis(forced)),
             head_lower_bound=len(basis(forced))-17)
if __name__=='__main__':
 print(json.dumps([evaluate(k) for k in [8,9,13,14,2,3,4,6,10,12]],indent=2))
