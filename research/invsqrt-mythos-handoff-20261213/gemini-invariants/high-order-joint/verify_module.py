"""Exact finite cofactor-module certificate. No KMB or paid claim.
Original circuit builder Syed Asad Ali (Apache-2.0), retain NOTICE.
care_words are independently extracted on the entire legal input domain.
"""
import json
from pathlib import Path
D=Path(__file__).parent
R=json.loads((D/'joint_verified.json').read_text())
assert R['counts']['inputs']==3133452 and len(R['care_words'])==93
rows=R['care_words'];A=(1<<len(rows))-1
def bit(b):return sum(((r>>b)&1)<<i for i,r in enumerate(rows))
q={f'q{j}':bit(i) for i,j in enumerate(R['active'])}
E1,E2,E3=[bit(i) for i in (8,9,10)]
C=q['q15'];T=q['q4']^q['q12']
P9=(q['q4']^q['q20'])&(q['q12']^q['q20'])
D1=q['q20']^C^P9;J=q['q19']^P9;K=C&J
assert E2==(E1&(A^(C&(A^T))))^(E3&((q['q19']&(A^C))^(q['q4']&q['q12'])))
assert E2==(E1&(A^C^K))^(E3&(J^K))
assert E2==((A^C)&E1)^(J&((C&E1)^((A^C)&E3)))
assert not E2&(A^E1)&(A^E3)
def basis(cols):
 B={}
 for j,v in enumerate(cols):
  w=1<<j
  while v:
   p=v.bit_length()-1
   if p not in B:B[p]=(v,w);break
   z,t=B[p];v^=z;w^=t
 return B
def red(B,v):
 w=0
 for p in sorted(B,reverse=True):
  if v>>p&1:z,t=B[p];v^=z;w^=t
 return v,w
def solve(helpers):
 ds={**q,**helpers};names=['1']+list(ds);vs=[A]+list(ds.values())
 F=[0]
 for v in vs[1:]:F += [z^v for z in F]
 B=basis([E1&v for v in vs]+[E3&v for v in vs]);r,_=red(B,E2)
 def val(m):return F[m>>1]^(A if m&1 else 0)
 def labs(m):return [names[i] for i in range(len(vs)) if m>>i&1]
 G={};planes=0
 for u in range(1,len(F)):
  for v in range(u+1,len(F)):
   if u^v<v:continue
   planes+=1;p=F[u]&F[v]
   for side,e in [(1,E1),(2,E3),(3,E1^E3)]:
    t,_=red(B,p&e)
    if t:
     obj=(u.bit_count()+v.bit_count(),side,u,v,p)
     if t not in G or obj[:4]<G[t][:4]:G[t]=obj
 sols=[]
 if not r:sols=[()]
 elif r in G:sols=[(G[r],)]
 else:
  for t,g in G.items():
   z=G.get(t^r)
   if z and g[:4]<=z[:4]:sols.append((g,z))
 plans=[]
 for ss in sols:
  y=E2
  for _,s,u,v,p in ss:y^=p&((E1 if s&1 else 0)^(E3 if s&2 else 0))
  z,w=red(B,y);assert not z
  a=w&((1<<len(vs))-1);b=w>>len(vs);alpha,beta=val(a),val(b)
  for _,s,u,v,p in ss:
   if s&1:alpha^=p
   if s&2:beta^=p
  assert E2==(E1&alpha)^(E3&beta)
  plans.append(dict(products=[dict(used_in=s,factors=[labs(u<<1),labs(v<<1)]) for _,s,u,v,p in ss],alpha=labs(a),beta=labs(b),proxy=sum(x[0] for x in ss)+a.bit_count()+b.bit_count()))
 plans.sort(key=lambda x:x['proxy'])
 return dict(helpers=list(helpers),affine_rank=len(B),planes=planes,directions=len(G),minimum_up_to_two=len(plans[0]['products']) if plans else None,solutions=len(plans),best=plans[:3])
if __name__=='__main__':
 r=[solve(x) for x in ({},{'P9':P9},{'D1':D1})]
 assert [x['minimum_up_to_two'] for x in r]==[2,1,1]
 assert [x['planes'] for x in r]==[10795,43435,43435]
 assert [x['directions'] for x in r]==[12794,41231,41231]
 print(json.dumps(r,indent=2))
