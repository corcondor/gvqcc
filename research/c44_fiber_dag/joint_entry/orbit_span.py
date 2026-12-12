"""Localize recipe combinations modulo the full physical sign and dead-word orbit.

Outside the target row(s), reduce each changed word row by its parent orbit.
The shortened kernel gives all combinations supported physically in the target
rows. Inside those rows project onto the *target's* gauge, since a changed
angle can change the negation mask or which descendants have zero amplitude.
"""
from collections import defaultdict
from pathlib import Path
import argparse,json
import numpy as np
from givens_gauge import gauge,graph,pack,reduce_basis,selfcheck
BITS=525;FULL=(1<<BITS)-1
def elimination_add(piv,x,cert):
 while x:
  j=x.bit_length()-1
  if j not in piv:piv[j]=(x,cert);return None
  a,b=piv[j];x^=a;cert^=b
 return cert
def solve(piv,x):
 p=0
 while x:
  j=x.bit_length()-1
  if j not in piv:return None
  a,b=piv[j];x^=a;p^=b
 return p
def localized(data,rows,start):
 shifts=[BITS*(i-start)for i in rows];sm=sum(FULL<<h for h in shifts);elim={};loc={}
 for i,(f,q)in enumerate(data):
  cert=elimination_add(elim,q&~sm,1<<i)
  if cert is None:continue
  rhs=cert;dual=0
  while rhs:
   j=rhs&-rhs;rhs^=j;v=data[j.bit_length()-1][0]
   dual^=sum(((v>>h)&FULL)<<(BITS*k)for k,h in enumerate(shifts))
  elimination_add(loc,dual,cert)
 return list(loc.values())
def check(words,bases,edges,slots,ids,local,patched,orig_indices):
 delta=[pack(words[i]^w)for i,w in zip(ids,patched)]
 if all(not reduce_basis(d,bases[i]) for d,i in zip(delta,ids)):return 'neutral',None
 if not local:return 'rejected_no_local',None
 new_bases=[gauge(w,edges,slots) for w in patched] if bases[ids[0]] else [[] for _ in patched];lhs={};rhs=0
 for k,d in enumerate(delta):rhs|=reduce_basis(d,new_bases[k])<<(BITS*k)
 for x,cert in local:
  val=sum(reduce_basis((x>>(BITS*k))&FULL,gb)<<(BITS*k)for k,gb in enumerate(new_bases))
  elimination_add(lhs,val,cert)
 cert=solve(lhs,rhs)
 if cert is None:return 'rejected_inside',None
 recipes=[orig_indices[i]for i in range(len(orig_indices))if cert>>i&1]
 return 'nontrivial',recipes
def main(source,recipe_file,point_file,out,dyads,raw=False):
 z=np.load(source);words=z['angle_words'];edges=z['tree_edges'];nodes=graph(edges);base=[[] for _ in words] if raw else [gauge(w,edges,nodes)for w in words];w=r=0
 recs=json.loads(recipe_file.read_text());points=json.loads(point_file.read_text());by=defaultdict(list)
 for p in points:by[p['address']].append(p)
 counters=defaultdict(int);wins=[];group_rows=[]
 for g in range(9):
  start=76+127*g;stop=start+127;indices=[];data=[];basis={};duplicates=0
  for t in recs:
   if t['group']!=g:continue
   f=q=0
   for i,w2 in zip(t['rows'],t['words']):
    h=pack(words[i]^np.asarray(w2));shift=BITS*(i-start);f^=h<<shift;q^=reduce_basis(h,base[i])<<shift
   # Exactly distinct raw generators suffice. Never drop a raw generator
   # just because its quotient is redundant on the parent row table.
   if elimination_add(basis,f,0) is not None:duplicates+=1;continue
   indices.append(t['id']);data.append((f,q))
  cs=defaultdict(int);nw=0
  for a in range(start,stop):
   if a in by:
    loc=localized(data,[a],start)
    for pt in by[a]:
     nw=words[a].copy();nw[np.arange(5*pt['bank']+pt['lane'],5*pt['end'],5)]^=1<<pt['bit']
     status,s=check(words,base,edges,nodes,[a],loc,[nw],indices);cs['point_'+status]+=1
     if s is not None:wins.append(dict(kind='point',target=pt,recipes=s))
   if not dyads:continue
   for b in range(a+1,min(stop,16*(a//16+1))):
    loc=localized(data,[a,b],start)
    for k in range(15):
     t=words[[a,b]].copy();segment=slice(5*k,5*k+5);t[:,segment]=t[::-1,segment].copy()
     status,s=check(words,base,edges,nodes,[a,b],loc,t,indices);cs['dyad_'+status]+=1
     if s is not None:wins.append(dict(kind='dyad',rows=[a,b],bank=k,recipes=s))
  print(g,dict(cs),'witnesses',len(wins),flush=True)
  group_rows.append(dict(group=g,raw_rank=len(data),counts=dict(cs)))
  for k,v in cs.items():counters[k]+=v
  out.write_text(json.dumps(dict(groups=group_rows,counts=dict(counters),matches=wins),indent=2))
if __name__=='__main__':
 ap=argparse.ArgumentParser()
 for name in ['source','recipes','points','out']:ap.add_argument(name,type=Path)
 ap.add_argument('--dyads',action='store_true');ap.add_argument('--raw',action='store_true');p=ap.parse_args();main(p.source,p.recipes,p.points,p.out,p.dyads,p.raw)
