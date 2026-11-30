#!/usr/bin/env python3
"""Shared nonzero quotient residue: five original terms -> four new terms.
Each new atom may leave U; identical leakage cancels in three independent differences.
The finite dictionary is a restricted search, not a general lower bound.
"""
from quotient_search import *
from collections import defaultdict

def group5(labels):
 triples,_=groups(labels);d={x:i for i,x in enumerate(labels)};res=set();seen=set()
 for i,j,k in triples:
  a,b=labels[i],labels[j]
  for c in labels:
   if c in (a,b,a^b):continue
   s=tuple(sorted([a,b,a^b,c,c^a,c^b,c^a^b])); 
   if s in seen:continue
   seen.add(s);ids=[d[x]for x in s if x in d]
   if len(ids)>=5:res.update(tuple(sorted(x))for x in itertools.combinations(ids,5))
 return sorted(res)

def scan(k,extra,outdir):
 t=time.monotonic();c,cut,end,entry,gates,exit,ds,D,I,cb,terms,cand,E,ext,s,ov=run(k);n=len(gates);B=Basis([FULL]+entry);U=Basis(B.v+[p for _,a,b,p in gates]);labels=[ds[j]for j in range(n)]
 gs=group5(labels);ls=list(dict.fromkeys(v for _,a,b,_ in gates for v in (a,b,a^b)))+E.v[1:];rng=random.Random(191201+k)
 for j in range(extra):ls.append(rng.choice(ls)^rng.choice(ls))
 ls=list(dict.fromkeys(x^FULL if x>>(FULL.bit_length()-1)&1 else x for x in ls));ls=[x for x in ls if x];bucket={};atoms=0
 K={a:kernel(a,E,U,len(B)) for a in ls}; assert all(len(q)<=1 for q,r in K.values())
 lifts=0
 for a,b in itertools.combinations(ls,2):
  z,co=U.proj(a&b);q=co>>len(B);atoms+=1
  if not z:continue
  g=bucket.setdefault(z,{})
  if q not in g:g[q]=(a,b)
  for x,y,sw in ((a,b,False),(b,a,True)):
   ks,rs=K[x]
   for u,r in zip(ks,rs):
    f=lin(E.v,r); qq=q^u
    if qq not in g:g[qq]=(x,y^f);lifts+=1
 candidates=[list(v.items())for v in bucket.values()if len(v)>=4];maxsize=max(map(len,bucket.values()),default=0);del bucket
 win=None;checks=0
 for ids in gs:
  V=Basis(sum(((labels[i]>>b)&1)<<j for j,i in enumerate(ids))for b in range(128));assert len(V)==3
  for items in candidates:
   checks+=1;cosets={}
   for q,ab in items:
    p=sum(((q>>i)&1)<<j for j,i in enumerate(ids));r,_=V.proj(p)
    if r not in cosets:cosets[r]=(p,ab,Basis(),[]);continue
    p0,ab0,Q,sel=cosets[r];delta=p^p0
    if Q.add(delta):sel.append(ab)
    if len(Q)==3:
     atoms2=[(a,b)for j,(_,a,b,p)in enumerate(gates)if j not in ids]+[ab0]+sel
     tail=compile_tail(entry,exit,E,atoms2);paid=sum(o.raw==49 for o in tail)
     assert paid<n;c.ops=c.ops[:cut]+tail+c.ops[end:];dest=outdir/f'angle_k_{k}.kmb';dest.write_bytes(c.to_bytes());win=dict(removed=ids,old_tail=n,new_tail=paid,stats=NativeKMB.read(dest).stats(),sha256=hashlib.sha256(dest.read_bytes()).hexdigest());break
   if win:break
  if win:break
 r=dict(bank=k,forms=len(ls),atom_pairs=atoms,rank3_five_groups=len(gs),coset_lifts=lifts,nonzero_residue_classes_ge4=len(candidates),largest_distinct_coordinate_class=maxsize,group_class_checks=checks,win=win,seconds=round(time.monotonic()-t,3));print(json.dumps(r),flush=True);return r
if __name__=='__main__':
 out=Path(sys.argv[1]);out.mkdir(parents=True,exist_ok=True);rows=[]
 for k in map(int,sys.argv[3:]):
  rows.append(scan(k,int(sys.argv[2]),out));(out/'leakage_receipt.json').write_text(json.dumps(rows,indent=2)+'\n')
