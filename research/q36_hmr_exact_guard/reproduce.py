#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
# Inherits exact #479 source lineage, Apache-2.0 NOTICE and LICENSE.
from collections import Counter, defaultdict
from functools import lru_cache
from fractions import Fraction
from pathlib import Path
import importlib.util, sys, json
ROOT=Path(__file__).resolve().parent.parent
spec=importlib.util.spec_from_file_location('cross479',ROOT/'kaggle_q36_cross_pr_fusion/reproduce.py')
cross=importlib.util.module_from_spec(spec);spec.loader.exec_module(cross)
read,write,sha=cross.read,cross.write,cross.sha
class BDD:
 def __init__(self):self.nodes=[(-1,0,0),(-1,1,1)];self.uni={}
 def node(self,v,l,h):
  if l==h:return l
  t=(v,l,h)
  if t not in self.uni:self.uni[t]=len(self.nodes);self.nodes.append(t)
  return self.uni[t]
 @lru_cache(None)
 def neg(self,a):
  if a<2:return 1-a
  v,l,h=self.nodes[a];return self.node(v,self.neg(l),self.neg(h))
 @lru_cache(None)
 def and_(self,a,b):
  if a>b:return self.and_(b,a)
  if a==0:return 0
  if a==1 or a==b:return b
  va,la,ha=self.nodes[a];vb,lb,hb=self.nodes[b];v=max(va,vb)
  if va!=v:la=ha=a
  if vb!=v:lb=hb=b
  return self.node(v,self.and_(la,lb),self.and_(ha,hb))
 def or_(self,a,b):return self.neg(self.and_(self.neg(a),self.neg(b)))
 def ite(self,g,a,b):return self.or_(self.and_(g,a),self.and_(self.neg(g),b))
 @lru_cache(None)
 def prob(self,a):
  if a<2:return Fraction(a)
  v,l,h=self.nodes[a];return (self.prob(l)+self.prob(h))/2
 @lru_cache(None)
 def support(self,a):
  if a<2:return frozenset()
  v,l,h=self.nodes[a];return frozenset((v,))|self.support(l)|self.support(h)
 @lru_cache(None)
 def p0(self,a,v):
  if a<2:return Fraction(a)
  w,l,h=self.nodes[a]
  if w<v:return self.prob(a)
  if w==v:return self.prob(l)
  return (self.p0(l,v)+self.p0(h,v))/2
def guards(rows,nb):
 D=BDD();b=[0]*nb;s=[1];gs=[];n=0;ids={}
 for i,(o,w,m,c,a) in enumerate(rows):
  g=s[-1] if c is None else D.and_(s[-1],b[c]);gs.append(g);k=o&127
  if o==129:s.append(g)
  elif o==1:s.pop()
  elif k==80:
   n+=1;ids[i]=n;b[m]=D.ite(g,D.node(n,0,1),b[m])
  elif k in (64,65,66):b[m]=D.ite(g,0 if k==64 else 1 if k==65 else D.neg(b[m]),b[m])
 assert len(s)==1
 return D,gs,ids
def expected(D,gs,rows):
 return sum(D.prob(g) for g,r in zip(gs,rows) if r[0]&127 in (48,49,50))
def budgets(D,gs,ids,rows):
 C=Counter(g for g,r in zip(gs,rows) if r[0]&127 in (48,49,50));impact=defaultdict(Fraction)
 for g,n in C.items():
  for v in D.support(g):impact[v]+=n*(D.prob(g)-D.p0(g,v))
 return [(i,str(D.prob(gs[i])),str(impact[v]),str(abs(impact[v])-D.prob(gs[i]))) for i,v in ids.items()]
def linfit(q,w):
 B={}
 for i,x in [(36,1)]+[(i,x) for i,x in enumerate(q) if i!=w]:
  tag=1<<i
  while x:
   p=x.bit_length()-1
   if p not in B:B[p]=(x,tag);break
   y,t=B[p];x^=y;tag^=t
 x=q[w];tag=0
 while x:
  p=x.bit_length()-1
  if p not in B:return None
  y,t=B[p];x^=y;tag^=t
 return [i for i in range(37) if tag>>i&1]
def affine_scan(rows,D,gs):
 q=[1<<(i+1) if i<22 else 0 for i in range(36)];idx=23;fits=[]
 def fresh():
  nonlocal idx
  a=1<<idx;idx+=1;return a
 for i,(o,w,m,c,a) in enumerate(rows):
  g=gs[i];k=o&127
  if not g:continue
  if k==80:
   f=linfit(q,w[0])
   if f is not None:fits.append((i,m,c,w[0],f))
   q[w[0]]=0 if g==1 or q[w[0]]==0 else fresh()
  elif k in (17,33,49):
   if k==17:p=1
   elif k==33:p=q[w[0]]
   else:
    x,y=q[w[0]],q[w[1]]
    p=0 if not x or not y else y if x==1 else x if y==1 or x==y else fresh()
   if g!=1 and p:p=fresh()
   q[w[-1]]^=p
  elif k in (34,50):
   x,y=w[-2:]
   if q[x]==q[y]:continue
   if k==34 and g==1:q[x],q[y]=q[y],q[x]
   else:
    p=fresh();q[x]^=p;q[y]^=p
 return fits
def emit(raw):
 h,regs,rows=read(raw);D,gs,ids=guards(rows,h[3]);f=affine_scan(rows,D,gs);assert len(f)==13
 replacement={}
 for i,m,c,w,terms in f:
  assert c is None and gs[i]==1 and all(r[2]!=m for j,r in enumerate(rows) if j!=i)
  assert all(r[0]&127 in (0,16,32,64,65,66) or r[0] in (129,1) for j,r in enumerate(rows) if j>i and ids[i] in D.support(gs[j]))
  replacement[i]=[(17,(w,),None,None,None) if x==36 else (33,(x,w),None,None,None) for x in terms]
 rr=[a for i,r in enumerate(rows) for a in replacement.get(i,[r])]
 DD,gg,_=guards(rr,h[3]);rr=[r for g,r in zip(gg,rr) if g or r[0]&127 not in (0,16,32,64,65,66)]
 result=write(h,regs,rr);assert sha(result)=='4400707e65260205c82a7cdc66df32ce21bdbcf8e223c92d8b28c33726b3f98e'
 DD,gg,_=guards(rr,h[3]);assert expected(D,gs,rows)==expected(DD,gg,rr)==1435
 budget=budgets(D,gs,ids,rows);assert sum(Fraction(x[-1])>0 for x in budget)==38
 assert sum(r[0]&127==80 for r in rr)==1584 and len(rr)==35340
 return result,{'affine_fits':f,'one_paid_profitable_budget_sites':[x for x in budget if Fraction(x[-1])>0],'expected_paid':'1435','candidate':sha(result)}
if __name__=='__main__':
 official=cross.reconstruct(cross.lzma.decompress(cross.base64.b64decode(cross.DONOR_B64,validate=True)))
 assert sha(official)==cross.OFFICIAL
 orig=cross.fuse(official);base=cross.pr469.prune(orig);raw,_=cross.merge(orig,base,'469')
 assert sha(raw)=='6faafb19122cb444d5b7b8699ae5505ee175c9e8b6904cb558794b90b25fa2f4'
 new,report=emit(raw);Path('hmr_affine13.kmb').write_bytes(new)
 h,_,rows=read(official);D,g,_=guards(rows,h[3]);assert expected(D,g,rows)==1435
 report['paired']=cross.test(official,new,3133452);report['official']=False;report['all_history_phase_proof']=False
 Path('hmr_audit.json').write_text(json.dumps(report,indent=2));print(json.dumps(report,indent=2))
