"""Exact four-window lower bounds for the 36Q InvSqrt parent.
Original InvSqrt builder Syed Asad Ali. See NOTICE and LICENSE.txt.
Run with the sibling sym.py. No external optimization libraries.
"""
import hashlib
import kickmix,sym,json
from itertools import combinations, product
def span(X):
 z=[0]
 for v in X:z+=[a^v for a in z]
 return z
def solve(B,v):
 while v:
  z=B.get(v.bit_length())
  if not z:return None
  v^=z
 return 0
def mat(X):
 out={}
 for x in X:
  while x:
   p=x.bit_length()
   if p not in out:
    out[p]=x
    break
   x^=out[p]
 return out
from operator import and_
from functools import reduce
from pathlib import Path
PIN='8c437657f3ddb48704bf250b04b6117c04e3d7820bfb387de9c9177b83dfa5df'
base=[16,34,21,18,1,27,7]
four=[(14589,14,9),(15006,9,15),(15331,15,9),(15531,9,23)]
def allrows(raw):
 s=sym.State()
 states={};last=0
 for j in sorted([14995]+[k[0]for k in four]):
  s.apply(raw[last:j]);last=j
  assert all(not k for p in s.q for k in p)
  states[j]=[p.get(frozenset(),0) for p in s.q]
 return states
def subspaces(n,d):
 for piv in combinations(range(n),d):
  rows=[]
  for h in piv:
   v=[1<<j for j in range(h) if j not in piv]
   rows.append([a|(1<<h)for a in span(v)])
  yield from product(*rows)
def qr(X):
 b={}
 for x in X:
  for i in sorted(b,reverse=True):x=min(x,x^b[i])
  if x:b[x.bit_length()]=x
 lookup=[[0]for j in range(20)]
 for i in range(160):
  z=1<<i
  for j in sorted(b,reverse=True):z=min(z,z^b[j])
  v=lookup[i//8];v.extend([x^z for x in v])
 def red(x):
  res=0
  for v in lookup:
   res^=v[x&255];x>>=8
  return res
 return red
def main(path):
 assert hashlib.sha256(Path(path).read_bytes()).hexdigest()==PIN
 raw=str(kickmix.Circuit.from_file(str(path))).splitlines()[23:]
 states=allrows(raw)
 output=dict(parent=PIN,inputs=sym.N,all_HMR=True,windows=[])
 K=[states[i][h]for i,h,_ in four]
 for idx,(j,h,e) in enumerate(four):
  q=states[j]
  L=[q[k]for k in base+[e]]
  cells=[sym.ALL]
  for a in L:cells=[x&~a for x in cells]+[x&a for x in cells]
  cells=[v for v in cells if v]
  def f(t):
   assert all((t&a) in [0,a] for a in cells)
   return sum(1<<k for k,a in enumerate(cells)if t&a)
  X=[f(v)for v in L]
  T=f(q[h]);M=(1<<len(cells))-1
  extra=K[idx+2:]
  if idx==0:extra.append(states[14995][30])
  E=[f(v)for v in extra]
  cols=[];D=[]
  for k in range(7):
   cols += [reduce(and_,v,M)for v in combinations(X,k)]
   D.append(len(mat(cols)))
   if solve(mat(cols),T)!=None:break
  assert k==[4,4,5,6][idx]
  bit=['b1262','b1315','b1354','b1380'][idx]
  assert raw[j]==f'HMR q{h} {bit}'
  report=dict(cut=j,sign=bit,measured=h,controls=base+[e],support=len(cells),degree=k,
              ranks=D,paid_lower_bound_active=max(3,k-2))
  output["windows"].append(report)
  if k!=4:continue
  aff=span(X)
  report["quartic_tests"]=[]
  for ex in [[],E]:
   cols=[reduce(and_,v,M)for k in range(4)for v in combinations(X,k)]+[x&y for x in ex for y in X+ex+[M]]
   red=qr(cols)
   num=success=0
   for a,b,c,d in subspaces(8,4):
    num+=1
    if not red(T^(aff[a]&aff[b]&aff[c]&aff[d])):success+=1
   assert num==200787 and success==0 and red(T)!=0
   report["quartic_tests"].append(dict(extra_sign_factors=len(ex),rank=len(mat(cols)),subspaces=num,hits=success))
 output["isolated_expected_lower_bound"]="13/2"
 return output

if __name__=='__main__':
 import sys
 if not __debug__:raise SystemExit("Assertions must be enabled")
 print(json.dumps(main(sys.argv[1] if len(sys.argv)>1 else 'combined36.kmb'),indent=2))
