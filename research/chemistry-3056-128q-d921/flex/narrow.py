"""Materialize the relaxed-width witnesses without a score claim."""
from sink import data,apply,bs,red
from rebuild import preparekill
from remix import block_change
from pathlib import Path
import json,shutil,sys
import kickmix as km
from prune import compact
from inner import ids
def build(k,h,folder):
 C=json.loads(Path(f'high/release/b{k}_h{h}.json').read_text())
 assert C['bank']==k and C['H']==h
 W=[None,*range(11),17,24,31,38,45,*range(46,46+len(C['prepare']))]
 dst=[q for q in range(11,46)if (q-11)%7!=6]
 def cx(a,b):
  assert b is not None and a!=b
  return f'CX q{a} q{b}' if a!=None else f'X q{b}'
 def expose(a,b):
  i=next(ids(a&~1));s=[cx(W[t],W[i])for t in ids(a^(1<<i))]
  if b>>i&1:b^=a^(1<<i)
  j=next(ids(b&~(1|(1<<i))))
  s+=[cx(W[t],W[j])for t in ids(b^(1<<j))]
  return s,f'q{W[i]} q{W[j]}'
 ops=str(km.Circuit.from_file(f'parent/angle_k_{k}.kmb')).splitlines()[:52]
 tags=[cx(i,i+1)for i in range(16,46,7)]
 ops+=tags
 U,P,O=data(k,h)
 pick=json.load(open(f'results/hyper{k}.json'));i,t=pick['i'],pick['t'];p=1<<i;f=t.bit_length()-1
 assert i!=f and not p&t
 W.pop()
 L=[1<<j for j in range(17)]
 def coord(x):
  r,m=red(bs(L),x);assert not r
  return m
 def addprod(a,b,y):
  s,r=expose(coord(a),coord(b))
  ops.extend(s+[f'CCX {r} q{W[len(L)]}']+s[::-1]);L.append(y)
 def outprod(v):
  a,b=O[v];d=[dst[z]for z in ids(int(C['outputs'][v][-1],16))]
  s,r=expose(coord(a),coord(b))
  s+=[cx(d[0],j)for j in d[1:]]
  ops.extend(s+[f'CCX {r} q{d[0]}']+s[::-1])
 def change(A):
  m=[coord(v)for v in A]
  for a,b in block_change(m,W):ops.append(cx(W[a],W[b]))
  for j,v in enumerate(m[1:],1):
   if v&1:ops.append(cx(None,W[j]))
  L[:]=A
 def finish(n,bit0):
  m,recipes=preparekill([apply(U,j)for j in L],n)
  change([apply(L,v)for v in m])
  for j,g in enumerate(recipes[::-1]):
   reg=W[len(L)-1];L.pop()
   ops.append(f'HMR q{reg} b{j+bit0}')
   for u,v in g:
    assert v<u<len(L)
    ops.append((f'CZ q{W[u]} q{W[v]}'if v else f'Z q{W[u]}')+f' if b{j+bit0}')
 for j,(a,b) in enumerate(P,17):
  if j!=i:addprod(a,b,1<<j)
 for idx,(a,b)in enumerate(O):
  if not (a|b)&p:outprod(idx)
 for q,z in zip(dst,C['linear']):
  ops.extend(cx(W[j],q)for j in ids(coord(int(z,16)&~p)))
 X=[(1<<j)^(((t>>j)&1)<<f) for j in range(len(U))if j!=f and j!=i]
 change(X+[1<<f]);finish(len(X),0)
 addprod(*P[i-17],p)
 for idx,(a,b)in enumerate(O):
  if (a|b)&p:outprod(idx)
 for q,z in zip(dst,C['linear']):
  if int(z,16)&p:ops.append(cx(W[-1],q))
 finish(17,1);ops+=tags
 v=compact(km.Circuit('\n'.join(ops)+'\n'))
 assert v.num_qubits==h+35
 v.to_file(str(folder/f'angle_k_{k}.kmb'),format='kmb')
 print(k,h,len(v),v.num_qubits,flush=True)
if __name__=='__main__':
 folder=Path(sys.argv[1])
 for k in [1,5,7]:build(k,128 if k==5 else 127,folder)
