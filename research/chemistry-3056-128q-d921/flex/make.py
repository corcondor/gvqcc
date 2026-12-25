from outer import prep
from remix import *
from pathlib import Path
def build(k):
 O=json.loads(Path(f'results/layer{k}.json').read_text())
 H,Q=prep(k,77);Y=H[:17]
 src=km.Circuit.from_file(str(Path('parent')/f'angle_k_{k}.kmb'))
 orig=str(src).splitlines();cut=[i for i,a in enumerate(orig) if a.startswith('CCX ')][len(Q)-1]+1
 seq=orig[:57]
 W=[None,*range(11),17,24,31,38,45,*range(46,46+len(Q))]
 a=46+len(Q);b=a+1
 assert b<=127 and all(s.startswith("CX")for s in orig[52:57])
 def cx(i,j):
  seq.append(f'CX q{i} q{j}'if i!=None else f'X q{j}')
 def applyto(x,a):
  for p in ids(x):cx(W[p],a)
 def roll(x,y):
  if (x&y).bit_count()>2:
   cx(a,b);applyto(x,a);cx(a,b);applyto(x^y,b)
  else:applyto(x,a);applyto(y,b)
 x=y=0
 for layer in O:
  n=len(Y);pending=list(layer);Y.extend([0]*len(layer))
  while pending:
   g,u,v=min(((g,u,v)for g in pending for u,v in [g,g[::-1]]),key=lambda t:((t[1]^x)|(t[2]^y)).bit_count())
   assert u.bit_length()<=n and v.bit_length()<=n
   roll(u^x,v^y);x,y=u,v
   seq.append(f'CCX q{a} q{b} q{W[n+layer.index(g)]}')
   Y[n+layer.index(g)]=apply(Y,u)&apply(Y,v);pending.remove(g)
 roll(x,y)
 B=bs(Y)
 assert len(B)==len(H) and rank(H+Y)==len(Y)
 q={j:0 for j in out};q.update({i:y for i,y in zip(W,Y[:17])});q.update({i:0 for i in range(46,128)})
 for line in orig[57:cut]:
  o,*t=line.split();s=[int(c[1:])for c in t]
  assert o in ('X','CX','CCX')
  q[s[-1]]^=M if o=='X' else q[s[0]] if o=='CX' else q[s[0]]&q[s[1]]
 A=[]
 for i in W:
  r,m=red(B,q[i]);assert not r
  A.append(m)
 assert rank(A)==len(A) and A[0]==1
 for i,j in block_change(A,W):cx(W[i],W[j])
 for i,l in enumerate(A[1:],1):
  if l&1:cx(None,W[i])
 T=bs([q[i]for i in W])
 for i in list(range(a,128))+list(out):
  r,m=red(T,q[i]);assert not r;applyto(m,i)
 c=compact(km.Circuit('\n'.join(seq+orig[cut:])+'\n'))
 print(k,len(src),src.reaction_depth(),len(c),c.reaction_depth(),len(O),flush=True)
 c.to_file(f'layerout/angle_k_{k}.kmb',format='kmb')
if __name__=='__main__':build(int(sys.argv[1]))
