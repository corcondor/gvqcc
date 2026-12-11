from check import *
from collections import Counter
def sym(lines):
 w=[1<<i for i in range(46)]+[0]*82;cs=[]; pos=[]; hmr=[]; ci=47
 for j,l in enumerate(lines):
  op,*s=l.split()
  if op not in ('X','CX','CCX','HMR'):continue
  u=[int(a[1:]) for a in s]
  if op=='X':w[u[0]]^=1<<46
  if op=='CX':w[u[1]]^=w[u[0]]
  if op=='HMR':hmr.append((len(cs),w[u[0]])); w[u[0]]=0
  if op=='CCX':
   a,b,t=u
   cs.append((w[a],w[b]));pos.append(j); w[t]^=1<<ci;ci+=1
 masks=[sum(((a>>i)&1)<<r for r,a in enumerate(w)) for i in range(47,ci)]
 hs=[(x>>47).bit_length()-1 for _,x in hmr]
 return cs,masks,hs,hmr
if __name__=='__main__':
 for k in range(15):
  lines,c,i,s=inspect(k)
  cs,m,hs,hmr=sym(lines)
  outs=[j for j,x in enumerate(c) if x[3]<46]
  u=sum(1<<j for j in outs)
  print(k,len(outs),max((j for j in range(len(c)) if j not in outs)),min(outs),hmr[0][0],len(set(m[j] for j in outs)),sum(bool(((a|b)>>47)&u) for a,b in cs),len(set(a for j in outs for a in cs[j])),[sum(((a>>11)&((1<<35)-1))!=0 for j in outs for a in cs[j])],Counter(m[j] for j in outs).most_common(3))
