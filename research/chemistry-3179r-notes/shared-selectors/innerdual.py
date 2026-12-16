from inner import *
from collections import defaultdict
import itertools
C=(1<<76)-1
def split(k):
 G,M,S,R=data(k)
 mask=domain(G)
 xx=mask&65535
 xs=list(ids(xx));exc=[i for i in range(16)if i not in xs]
 def l(a):return (a^(a&1)*xx)&xx
 def h(a):return rx(a,0)&C
 def lh(a):return (l(a),h(a))
 N=[(*lh(a),*lh(b),s,i)for i,((p,a,b,z,u,v),s) in enumerate(zip(M,S))if i>=82]
 def col(u,s):return XX(s<<(30*i)for i in ids(u))
 VC=[col(z,s)for u,a,v,b,s,i in N for z in (u,v)]
 gr=defaultdict(list);gs=defaultdict(list)
 for u,a,v,b,s,i in N:
  gr[tuple(sorted((u,v,u^v)))].append(i);gs[s].append(i)
 E=[apply(G,q)for q in null([w&mask for w in G])]
 H=[m for m in E if m>>1216]
 mod=[]
 for x in exc:
  mod.append(rank([rx(m,x)for m in E]))
 B=bs(VC);A=bs(S[82:])
 print(k,'exc',exc,'basis',mod,len(H),'Srank',len(A),'Vrank',len(B),'def',len(VC)-len(B),'Vres',sum(rank([x,y])for x,a,y,b,s,i in N)-len(B),'pl',Counter(map(len,gr.values())),'s',Counter(map(len,gs.values())),'Z',[(i,hex(s),hex(red(A,s)[1]))for u,a,v,b,s,i in N if u==v==0])
 if k in (3,9):
  print('tag factors (gate/pc/x_support)',[(i,p,hex(h(a)),hex(l(b)),hex((b^(b&1)*65535)&65535),[(r,rx(z,r).bit_count())for r in exc])for i,(p,a,b,z,u,v) in enumerate(M[:82]) if i>=74])
  print('plane clusters',[(key,len(r),[hex(S[i])for i in r])for key,r in gr.items()if len(r)>1][:8])
 return G,M,S,R,xs,exc,E,N,VC
if __name__=='__main__':
 for k in (2,3,4,6,8,9,10,12,13,14):split(k)
