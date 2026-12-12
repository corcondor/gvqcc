"""Synthesize nested selectors under signed cleanup constraints. Original circuit by Syed Asad Ali."""
from fast import *
from itertools import combinations
import json,kickmix
def mat(v):
 B={};ker=[]
 for i,x in enumerate(v):
  r=add(B,x,1<<i)
  if r!=None:ker.append(r)
 return B,ker
def coset(v,K):
 a=[v]
 for k in K:a+=[x^k for x in a]
 return a
v=(1<<63)-1
abc=(1<<15)-1
base=[i for i in range(37) if i not in (13,14,15,17,18,28)]
def states():
 for i,g,w,j,c,q,t,b,stack in replay(8192,allzero=True):
  l=i-24
  if l==6609:P=q.copy();assert P[14]==v
  if l==7455:
   Q=mat(P+[a&b for a,b in combinations(P,2)])[0]
   print('ranks V,V+Y,Q,Q+Y',len(mat(P)[0]),len(mat(P+q)[0]),len(Q),len(mat([x[0] for x in Q.values()]+q)[0]))
   break
 a=P.copy();a[17]^=v
 b=a.copy()
 for i in [17,31,22,3,24]:b[i]^=1
 c=b.copy()
 for i in [17,32,11,6,10,23,30,21,27,1,29]:c[i]^=6
 for i in [35,25,22,32,0,3,4,2,6,10,33,8,26,23,21,27,24]:c[i]^=4
 d=c.copy();d[15]=abc^7
 return a,b,c,d
def choice(T,y,S,lines):
 B,K=mat([T[j]&S for j in lines]);u=solve(B,y)
 if u==None:return None
 return [lines[j] for j in vec(min(coset(u,K),key=lambda z:(z.bit_count(),z)))]
def search():
 a,b,c,d=states()
 B,K=mat([a[j]&abc for j in base]);r=solve(B,abc)
 L=coset(r,K)
 assert len(mat([a[j]&v for j in base])[0])==31
 print('selectors',len(L),'kernel',len(K))
 fixes={0:[]}
 for j in base+[17]:
  for x,t in list(fixes.items()):
   y=x^(d[j]&(abc^7))
   if y not in fixes or len(fixes[y])>len(t)+1:fixes[y]=t+[j]
 hist=Counter(); counts=Counter(); best=999
 for u in sorted(L,key=int.bit_count):
  L0=[base[j] for j in vec(u)]
  w=xorlist(a,L0)&v
  hist[w.bit_count()]+=1
  if len(L0)==1 and L0==[36]:continue
  z=[];fee=2*(len(L0)-1)
  for T,y,S,lines,k in [(d,w,v,base+[15,17],1),(a,1,w,base,2),(b,1,w,base+[17],1),(b,6,w,base+[17],2),(c,abc^7,w,base+[17],2),(c,6,w&~(abc^7),base+[17],1)]:
   row=choice(T,y,S,lines)
   if row is None:break
   z.append(row);fee+=k*(len(row)-1)+1
  counts[len(z)]+=1
  if len(z)==6:
   fix=fixes.get(xorlist(c,z[-1])&(abc^7))
   assert fix is not None
   if not fix:fix=[]
   fee+=len(fix);z.append(fix)
  if len(z)==7 and fee<best:
   best=fee;out=(L0,*z);ww=w
   print('best',fee,w.bit_count(),out,flush=True)
 print(sorted(hist.items()),counts)
 Path('selector.json').write_text(json.dumps(dict(columns=out,active=[i+1 for i in vec(ww)],histogram=hist,survivors=counts),indent=2)+'\n')
if __name__=='__main__':search()
