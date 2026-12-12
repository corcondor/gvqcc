from states import *
from itertools import permutations
def edges(m,i):
 A=E[:-1]+inds(m^1<<i)
 b=[L[k] for k in A];v=L[i]
 a,b1=quad(b+[B[8]]),quad(b+[B[21]])
 return [solve(basis(U)[0],v)!=None for U in (a,b1,a+b1)]
@cache
def available(m,i):
 a=E[:-1]+inds(m^1<<i)
 return solve(basis(quad([L[k]for k in a+[8]]))[0],L[i])!=None
def enumcross():
 paths={mask(Z):[]};post={}
 for k in range(9,0,-1):
  for s in [m for m in paths if m.bit_count()==k]:
   post.setdefault(s,paths[s]+[21])
   for i in inds(s):
    if i==6:continue
    t=s^1<<i
    if available(s,i):paths.setdefault(t,paths[s]+[i])
    elif edges(s,i)[2]:post.setdefault(t,paths[s]+[i,21])
 print('B10-measured, before last CCX: states',len(paths))
 for k in range(9,0,-1):
  for s in [m for m in post if m.bit_count()==k]:
   for i in inds(s):
    t=s^1<<i
    if 1<<i in stat(t):post.setdefault(t,post[s]+[i])
 print('after crossing',len(post),'by remaining dimension',Counter(m.bit_count() for m in post))
 for m,s in post.items():
  if m.bit_count()<=3:print('survive',inds(m),s)
 return paths,post
if __name__=='__main__':
 p,q=enumcross()
 for v in json.load(open('result.json')):
  m,i,j,s,w=v
  if w and m.bit_count()==5:print('joint',p.get(m),q[m],inds(m),i,j,edges(m,i),edges(m^1<<i,j))
