import numpy as np,kickmix as km,json
from closure import bitmap
from transitions import stream
from pathlib import Path
N=1219
mask=(1<<N)-1
M=mask|(mask<<N)
def red(b,x,v=0):
 while x and (p:=x.bit_length()-1) in b:
  a,c=b[p];x^=a;v^=c
 return x,v
def basis(xs):
 b={}
 for i,x in enumerate(xs):
  a,c=red(b,x,1<<i)
  if a:b[a.bit_length()-1]=a,c
 return b
def inds(x):
 while x:
  i=x&-x;yield i.bit_length()-1;x-=i
def vec(a):return a|(a<<N)
def run(folder,k,case):
 w=np.load(folder+'/submission.npz')['angle_words'].copy()
 assert case==-1
 tab=stream(w);both=np.vstack((tab[:,k],tab[:,k+1]))
 q=[vec(bitmap((np.arange(N)>>i)&1)) for i in range(11)]+[bitmap((both[:,j//7]>>(j%7))&1) for j in range(35)]+[0]*82
 goal=[(x>>N)|((x&mask)<<N) for x in q]
 lines=str(km.Circuit.from_file(folder+f'/angle_k_{k}.kmb')).splitlines()
 raw=[];gates=[];s=0
 for l,line in enumerate(lines):
  op,*ar=line.split()
  if op not in ['CCX','HMR','CX','X']:continue
  a=[int(x[1:]) for x in ar]
  i=a[0]
  if op=='CCX':
   if a[2]>=46 and s==0:pass
   else:s+=1
   gates.append((l,a,q[i],q[a[1]]))
   if s==1:cut=q.copy()
   q[a[2]]^=q[i]&q[a[1]]
  if op=='CX':q[a[1]]^=q[i]
  if op=='X':q[i]^=M
  if op=='HMR':q[i]=0
 return lines,gates[-s:],cut,[a^b for a,b in zip(q,goal)]

