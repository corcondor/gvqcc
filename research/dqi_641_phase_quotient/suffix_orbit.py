# SPDX-License-Identifier: Apache-2.0
"""KMB column layout and active-root reverse iterator."""
import json,struct,mmap,sys,hashlib
from pathlib import Path
import numpy as np

def layout(path):
 f=open(path,'rb'); m=mmap.mmap(f.fileno(),0,access=mmap.ACCESS_READ); h=struct.unpack_from('<4I9Q',m,16); pos=104; cols={}; S={}
 while pos<len(m):
  j,n=struct.unpack_from('<QQ',m,pos);pos+=16
  if j==0:
   l,z=struct.unpack_from('<II',m,pos);name=m[pos+8:pos+8+l].decode();a=struct.unpack_from('<%dI'%z,m,pos+8+l)
   if name.startswith('S'):S[int(name[1:])]=[x&0x7fffffff for x in a]
  else:cols[j]=(pos,n)
  pos+=n
 s=[q for i in range(70) for q in S[i]];assert len(set(s))==840
 ops=np.frombuffer(m,np.uint8,count=cols[1][1],offset=cols[1][0]);arr={i:np.frombuffer(m,'<u4',count=cols[i][1]//4,offset=cols[i][0]) for i in range(2,10)}
 return m,h,s,ops,arr

def revops(ops,arr,start):
 ix={i:len(arr[i]) for i in arr}
 for pos in range(len(ops)-1,start-1,-1):
  raw=int(ops[pos]);q=[]
  for i in ((),(7,),(5,6),(2,3,4))[(raw>>4)&3]:ix[i]-=1;q.append(int(arr[i][ix[i]]))
  b=c=None
  if raw&64:ix[8]-=1;b=int(arr[8][ix[8]])
  if raw&128:ix[9]-=1;c=int(arr[9][ix[9]])
  yield pos,raw,q,b,c

def active_revops(ops,arr,start):
 # The one root scope is assumed active; nested scopes vary.
 depth=0
 for i,r,q,b,c in revops(ops,arr,start):
  if r==1:depth+=1
  elif r==129:depth-=1;assert depth>=0
  yield i,r,q,b,c,depth>1
