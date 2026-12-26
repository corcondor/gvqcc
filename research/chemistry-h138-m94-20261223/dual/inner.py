"""Packed Boolean vectors with most significant pivot first."""
from pathlib import Path
from operator import xor
from functools import reduce
import sys,os
import numpy as np
root=Path(os.getenv('ANGLE_PARENT',Path(__file__).resolve().parent.parent/'pr697'/'base'))
N=1219
M=(1<<N)-1
def col(x):return int.from_bytes(np.packbits(x,bitorder='little').tobytes(),'little')
addresses=[col((np.arange(N)>>i)&1)for i in range(11)]
words=np.load(root/'submission.npz',allow_pickle=False)['angle_words'].astype('uint8')
import hashlib
assert hashlib.sha256(words.tobytes()).hexdigest()=='1f83fa82a8ce8c6d2725a28519caffac54e36e4e21d105085c090fad282768c6'
def word(k):
 if k<0:return [0]*35
 return [col((words[:,5*k+j//7]>>(j%7))&1)for j in range(35)]
getwords=word
def XX(t):return reduce(xor,t,0)
def ids(x):
 while x:
  a=x&-x;yield a.bit_length()-1;x^=a
def red(B,v,m=0,add=False):
 while v:
  j=v.bit_length()-1
  if j not in B:
   if add:B[j]=(v,m)
   break
  z,c=B[j];v^=z;m^=c
 return v,m
def add(B,x,m=0):return red(B,x,m,True)
def bs(A):
 B={}
 for i,v in enumerate(A):add(B,v,1<<i)
 return B
def apply(A,x):return XX(A[i]for i in ids(x))
def rank(A):return len(bs(A))
def null(A):
 B={};L=[]
 for i,x in enumerate(A):
  r,m=add(B,x,1<<i)
  if not r:L.append(m)
 return L
def orth(A,n):
 B=bs(A);R=[]
 for i in range(n):
  if i in B:continue
  z=1<<i
  for j in sorted(B):
   if (B[j][0]&z).bit_count()&1:z|=1<<j
  R.append(z)
 return R
