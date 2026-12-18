from pathlib import Path
from hashlib import sha256
import sys, numpy as np
from collections import Counter
from functools import reduce
from operator import xor
from itertools import combinations
here=Path(__file__).resolve().parent;lab=here.parent
import os, json
root=Path('dfthcsos')
from model import *
def Dwords(k):
 return [x^y for x,y in zip(getwords(k-1),getwords(k))]
def delta(k):
 return Dwords(k) if k==0 else [x for j,x in enumerate(Dwords(k))if j%7!=6]
def null(vec):
 b={};k=[]
 for i,v in enumerate(vec):
  a,m=add(b,v,1<<i)
  if not a:k.append(m)
 return k
def dot(a,b):return (a&b).bit_count()&1
def mat(V,n):
 return [XX(1<<i for i,v in enumerate(V)if (v>>j)&1)for j in range(n)]
def orth(V,n):return null(mat(V,n))
def vals(B):
 h=[0]
 for b in B:h+=[x^b for x in h]
 return h
