"""Bound a separate decoder for every affine projection at many endpoints.
On a k-dimensional space T containing all lost directions d, construct
a subset of the difference set by pairing words equal off T. If at most
h directions are missing, at most 2h can lie in the common kernel of the
primary operands of all nonlinear products for ANY nonzero d.
"""
from spans import *
import ctypes,sys
from math import ceil
lib=ctypes.CDLL('./diff.so')
lib.scan.argtypes=[ctypes.c_int,ctypes.c_void_p,ctypes.c_int,ctypes.c_void_p,ctypes.c_uint64,ctypes.c_uint64];lib.scan.restype=ctypes.c_uint64
def cluster(v,D,W,k,seed,limit=30000000):
  # Invertible linear shear of the high bits, identity on all of D.
  rng=np.random.default_rng(seed)
  u=sorted(D)+[i for i in W if i not in D]
  assert sorted(u)==W and len(D)<k<len(W)
  col=[1<<i for i in range(len(u))]
  for i in range(len(D),k):col[i]|=(int(rng.integers(1<<(len(u)-k)))<<k)&sum(1<<j for j,x in enumerate(u) if x not in (29,28,13,17))
  tables=np.zeros((5,256),dtype='u8')
  for wire,val in zip(u,col):
     a,b=divmod(wire,8)
     tables[a,np.arange(256)>>b&1!=0]^=val
  m=np.zeros(sym.N,'u8')
  for j in range(5):m^=tables[j,(v>>(j*8))&255]
  ok=np.zeros(1<<k,'u1')
  cnt=lib.scan(len(m),m.ctypes.data,k,ok.ctypes.data,0,limit)
  holes=int(len(ok)-int(ok.sum()));lo=(k-(2*holes).bit_length()+2)//2 if holes else 1000
  return ok,dict(k=k,seed=seed,holes=holes,lower=lo,pairs=cnt,limit=limit)
