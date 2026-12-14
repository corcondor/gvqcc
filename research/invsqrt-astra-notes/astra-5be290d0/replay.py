from pathlib import Path
import hashlib
import kickmix as km
import numpy as np
import sys,random
from collections import Counter
N=3133452
mask=(1<<N)-1
def plane(i):
    k=1<<i; u=((1<<k)-1)<<k; k*=2
    while k<N+1: u|=u<<k; k*=2
    return (u>>1)&mask

def unpack(x):return np.unpackbits(np.frombuffer(x.to_bytes((N+7)//8,'little'),dtype='u1'),bitorder='little')[:N]
def word(q,ns):
    return sum((unpack(q[i]).astype('i4')<<j for j,i in enumerate(ns)),np.zeros(N,dtype='i4'))
