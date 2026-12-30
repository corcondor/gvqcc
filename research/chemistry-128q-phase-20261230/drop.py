import numpy as np, kickmix as km
from pathlib import Path
from functools import reduce
from operator import xor
import sys
N=1219
ALL=(1<<(2*N))-1
def bitmap(x):
    return int.from_bytes(np.packbits(x,bitorder='little').tobytes(),'little')
def mask(i):
    return bitmap(((np.arange(2*N)%N)>>i)&1)
def initial(w,k):
    word=np.vstack([w[:,5*(k-1):5*k] if k else np.zeros_like(w[:,:5]),w[:,5*k:5*(k+1)]])
    return [mask(i) for i in range(11)]+[bitmap((word[:,i//7]>>(i%7))&1) for i in range(35)]+[0]*82
def reduce2(B,v,m=0):
    while v:
        i=v.bit_length()
        if i not in B:break
        a,b=B[i];v^=a;m^=b
    return v,m
def add(B,v,m=0):
    r,s=reduce2(B,v,m)
    if r:B[r.bit_length()]=r,s
    return r,s
def ids(m):
    while m:
        v=m&-m;yield v.bit_length()-1;m^=v
def app(V,m):
    return reduce(xor,(V[j] for j in ids(m)),0)
def read(folder,k):
    c=km.Circuit.from_file(str(Path(folder)/f'angle_k_{k}.kmb'))
    z=np.load(Path(folder)/'submission.npz')['angle_words'].astype(int)
    if z.shape!=(N,75) or z.min()<0 or z.max()>127 or c.num_qubits>128:raise ValueError('unsupported family')
    q=initial(z,k)
    vals=[ALL]+q[:46]
    lin=[1<<(i+1) if i<46 else 0 for i in range(128)]
    steps=[];u=[];mxy=[]
    for pos,line in enumerate(str(c).splitlines()):
        op,*args=line.split()
        if op in ('X','CX','CCX','HMR'):
            if 'if' in args:raise ValueError('conditional data')
            a=int(args[0][1:])
            if op=='HMR':lin[a]=0
            if op=='X':lin[a]^=1
            if op=='CX':lin[int(args[1][1:])]^=lin[a]
            if op=='CCX':
                b,d=map(lambda t:int(t[1:]),args[1:])
                x,y=lin[a],lin[b];v,w=app(vals,x),app(vals,y)
                steps.append((pos,d,lin.copy()));u.append((v,w));mxy.append((x,y))
                lin[d]^=1<<len(vals);vals.append(v&w)
        elif op not in ('Z','CZ','NEG','BIT_INVERT','REGISTER','APPEND_TO_REGISTER'):raise ValueError(op)
    return vals,steps,mxy,u,lin
def diff(vals,mxy,u,lin,changes):
    E=[0]*len(vals)
    for j in range(min(changes),len(u)):
        if j in changes:
            E[j+47]=changes[j]
        else:
            x,y=mxy[j]; v,w=u[j]
            dx=app(E,x);dy=app(E,y)
            E[j+47]=(v&dy)^(w&dx)^(dx&dy)
    return [app(E,t) for t in lin[:46]]
