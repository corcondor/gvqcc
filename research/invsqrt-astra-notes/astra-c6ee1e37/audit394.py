"""Verify the cubic recovery, its 9-coordinate relation and two fixed-cut Pluecker obstructions."""
from audit364 import P,x,mask,N,val,K as entry
from kq394Build import sha,PARENT,read,forms,support
from functools import reduce
from itertools import combinations
from collections import Counter
import numpy as np, random
K=['']+read('child384.kmb'); Q=['']+read('child394.kmb')
assert sha('child384.kmb')==PARENT
assert sha('child394.kmb')=='2b4ab011e0448e837a2318666c43b5b84e6185224b487d427ef75afdf0a50c26'
assert K[13025:13060]==entry[13019:13054]
assert K[13061:13063]==entry[13055:13057]
bare=K[13497:13531]+K[13533:13545]+K[13551:13565]+K[13566:13630]
held=[op for op in bare[1:]if 'b1365'not in op]
assert len(bare)==124 and bare[39]=='CX q18 q9'and held[67]=='CCX q8 q35 q7'
def trajectory(q0,ops,M):
    q=q0[:];expose=-1
    for k,s in enumerate(ops+['END']):
        yield k,q,expose
        expose=None
        a=s.split();g=a[0]
        if g not in ('CX','X','HMR','CCX','SWAP'):continue
        p=[int(t[1:]) for t in a[1:]if t.startswith('q')]
        if g=='HMR':q[p[0]]=0
        elif g=='X':q[p[0]]^=M
        elif g=='CX':q[p[1]]^=q[p[0]]
        elif g=='SWAP':q[p[0]],q[p[1]]=q[p[1]],q[p[0]]
        elif g=='CCX':q[p[2]]^=q[p[0]]&q[p[1]];expose=p[2]
r=P[9]^((P[9]^P[21])&P[26])
R4=r^((P[18]^r)&(P[23]^r))
phi=reduce(int.__xor__,[val(s,x)for s in K[13025:13060]])
R3=x[7]^(x[21]&x[23])
ts=[phi^R3, phi^R3^R4,phi,phi^R4,R4]
triple=reduce(int.__and__,(reduce(int.__xor__,(P[j]for j in f))for f in forms))
quad=reduce(int.__xor__,(mask if i<0 else P[i]if j<0 else P[i]&P[j]for i,j in support))
m=next(q for k,q,_ in trajectory(P,bare,mask) if k==39)
late=m[9]&(m[21]^m[34])
assert (phi^R4)==triple^quad^late
assert Q[12945]=='BIT_INVERT b6104 if b2147'and Q[12961]=='CCZ q18 q15 q9'
assert Q[13589:13591]==['CZ q9 q21','CZ q9 q34']and Q[13599]=='Z q9 if b6104'
print('PASS all',N,'inputs: triple, early 20 free corrections, two later CZ recover phi2147 XOR R4; exact supports',triple.bit_count(),quad.bit_count(),late.bit_count())
def add(A,v,h=0,save=True):
    while v:
        k=v.bit_length()
        if k not in A:break
        q,s=A[k];v^=q;h^=s
    if save and v:A[v.bit_length()]=v,h
    return v,h
def projected(n=8192):
    idx=np.array(random.Random(47).sample(range(N),n))
    def proj(v):return int.from_bytes(np.packbits(np.unpackbits(np.frombuffer(v.to_bytes((N+7)//8,'little'),dtype='uint8'),bitorder='little')[idx],bitorder='little').tobytes(),'little')
    return list(map(proj,P)), list(map(proj,ts)), (1<<n)-1
A9=[9,15,16,18,21,23,26,33,35]
A18=[1,7,8,9,12,14,15,16,18,20,21,23,26,27,30,33,34,35]
def project(q,t,M,ops,cut,axes):
    b0={};add(b0,M)
    for k,s,a in trajectory(q,ops,M):
        if k==cut:W=s[:]
        if a is None:continue
        for i in range(36)if a==-1 else [a]:
            add(b0,s[i])
            for j in range(i)if a==-1 else range(36):add(b0,s[i]&s[j])
    D2=len(b0)
    triples=list(combinations([i for i in axes if W[i]],3));kernel=[]
    for k,row in enumerate(triples):
        x,c=add(b0,reduce(int.__and__,[W[i]for i in row]),1<<k)
        if not x:kernel.append(c)
    f,w=add(b0,t,save=False);assert f==0
    print('cut',cut,'D2',D2,'D3',len(b0),'triples',len(triples),'kernel',len(kernel))
    return triples,kernel,w
def rank(tr,w):
    B={}
    for i in range(36):
        row=0
        for j,abc in enumerate(tr):
            if w>>j&1 and i in abc:
                a,b=[x for x in abc if x!=i];row^=1<<(a*36+b)
        add(B,row)
    return len(B)
q,t,M=projected()
T,J,W=project(q,t[3],M,bare,0,A9)
assert len(J)==1
ranks=[rank(T,W^v)for v in (0,J[0])]
print('9-coordinate representatives: contraction ranks',ranks)
assert set(ranks)=={6,3}
blade=0
from itertools import product
for abc in product(*forms):
    if len(set(abc))==3:blade^=1<<T.index(tuple(sorted(abc)))
assert blade in (W,W^J[0])and rank(T,blade)==3
for ops,cut,which,axes,expected in [(bare,0,2,(9,15,21,23,26),39),(held,68,1,(18,7,14,26,34),46)]:
    T,J,W=project(q,t[which],M,ops,cut,A18)
    x0,a,b,c,d=axes
    ix=[T.index(tuple(sorted((x0,i,j))))for i,j in [(a,b),(c,d),(a,c),(b,d),(a,d),(b,c)]]
    assert all(all(not(v>>i&1)for i in ix)for v in J)
    six=sum(((W>>k)&1)<<j for j,k in enumerate(ix))
    assert six==expected and (six&(six>>1)&21).bit_count()%2==1
    print('obstruction axes',axes,'six low to high',list((six>>j)&1 for j in range(6)),'Pfaffian=1; rules out one CCZ on these axes, fixed cut and path only.')
print('PASS line positions, all-input cubic lift, projected degree-3 calculations; does not claim general optimality.')
