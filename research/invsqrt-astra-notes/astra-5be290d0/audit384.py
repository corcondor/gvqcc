"""Replay the care-set embedding and the exact dirty-write witness from a real KMB prefix."""
from audit364 import X,mask,y,N
from kq383 import CP,B,g3,E,I,J,C,U,Y0,M,i,o,j,l,h,n,z,r,b,c,d,e,comb,tryP,space,degl
from kq367Proof import word,indices
from kq384Build import read,PARENT,sha
import numpy as np
from collections import Counter
from itertools import product
A=word(X,[1,16,18,21,23,27,34,35,12,20,8,26])
A1=word([y],[0])
s,counts=np.unique(A.astype(np.uint32)+4096*A1.astype(np.uint32),return_counts=True)
assert len(s)==len(U)==len(set(U))==1554
assert {int(j0):int(k0)for j0,k0 in zip(U,Y0)}=={int(t)&4095:int(t)>>12 for t in s}
table={int(t)&4095:int(cnt)for t,cnt in zip(s,counts)}
def weight(v):
    return sum(table[U[k]]for k in indices(v))
def zrank(v):
    return [len(space(B[:-1],k,v))for k in (1,2,3,4)]
a=i^j^z;v=o^z
assert CP==C&a&v and CP.bit_count()==95
A3,A4,A5,T3,T4,T5=tryP(CP,g3)
assert (A3,A4,A5,T3,T4,T5)==(26,545,66,50,258,1073)
S=comb(B,A3);T=comb(B,A4);W=comb(B,A5)
G5=W&comb(B,T5)
G4=T&(comb(B,T4)^G5)
G3=S&(comb(B,T3)^G4)
G2=v&(i^j^v^G3)
Y=M^i^j^(I&n)^(C&(i^I))^(C&a&(i^j^o^I^G2))
Y0test=sum(int(a0)<<p0 for p0,a0 in enumerate(Y0))
assert Y==Y0test
assert G3==((S&comb(B,T3))^(S&T&(comb(B,T4)^G5)))
assert not ((G3^g3)&CP)
oldcoords=[i,o,j,h,z,r,b,c,d,e,I,J]
print('rows=1554 C/A1/A2 supports',*[t.bit_count()for t in (C,C&a,CP)],'input counts',*[weight(t)for t in (C,C&a,CP)])
print('CP decoded state labels 1-based bit weights q1,q16,q18,q21,q23,q27,q34,q35,q12,q20,q8,q26',[U[k]for k in indices(CP)])
print('G3 changed rows', (G3^g3).bit_count(),'changed actual inputs',weight(G3^g3),'changed on CP',((G3^g3)&CP).bit_count())
print('ranks on CP at d=1..4:',zrank(CP),'degree CP G3 bare h only, h+I, h+I and G5',degl([x for x in oldcoords if x!=I],g3,CP),degl(B[:-1],g3,CP),degl(B[:-1]+[G5],g3,CP))
print('full truth degree of new G3 with G5 lift',degl(B[:-1]+[G5],G3))
Q=read('child384.kmb')
assert sha('child367.kmb')==PARENT
for a0,delta in [(13277,0),(13642,365)]:
    assert Q[a0-1]=='CCX q1 q18 q7'
    for k,s0 in [(13328,'CCX q18 q1 q15'),(13340,'CCX q16 q1 q7'),(13350,'CCZ q15 q1 q7'),(13381,'HMR q30 b1382'),(13398,'CCZ q23 q1 q8'),(13406,'HMR q9 b1357')]:
        assert Q[k+delta-1]==s0
print('PASS five-stage witness exactly verified over',N,'inputs, dirty line q7=I+G2, retained g5=q9. Not a global lower bound.')

