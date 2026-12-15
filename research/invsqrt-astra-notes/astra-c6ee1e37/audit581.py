"""Independent state-difference/rank and cost audit at the physical KMB cuts."""
from formal581 import read,sha,N,km,mask,replace,plane,indices
from kq581Build import PARENT,V,J,buildhead,setup,dot,pulse
from collections import Counter
from pathlib import Path
from itertools import combinations
P='child484.kmb';C='child581.kmb'
assert sha(P)==PARENT and sha(C)=='91b76a8be2cf995661703bcebe381cdfc3e6db6b80506a2623f5545d42f2dc25'
l=['']+read(P);a=['']+read(C)
nhead=buildhead(l)
assert a[843:843+len(nhead)]==nhead
shift=len(nhead)-(7132-843)
assert len(J)==45 and len(V)==27 and 9 in V
print('control count',len(J),'toggles',Counter(map(tuple,J.values())),'fanout after preserving q9',len(V)-1,'first shift',shift)
last={}
def live(full,i):
 Q=[{0:plane(j)}for j in range(22)]+[{}for _ in range(14)]
 B=[{}for _ in range(6112)]
 x,Q,B=last.get(id(full),(1,Q,B));assert x<=i
 q,b,*_=replace(full[x:i],Q,B,i-x);last[id(full)]=(i,q,b)
 assert not any(z for j in q for z in j)
 return [v.get(0,0) for v in q]
D=[]
for lines,at in [(l,6413),(a,6413+shift)]:
 q=live(lines,at)
 d=[tuple(i for i,v in enumerate(q) if i not in (13,17,28,14,15,18) and ((v>>(x-1))^(v>>(4*x-1)))&1)for x in [1,2,3]]
 print('physical pre',at,d)
 D.append(d)
assert D[1][0]==D[1][1]!=D[1][2]
assert D[1][0] and D[1][2]
q=live(a,6587+shift)
assert q[14]==(1<<63)-1
print('target chi=q14 restored by',6587+shift)
before=live(a,7132+shift)
C1=[0x287bb35ab,0x4b81aa6,0x8113ab7,0xaa1e30]
pulses=[(i,v) for i,v in enumerate(a) if i>=7132+shift and i<7299+len(a)-len(l) and v.startswith('CCX')]
print('pulses',pulses)
assert len(pulses)==4
for (i,s),tar in zip(pulses,[None,4,7,0x7ff8]):
 q=live(a,i);g,f,v,t=s.split()
 prod=q[int(f[1:])]&q[int(v[1:])]
 print('CCX',i,'targetmask',hex(prod&((1<<63)-1)),'popcount',prod.bit_count())
 assert prod.bit_length()<=63
 if tar is not None:assert prod==tar
 else:assert prod.bit_count()==22 and prod&32767==32767
for c in [P,C]:
 z=km.Circuit.from_file(c)
 print(c,len(z),z.num_qubits,z.operation_statistics().num_toffoli_like,z.reaction_depth())
print('PASS pulses')

