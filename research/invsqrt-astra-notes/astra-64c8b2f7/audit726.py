"""Audit both marker trajectories, all CCX polarities, and the signed pairs at real physical cuts."""
import markerReplay as rt
from formal581 import *
from kq726Build import D,T,V,U,J,PARENT,head725
from itertools import product
P='child484.kmb';B='child599.kmb';C='child726.kmb'
assert sha(P)==PARENT and sha(B)=='c6ee1e373e6d5b754551fa3a6b1f23540261e30aa1ca2c8f449f5bd089ba7ad0' and sha(C)=='64c8b2f7ecf0c1775db144f781d82cb26e9bb0a9137b1625d4f7795d38186374'
k=['']+read(P);c=rt.K=['']+read(C);ref=['']+read(B)
assert ref[8393]=='CCX q15 q16 q31'
print('M edits',len(J),'R edits',len(U),Counter(map(tuple,U.values())),'both',len(set(J)&set(U)))
print('t4554 to 4623 shifts',T,'restoration D',D)
for a,b,al,be,w in product(range(2),repeat=5):
 assert ((a^al)&(b^be)) ^ (al&be) == ((a&b)^(be&a)^(al&b))
 t=(a^w)&(b^w); assert (w^t^(al&(a^w))^(be&(b^w))) == ((a&b)^(al&a)^(be&b)^((a^b^al^be)&w))
print('all 32 one-bit identities pass')
head=head725(k);shift=len(head)-(7132-843)
assert c[843:7132+shift]==head
cut=6413+shift
qkeys=list(range(1,64))
def proj(q,u):return [j for j,x in enumerate(q) if j not in (13,17,28,14,15,18)and ((x>>(u-1))^(x>>(4*u-1)))&1]
for i,g,p,h,q,b in rt.replay(qkeys,0,cut):
 if i==cut:
    x=[proj(q,u) for u in range(1,16)]
    assert x[0]==x[1]==x[2] and all(w==D for w in x[3:])
    print('projected difference M',x[0],'R',x[3],'cut',cut)
labels={i:y for i,y in enumerate(c)if y.startswith('Z_POW')and i>=843 and i<=8912+len(c)-len(k) and len(y)<22}
print('angles',labels)
assert list(labels.values())==['Z_POW q15 0.25','Z_POW q18 1.5','Z_POW q15 0.5','Z_POW q18 0.5','Z_POW q1 1.75']
pulses=[i for i in range(7132+shift,list(labels)[2]+12) if c[i].startswith('CCX')]
print('pulses',[(i,c[i]) for i in pulses]);assert len(pulses)==3
targets=dict(zip(pulses,[0x3000300000007fff,7,0x7ff8]))
Q=[{0:plane(i)}for i in range(22)]+[{}for _ in range(14)]
B=[{}for _ in range(6112)]
A=[];prev=1
sw=c.index("SWAP q21 q30",843);hm=c.index("HMR q21 b290",sw)
pt=c.index('HMR q9 b1657',843)
assert not any('q30'in k[i].split() and k[i].split()[0]in ['HMR','CCX','SWAP','CX','X']and k[i].split()[-1]=='q30' for i in range(843,4555))
for j in sorted(set(labels)|set(pulses)|{6587+shift,7132+shift,sw,hm,pt}):
    Q,B,*_=replace(c[prev:j],Q,B,j-prev);prev=j
    if j in (6587+shift,7132+shift):assert Q[14]=={0:(1<<63)-1}
    if j==sw:assert Q[30]=={0:0x7ff8} and Q[21]=={}
    if j==hm:assert Q[21]=={0:0x7ff8}
    if j==pt:assert Q[9]=={0:7}
    if j in labels:
        i=int(c[j].split()[1][1:]);assert set(Q[i])=={0}
        A.append(Q[i][0]);print(j,c[j],A[-1].bit_count(),A[-1]&7)
    if j in targets:
        a,b,t=[int(x[1:])for x in c[j].split()[1:]]
        w=mul(Q[a],Q[b]);assert w=={0:targets[j]}
        print(j,c[j],'support',w[0].bit_count(),hex(w[0]))
assert A[1]^A[3]==1 and A[1]-A[3]==1
assert A[4]^A[0]==4 and A[4]-A[0]==4
print('PASS all x, R swap',sw,hm,'M HMR',pt,'both signed pointwise differences verified')

