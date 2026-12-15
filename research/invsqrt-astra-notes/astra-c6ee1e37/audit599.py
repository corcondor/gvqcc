"""Checks for the 3-row derivative rule, the chosen common direction, pulse supports, and integer differences."""
import markerReplay as rt
from formal581 import *
from kq599Build import V,J,PARENT,buildhead
from itertools import product
P='child484.kmb';C='child599.kmb'
assert sha(P)==PARENT and sha(C)=='c6ee1e373e6d5b754551fa3a6b1f23540261e30aa1ca2c8f449f5bd089ba7ad0'
def diff(a):return ((a>>1)^(3*(a&1)))&3
for a,b in product(range(8),repeat=2):
    possible={diff((a^u)&(b^v))for u in (0,7) for v in (0,7)}
    span={0,diff(a),diff(b),diff(a)^diff(b)}
    assert possible==span
print('PASS all 64 pairs of three-bit functions, all polarities')
k=['']+read(P);c=rt.K=['']+read(C)
print('control edits',len(J),Counter(map(tuple,J.values())),len(V),'fanout',V)
print('source data CCXs',sum(l.startswith('CCX')for l in k[844:4161]))
labels={4293:'Z_POW q15 0.25',4637:'Z_POW q18 1.5',9911:'Z_POW q18 0.5',9991:'Z_POW q1 1.75'}
assert all(c[i]==s for i,s in labels.items())
head=buildhead(k)
shift=len(head)-(7132-843)+2
cut=6413+shift
qkeys=list(range(1,64));d=None
for i,g,p,h,q,b in rt.replay(qkeys,0,cut):
 if i==cut:
    d=[{j for j,x in enumerate(q)if j not in [13,17,28,14,15,18]and ((x>>(u-1))^(x>>(4*u-1)))&1}for u in [1,2,3]]
print('common projected direction at',cut,d)
assert d[0]==d[1]==d[2]and len(d[0])==14
pulses=[i for i in range(7132+shift,7299+1077) if c[i].startswith('CCX')]
print('pulses',[(i,c[i]) for i in pulses])
assert len(pulses)==3
targets={pulses[0]:0x1000000222607fff,pulses[1]:7,pulses[2]:0x7ff8}
Q=[{0:plane(i)}for i in range(22)]+[{}for _ in range(14)]
B=[{}for _ in range(6112)]
A={};prev=1
for j in sorted(set(labels)|set(pulses)|{6587+shift,7132+shift}):
    Q,B,*_=replace(c[prev:j],Q,B,j-prev);prev=j
    if j in (6587+shift,7132+shift):assert Q[14]=={0:(1<<63)-1}
    if j in labels:
        i=int(c[j].split()[1][1:]);assert set(Q[i])=={0}
        A[j]=Q[i][0]; print(j,c[j],A[j].bit_count(),A[j]&7)
    if j in targets:
        a,b,t=[int(x[1:])for x in c[j].split()[1:]]
        w=mul(Q[a],Q[b]);assert w=={0:targets[j]}
        print(j,c[j],'support',w[0].bit_count(),hex(w[0]))
assert A[4637]^A[9911]==1 and A[4637]-A[9911]==1
assert A[9991]^A[4293]==4 and A[9991]-A[4293]==4
print('PASS all x: both signed pointwise differences')

