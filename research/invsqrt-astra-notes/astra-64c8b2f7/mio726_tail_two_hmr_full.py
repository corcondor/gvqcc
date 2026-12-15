import chi63_replay as P
import inspect
L=P.read('child726.kmb')
V=P.__dict__.copy()
D={}
def remember(k,Q,B):
 if k in (25995,26001):D[k]=(Q[:],B[:])
V['remember']=remember
S=inspect.getsource(P.replace).replace('p=[int(x[1:])for x in words[1:]]','p=[int(x[1:])for x in words[1:]]\n        remember(k,Q,B)')
exec(S,V)
V['replace'](L[:26001],[{0:P.plane(i)}for i in range(22)]+[{}for _ in range(14)],[{}for _ in range(6112)],30000)
A=P.add;M=P.mul
Q,B=D[25995]
g=A(P.one,B[2412]); q=lambda i:A(P.one,Q[i])
G=M(M(q(20),q(12)),Q[8])
F=M(G,M(q(33),q(10)))
U=M(q(11),q(2))
print('all-history q31 difference',[(k,x.bit_count())for k,x in M(g,A(Q[31],A(M(U,Q[25]),G))).items()])
print('all-history q25 difference',[(k,x.bit_count())for k,x in M(g,A(Q[25],F)).items()])
print('support',[(k,x.bit_count())for k,x in F.items()])
