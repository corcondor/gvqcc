import sym,kickmix
from inv_guard import audit
from native_kmb import NativeKMB
from functools import reduce
S=str(kickmix.Circuit.from_file('early36.kmb')).splitlines()[23:]
p,q=20198,20239
w=[20,12,8]
assert S[p]=='CCZ q20 q12 q8 if b2415' and S[q]=='CCZ q20 q12 q8 if b2413'
import inspect,textwrap
exec(textwrap.dedent(inspect.getsource(sym.State.apply)).replace("    check(self.stack == [ONE], 'unclosed condition')","    return"),sym.__dict__)
sym.State.apply=sym.apply
a=sym.State();a.apply(S[:p]);d=reduce(sym.mul,[a.q[i] for i in w]);b=a.fork();b.apply(S[p:q]);e=reduce(sym.mul,[b.q[i] for i in w])
D=sym.add(d,e)
print('diff wires',[(i,[v.bit_count() for v in sym.add(a.q[i],b.q[i]).values()])for i in w])
print('delta terms',[(list(m),v.bit_count())for m,v in D.items()])
print('same early guard at late point',a.bits['b2415']==b.bits['b2415'])
B,g,depth,*_=audit(NativeKMB.read('early36.kmb'))
print('probs, xor, depths',B.prob(g[p]),B.prob(g[q]),B.prob(B.XOR(g[p],g[q])),depth[p],depth[q])
print('\n'.join(f'{i}: {S[i]}' for i in range(p-1,q+2)))
T=sym.State();T.apply(S[:20203])
O=sym.ONE
notbit=lambda x:sym.add(O,x)
A=sym.mul(notbit(T.q[33]),notbit(T.q[10]))
P=sym.mul(notbit(T.q[20]),notbit(T.q[12]))
E=T.bits['b2412']; F=T.bits['b2414']; M=T.bits['b2413']
rhs=reduce(sym.mul,[E,T.q[8],P,sym.add(M,sym.mul(F,A))])
def phase_at(i):
 T.apply(S[T.clock:i])
 gate,_,guard=S[i].partition(' if ')
 return reduce(sym.mul,[T.stack[-1],T.bits[guard] if guard else O]+[T.q[int(q[1:])]for q in gate.split()[1:]])
lhs=sym.add(phase_at(20216),phase_at(20239))
print('EXACT_FULL_BRANCH_IDENTITY',lhs==rhs)
