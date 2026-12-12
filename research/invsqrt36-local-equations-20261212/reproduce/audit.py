"""Exact binary audit for the L23875 substitution. Original builder Syed Asad Ali."""
from sym import State, add
from patch import patch
import kickmix
p = str(kickmix.Circuit.from_file('start.kmb')).splitlines()
c = str(kickmix.Circuit.from_file('win.kmb')).splitlines()
assert c == patch(p)
private = {'b1385', 'b1386', 'b1777', 'b1778'}
assert not any(private.intersection(x.split()) for x in p[:23874] + p[23945:])
M = State()
M.apply(p[23:23874])
assert all(not m for v in M.q for m in v)
assert all(not M.q[i] for i in (22,27,35))
print('Prefix data wires independent of classical outcomes.')
A = M.fork()
B = M.fork()
A.apply(p[23874:23945], True)
i = c.index('HMR q30 b1387')
B.apply(c[23874:i], True)
assert A.q == B.q and A.rot == B.rot
delta = add(A.sign, B.sign)
print('Local sign residual', [(list(k), v.bit_count()) for k,v in delta.items()])
assert len(delta)==1 and delta[frozenset(['coin_b1385'])].bit_count()==283099
A.apply(p[23945:24236], True)
j = i + 24236 - 23945 + 2
B.apply(c[i:j], True)
assert c[j:] == p[24236:] and A.q == B.q and A.rot == B.rot and A.sign == B.sign
assert len(A.hmr) == len(set(A.hmr)) and len(B.hmr) == len(set(B.hmr))
assert set(A.hmr)-set(B.hmr) == {'b1386'} and not set(B.hmr)-set(A.hmr)
for bit in A.bits.keys() | B.bits.keys():
    if bit not in private:
        assert A.bits[bit] == B.bits[bit]
print('PASS for all x and all symbolic measurement histories.')
