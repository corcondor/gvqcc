"""Exact original gadget verification for every legal input and HMR history.
Original InvSqrt circuit builder Syed Asad Ali. See NOTICE and LICENSE.txt.
"""
from check import *


def verify(path):
    assert hashlib.sha256(path.read_bytes()).hexdigest() == PIN
    r = str(kickmix.Circuit.from_file(str(path))).splitlines()[23:]
    sym.N = 3133452
    sym.ALL = (1 << sym.N) - 1
    sym.ONE = {frozenset():sym.ALL}
    s = sym.State()
    s.apply(r[:15984])
    q = list(map(constant,s.q))
    assert q[23] == (sym.ALL ^ q[6]) & (sym.ALL ^ q[5]) & (sym.ALL ^ q[10]) & (sym.ALL ^ q[24]) & q[26]
    assert not q[7]
    s.apply(r[15984:15985],True)
    assert s.sign == {frozenset(['coin_b1403']):q[23]}
    assert not s.q[23]
    before=s.q.copy()
    s.apply(r[15985:START],True)
    assert s.q==before and s.stack==[sym.ONE] and not s.sign and not s.rot
    assert not any({'b1403','b1405','b1406'}.intersection(z.split()) for z in r[START:])
    return dict(inputs=sym.N, support=q[23].bit_count(), mismatch=0, symbolic_HMR=True)


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Enable Python assertions')
    print(json.dumps(verify(Path(sys.argv[1]) if len(sys.argv)>1 else path_default()),indent=2))
