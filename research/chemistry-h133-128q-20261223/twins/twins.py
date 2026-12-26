"""Bank 7, H133. Jointly choose two products in T91 and all short-fiber extensions.

Run from this folder after building twins.cpp. Any proposal is rechecked
independently over complete vectors in Python before a file is written.
"""
import json
from pathlib import Path
import subprocess
import sys

def red(B, x):
    while x:
        pivot = x.bit_length()-1
        if pivot not in B:
            break
        x ^= B[pivot]
    return x

def adjoin(B, x):
    x = red(B, x)
    if x:
        B[x.bit_length()-1] = x
    return bool(x)

def bs(columns):
    B = {}
    for x in columns:
        adjoin(B, x)
    return B

def ws(v):
    return ' '.join(f'{(v >> (64*i)) & ((1 << 64)-1):x}' for i in range(4))

def get(s):
    return sum(int(y, 16) << (64*i) for i, y in enumerate(s))

def row_word(d, r, lo):
    """Thirty-bit contribution of the stored interpolation for row r, point lo."""
    h, u, v = d['coeff_H_199'], d['hu_199'], d['hv_199']
    out = sum(((t >> r) & 1) << j for j, t in enumerate(h))
    if lo:
        out ^= sum(((d['coeff_L'] >> (7*j+lo-1)) & 1) << j for j in range(30))
    for i, (pu, pv, direction) in enumerate(d['gates']):
        a = ((u[i] >> r) & 1) ^ (((pu >> (lo-1)) & 1) if lo else 0)
        b = ((v[i] >> r) & 1) ^ (((pv >> (lo-1)) & 1) if lo else 0)
        if a & b:
            out ^= direction
    return out

def main():
    source = Path(sys.argv[1] if len(sys.argv)>1 else 'new.json')
    cache = Path(sys.argv[2] if len(sys.argv)>2 else 'old.rows')
    dest = Path(sys.argv[3] if len(sys.argv)>3 else 'tw.json')
    seed = int(sys.argv[4]) if len(sys.argv)>4 else 6666621
    trials = int(sys.argv[5]) if len(sys.argv)>5 else 60000
    d = json.loads(source.read_text())
    R = {int(a):b for a,b in json.loads(cache.read_text()).items()}
    f = d['n_f8']
    F = (1 << f)-1
    U, P = d['U81_199'], d['p1_199']
    h, u, v, z = (d[k] for k in ('H_199','hu_199','hv_199','coeff_H_199'))
    S = U + d['vchain']
    T = U+[w for i in d['first_gates'] for w in (u[i],v[i])]+d['partial_controls']
    assert len(U) == 64 and not P & ((1<<132)-1)
    assert len(bs(T)) == 88 and f == 130 and d['nr'] == 219
    assert set(R) == set(range(132,219))
    assert all(1 <= len(Z) <= 63 and all(0 <= x <= F for x in Z) for Z in R.values())
    lines = [f'{len(U)} {len(T)} {len(R)} {trials} {seed}', *map(ws,U+T+[P])]
    for i,Z in sorted(R.items(), key=lambda t:len(t[1])):
        lines.extend([f'{i} {len(Z)}', *map(ws,Z)])
    ts = subprocess.run([Path(__file__).resolve().with_name('twins')],
        input='\n'.join(lines)+'\n', text=True, stdout=subprocess.PIPE, check=True)
    extra = []
    for line in ts.stdout.splitlines():
        vals = line.split()
        assert len(vals) == 12
        a,b,y = [get(vals[j:j+4]) for j in range(0,12,4)]
        assert (a & b)^y in (0,P)
        B = bs(U+[P])
        assert not red(B,a) and not red(B,b)
        extra.append((a,b,y))
    assert len(extra) == 2
    xold = {r:sum((h[i]>>r&1)<<i for i in range(f)) for r in range(f,d['nr'])}
    xp = dict(xold)
    ext = [y for a,b,y in extra]
    for r,L in R.items():
        xp[r] = next(m for m in L if all(not (((m & y).bit_count()^(y>>r))&1) for y in ext))
    def update(w):
        return (w & F)^sum(((w & F & x).bit_count()%2)<<r for r,x in xp.items())
    assert list(map(update,ext)) == ext and all(update(w)==w for w in S)
    ps = [P,d['p2_199'],d['p3_199']]
    sb = bs(U+ps)
    assert all(adjoin(sb,y) for y in ext)
    lifted = bs(list(map(update,T))+ps)
    assert len(lifted)==91 and len(sb)==69 and all(not red(lifted,a&b) for a,b,y in extra)
    new = dict(d,H_199=list(map(update,h[:f]))+h[f:],hu_199=list(map(update,u)),
               hv_199=list(map(update,v)),coeff_H_199=list(map(update,z)),
               partial_controls=list(map(update,d['partial_controls'])))
    points = [(i,int(lo)) for i, row in enumerate(d['rows']) for lo in row]
    assert len(points)==1219 and all(row_word(d,i,j) == row_word(new,i,j) for i,j in points)
    dest.write_text(json.dumps(new))
    dest.with_suffix('.pairs').write_text(json.dumps([(a,b) for a,b,y in extra]))
    print('PASS',len(points),'points, 30 bits,',sum(xp[r]!=xold[r] for r in R),'changed short fibers')

if __name__=='__main__':
    main()
