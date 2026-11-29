"""Exact GF(4096) residual bridge, independent of a circuit and its wire layout."""
import random
from functools import reduce
from operator import xor

ORDER = 4095
E = [1]
for _ in range(1, ORDER):
    a = E[-1] << 1
    E.append(a ^ 0x1053 if a & 4096 else a)
assert len(set(E)) == ORDER
L = {a: i for i, a in enumerate(E)}
G = [836, 418, 1]
H = [480, 0, 120, 0, 1]
G15_EXTRA = [2349, 3263, 1]
H15 = [916, 0, 0, 0, 1273, 0, 3586, 0, 1]

def mul(a, b):
    return E[(L[a] + L[b]) % ORDER] if a and b else 0

def inv(a):
    return E[-L[a] % ORDER]

def dot(a, b):
    return reduce(xor, (mul(x,y) for x,y in zip(a,b,strict=True)), 0)

def conv(a,b):
    c = [0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            c[i+j] ^= mul(x,y)
    return c

def square(a):
    s = [0]*(2*len(a)-1)
    s[::2] = [mul(x,x) for x in a]
    return s

def pmod(a, m):
    assert m[-1] == 1
    a = list(a) + [0]*max(0, len(m)-1-len(a))
    for i in range(len(a)-1,len(m)-2,-1):
        for j,x in enumerate(m[:-1]):
            a[i-len(m)+1+j] ^= mul(x,a[i])
    return a[:len(m)-1]

def eval_poly(a,x):
    p = 0
    for k in reversed(a):
        p = mul(p,x) ^ k
    return p

def bm(y):
    """Monic minimal forward annihilator, for a long enough exact prefix."""
    c, backup = [1], [1]
    k, gap, d0 = 0,1,1
    for i, v in enumerate(y):
        d = v ^ dot(c[1:k+1], y[i-k:i][::-1])
        if not d:
            gap += 1
            continue
        old = c.copy()
        c += [0]*max(0,len(backup)+gap-len(c))
        f = mul(d,inv(d0))
        for j,x in enumerate(backup):
            c[j+gap] ^= mul(f,x)
        if 2*k <= i:
            k,backup,d0,gap = i+1-k,old,d,1
        else:
            gap += 1
        c += [0]*max(0,k+1-len(c))
    return c[:k+1][::-1]

def fir(p, y):
    return [dot(p, y[i:i+len(p)]) for i in range(len(y)-len(p)+1)]

def extend(seed, h, n):
    u = list(seed)
    assert len(u)==len(h)-1 and h[-1]==1 and n>=len(u)
    while len(u)<n:
        u.append(dot(h[:-1], u[-len(seed):]))
    return u

def middle(p, y, h):
    """Keep h middle products. n = len(y) = len(p)+h-1 divides 4095."""
    n=len(y)
    assert n == len(p)+h-1 and ORDER%n==0 and n%2
    step=ORDER//n
    f=[mul(eval_poly(p[::-1],E[k*step]),eval_poly(y,E[k*step])) for k in range(n)]
    return [dot(f,[E[-j*k*step%ORDER] for k in range(n)]) for j in range(len(p)-1,n)]

def bridge(p, y):
    assert len(p)==18 and p[-1]==1 and len(y)==70
    c,d=pmod(p,G)
    norm=mul(c,c)^mul(418,mul(c,d))^mul(836,mul(d,d))
    ni=inv(norm)
    a=[mul(c^mul(418,d),ni),mul(d,ni)]
    j=pmod(conv(square(a),pmod(p,H)),H)
    assert pmod(conv(p,j),H)==[1,0,0,0]
    r=middle(p,y[:21],4)
    seeds=middle(j,extend(r,H,7),4)
    return extend(seeds,H,70)

def filtered_locator(y,h,w):
    # Require weight as interface, not a circuit-computable branch fact.
    f = fir(h,y[:2*w+len(h)-1])
    p=bm(f)
    if len(p) != w+1 or any(fir(p,fir(h,y))):
        raise ValueError("outside the requested filter/weight model")
    return p

def selftest():
    assert H==square(G) and H15==square(conv(G,G15_EXTRA))
    assert not any(eval_poly(g,x)==0 for g in [G,G15_EXTRA] for x in range(4096))
    rng=random.Random(20261129)
    for w,h in [(17,H),(15,H15)]:
        for _ in range(256):
            roots=rng.sample(E,w)
            coefficients=[rng.choice(E) for _ in range(w)]
            x=[dot(coefficients,[E[L[t]*k%ORDER] for t in roots]) for k in range(70)]
            p=[1]
            for t in roots:p=conv(p,[t,1])
            g=extend([rng.randrange(4096) for _ in h[:-1]],h,70)
            y=list(map(xor,x,g))
            assert p==filtered_locator(y,h,w)
            assert fir(h,y)==fir(h,x)
            if w==17:
                assert bridge(p,y)==g
        print(f"weight={w} filter order={len(h)-1} 256/256 exact locators from 38 contaminated words")
    print("256/256 complete quartic residual reconstructions")
if __name__=="__main__":
    selftest()
