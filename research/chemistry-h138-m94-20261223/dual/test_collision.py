"""Deterministic checks against all right controls for small matrices."""
import os
import random
import subprocess
import time
from pathlib import Path

exe = Path(__file__).resolve().parent / "collision"
step = 0x9e3779b97f4a7c15
mask = (1 << 64) - 1


def controls(n,seed):
    x = seed ^ step
    while True:
        x = (x+step)&mask
        z = ((x^(x>>30))*0xbf58476d1ce4e5b9)&mask
        z = ((z^(z>>27))*0x94d049bb133111eb)&mask
        a = (z^(z>>31))&((1<<n)-2)
        if a:
            yield a


def instance(n,l,h,q,seed,trials=1,threads=1):
    rng = random.Random(seed)
    entries = [(rng.getrandbits(l),rng.getrandbits(h),rng.getrandbits(q))
               for _ in range(n*n)]
    cmd = [f"{n} {64+h} {trials} {seed:x}"]
    cmd.extend(f"{x:x} {y:x}" for x,y,_ in entries)
    cmd.extend(f"{z:x}" for _,_,z in entries)
    t = time.monotonic()
    out = subprocess.check_output([exe],input=('\n'.join(cmd)+'\n').encode(),
             env={**os.environ, "OMP_NUM_THREADS":str(threads)})
    elapsed = time.monotonic()-t
    def get(a,b):
        x=y=z=0
        for i in range(n):
            if not (a>>i)&1:
                continue
            for j in range(n):
                if (b>>j)&1:
                    r,s,t=entries[n*i+j]
                    x^=r
                    y^=s
                    z^=t
        return x,y,z
    if out:
        a,b,c,d = [int(x,16) for x in out.split()]
        assert all(x!=0 and x<(1<<n) and x%2==0 for x in [a,b,c,d])
        assert not (b&(a&-a)) and not (d&(c&-c))
        x,y,z = get(a,b)
        u,v,w = get(c,d)
        assert x==u!=0 and y==0 and z!=w
    if trials==1:
        gen=controls(n,seed)
        i,j=next(gen),next(gen)
        if out:
            assert (a,c)==(i,j)
        cols = lambda k: [get(k,x) for x in range(2,1<<n,2) if not x&(k&-k)]
        first,second=cols(i),cols(j)
        assert bool(out)==any(x==u!=0 and y==0 and z!=w
                             for x,y,z in first for u,v,w in second), (seed,n)
    return bool(out),elapsed


if __name__ == '__main__':
    hits=0
    for s in range(120):
        n=3+(s%6)
        hits+=instance(n,n-2,s%5,s%4,1234+s)[0]
    assert 0<hits<120
    print(f"PASS exhaustive right controls on 120 instances ({hits} hits)")
    for n in range(9,32):
        assert instance(n,n-2,5,20,1234+n,500,3)[0]
    print("PASS independent check of witnesses at n=9..31")
    ok,t=instance(25,58,9,0,321,200000,4)
    assert not ok
    print(f"PASS no hits for zero Q, 200000 trials in {t:.3f}s (4 threads)")
