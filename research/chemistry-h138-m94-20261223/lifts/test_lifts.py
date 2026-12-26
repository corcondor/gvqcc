"""Exercise both the small-fiber solver and joint interpolation."""
from pathlib import Path
import os
import random
import subprocess
import sys
import time

here = Path(__file__).resolve().parent
sys.path.insert(0, str(here.parent / 'dual'))
from adapt import augment
from inner import apply, bs, rank, red

mask = (1 << 64) - 1
program = here.parent / 'dual' / 's2all'


def split(x, y, h):
    return [x & mask, x >> 64, y & mask, y >> 64, h]


def run(nu, nk, base, u, v, h, weights, target, threads):
    a,b,c = base
    data = [target] + split(a,b,c) + weights
    assert len(weights) == 94
    for i in range(nu+nk):
        if i>=nu:
            assert u[i]==0
        data += split(u[i],v[i],h[i])[0 if i<nu else 2:]
    text = f"{nu} {nk} 1000 101\n" + ' '.join(map(hex, data)) + '\n'
    result = subprocess.run([str(program)], input=text.encode(), capture_output=True,
                            env={**os.environ,'OMP_NUM_THREADS':str(threads)})
    assert result.returncode in (0,2), result.stderr
    answers=set()
    for row in result.stdout.splitlines():
        x,y = [int(z,16) for z in row.split()]
        assert x < (1 << nu) and y < (1 << nk)
        z=x | (y << nu)
        assert z not in answers
        answers.add(z)
    assert result.returncode == (0 if answers else 2)
    return answers


def crosscheck(nu,nk):
    n = nu+nk
    rng=random.Random(nu*1234+nk)
    vec=lambda:rng.getrandbits(94)
    a,b,c=vec(),vec(),rng.getrandbits(11)
    u=[vec() for _ in range(nu)]+[0]*nk
    v=[vec() for _ in range(n)]
    h=[rng.getrandbits(11) for _ in range(n)]
    w=[rng.getrandbits(11) for _ in range(94)]
    target=c^apply(h,27)^apply(w,(a^apply(u,27))&(b^apply(v,27)))
    want=set()
    x,y,z=a,b,c
    for i in range(1 << n):
        if i:
            j=(i & -i).bit_length()-1
            x^=u[j]
            y^=v[j]
            z^=h[j]
        if (z ^ apply(w,x & y)) == target:
            want.add(i^(i>>1))
    for threads in (1,3):
        assert want==run(nu,nk,(a,b,c),u,v,h,w,target,threads)
    assert not run(nu,nk,(a,b,c),u,v,h,w,target | (1<<25),1)
    print(f'PASS direct enumeration {nu}+{nk} variables, {len(want)} solutions')


def exact_large(nu,nk):
    n=nu+nk
    # 30 x 30 anti-triangular Boolean system, with non-linear terms
    # only involving prior variables. Free variables 30 and above.
    goal=0x24a6621d
    h=[1<<j if j<30 else 0 for j in range(n)]
    u=[(1<<(64+j+2)) if j<min(nu,28) else 0 for j in range(n)]
    v=[1 << (64+j+1) if 1<=j<=28 else 0 for j in range(n)]
    w=[0]*64+[1<<i for i in range(30)]
    x=goal & 3
    for i in range(2,30):
        t=((goal >> i)&1) ^ (((x>>(i-2))&(x>>(i-1)))&1)
        x|=t << i
    want={x | (j<<30) for j in range(1<<(min(n,34)-30))}
    t=time.monotonic()
    got=run(nu,nk,(0,0,0),u,v,h,w,goal,1)
    assert want==got, (want,got)
    print(f'PASS analytic {nu}+{nk} variables, {len(got)} solutions, {time.monotonic()-t:.3f}s')


def interpolation():
    # Each singleton row has masks differing by XOR of four points.
    # Such an XOR keeps constants and affine coordinates unmodified,
    # but flips the prescribed quadratic coordinate.
    values=list(range(16))+[5,3,7,9]
    u=[(1<<len(values))-1]+[sum(((v>>j)&1)<<i for i,v in enumerate(values))
                           for j in range(4)]
    t=[v & 0xffff for v in u]+[u[1]&u[2]&0xffff,u[3]&u[4]&0xffff]
    fixed={16:1<<5}
    direct={r:1<<values[r] for r in range(17,20)}
    choices={i:[x^0x000f,x^0x1111,x] for i,x in direct.items()}
    u2, gates, updated = augment(u,[],t,17,fixed,choices,max_steps=100)
    assert len(gates)==2 and rank(u2)==len(u)+2
    assert updated=={**fixed,**direct}
    assert len(u)==5 and fixed=={16:1<<5}
    for i,(left,right,z) in enumerate(gates):
        assert not red(bs(t),z)[0]
        assert u2[len(u)+i]==(apply(u,left)&apply(u,right))
        for r,x in updated.items():
            assert ((z&x).bit_count()&1)==((u2[len(u)+i]>>r)&1)
    blocked={r:c[:2] for r,c in choices.items()}
    assert len(augment(u,[],t,17,fixed,blocked,max_steps=30)[1])==1
    assert len(augment(u,[],u,17,fixed,choices,max_steps=10)[1])==0
    print('PASS simultaneous interpolation, incompatible choices, saturated basis')


if __name__=='__main__':
    for a,b in [(6,3),(10,4),(7,8),(16,0)]:
        crosscheck(a,b)
    exact_large(28,4)
    if '--extended' in sys.argv:
        exact_large(30,5)
    interpolation()
