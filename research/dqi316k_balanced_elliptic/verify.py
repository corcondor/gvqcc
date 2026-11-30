"""Independent bit-sliced KMB replay. Only fixed-profile donor, not DQI."""
import hashlib
import json
import random
import struct
import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parent
EXPECTED = {
    (17, 'plain'): (5712, 87856), (17, 'blocked'): (2772, 147166), (17, 'balanced'): (2268, 102330),
    (35, 'plain'): (24990, 384370), (35, 'blocked'): (10206, 1191738), (35, 'balanced'): (6174, 485470),
}
PIN = '5b73f2f7f08b20a330f4a480cd5af4734db7e15d267a5861d2b73490431c3e4e'


def gf_mul(a, b):
    p = 0
    for i in range(12):
        if (b >> i) & 1:
            p ^= a << i
    for i in range(22, 11, -1):
        if (p >> i) & 1:
            p ^= 0x1053 << (i - 12)
    return p

def fixture(n):
    rng = random.Random(316000+n)
    x, y = [0]*842, [0]*842
    for lane in range(512):
        a, b = [[rng.randrange(4096) for _ in range(35)] for _ in range(2)]
        if lane < 35:
            a, b = [0]*35, [0]*35
            a[(lane+1)%35] = 1 << (lane%12)
            b[lane] = 1 << ((lane+5)%12)
        c = [v for v in b]
        for i in range(n):
            for j in range(i):
                c[i] ^= gf_mul(a[i-j], b[j])
        for k, (u, v) in enumerate(zip(a+b, a+c)):
            for bit in range(12):
                x[12*k+bit] |= ((u>>bit)&1)<<lane
                y[12*k+bit] |= ((v>>bit)&1)<<lane
    return x,y

def replay(path, state, expected, paid, ops):
    b = memoryview(path.read_bytes())
    assert b[:16].hex() == 'd750c7d5c329d326e3cc9f6834f2b8bf'
    version,width,cbits,regs = struct.unpack_from('<IIII',b,16)
    assert (version,width,cbits,regs)==(2,842,49177,4165)
    n,nt,np,*tail = struct.unpack_from('<9Q',b,32)
    assert (n,nt,np)==(ops,paid,ops-paid) and not any(tail)
    off=104; sec={}; count=0
    while off<len(b):
        k,size = struct.unpack_from('<QQ',b,off); off+=16
        assert off+size<=len(b)
        if k==0: count+=1
        else:
            assert k not in sec
            sec[k]=b[off:off+size]
        off+=size
    assert off==len(b) and count==regs and set(sec)==set(range(1,12))
    assert len(sec[1])==ops and all(len(sec[k])==4*paid for k in (2,3,4)) and all(len(sec[k])==4*np for k in (5,6))
    assert all(len(sec[k])==0 for k in range(7,11)) and bytes(sec[11])==bytes(8)
    a,c,d,e,f=[sec[k].cast('I') for k in (2,3,4,5,6)]
    state=state.copy(); i=j=0
    for op in sec[1]:
        if op==49:
            u,v,w=a[i],c[i],d[i]; i+=1
            assert len({u,v,w})==3 and max(u,v,w)<width
            state[w]^=state[u]&state[v]
        else:
            u,v=e[j],f[j]; j+=1
            assert u!=v and max(u,v)<width
            if op==33: state[v]^=state[u]
            elif op==34: state[u],state[v]=state[v],state[u]
            else: raise AssertionError(op)
    assert (i,j)==(paid,np) and state==expected
    return {'sha256': hashlib.sha256(b).hexdigest(),'lanes':512,'mismatches':0,'scratch_bits_zero':True}

def main():
    work=ROOT/'out'; work.mkdir(exist_ok=True)
    exe=work/'balanced'
    subprocess.run(['g++','-std=c++17','-O3',str(ROOT/'balanced.cpp'),'-o',str(exe)],check=True)
    results=[]
    for n in (17,35):
        x,y=fixture(n)
        for mode in ('plain','blocked','balanced'):
            paid,ops=EXPECTED[n,mode]
            for inverse in (0,1):
                path=work/f'{mode}_{n}_{inverse}.kmb'
                subprocess.run([str(exe),mode,str(n),str(path),str(inverse)],check=True,stdout=subprocess.DEVNULL)
                r=replay(path,y if inverse else x,x if inverse else y,paid,ops)
                if (n,mode,inverse)==(35,'balanced',0): assert r['sha256']==PIN
                results.append(dict(n=n,mode=mode,inverse=bool(inverse),paid=paid,ops=ops,**r))
    report=dict(scope='fixed-profile polynomial shear only',width=842,lanes=sum(r['lanes'] for r in results),results=results)
    (work/'receipt.json').write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps({k:v for k,v in report.items() if k!='results'}))

if __name__=='__main__': main()
