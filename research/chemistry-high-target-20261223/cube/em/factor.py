from inner import *
import subprocess,json,time
src=Path(__file__).resolve().parent
def factor(U,T,A,seed,verbose=True,nr=211,rows=None):
    assert (1<<nr)-1 in bs(U) or red(bs(U),(1<<nr)-1)[0]==0
    if nr in (211,215,219) and rows and len(U)<86:
        from ff import factor_grouped
        hit=factor_grouped(U,T,A,seed,rows)
        if hit:return hit
    def ws(v):return ' '.join('%x'%((v>>(i*64))&((1<<64)-1)) for i in range(4))
    header=f'{nr} {len(U)} {len(T)} {len(A)} {seed}\n'
    inp=header+'\n'.join(map(ws,U+T+A))+'\n'
    time0=time.time()
    p=subprocess.run([src/'cover'],input=inp,text=True,capture_output=True)
    if p.returncode:raise ValueError((p.returncode,p.stderr))
    r=[int(t,16)for t in p.stdout.split()]
    def join(x):return sum(w<<(64*i) for i,w in enumerate(x))
    a,b=join(r[:4]),join(r[4:])
    assert not red(bs(U),a)[0] and not red(bs(U),b)[0]
    assert red(bs(A),a&b)[0] and not red(bs(T),a&b)[0]
    if verbose:print(seed,len(U),p.stderr.strip(),round(time.time()-time0,3),flush=True)
    return a,b
