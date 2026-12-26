"""Recover the remaining row choices on a fixed prefix. Solve adjacent products together."""
from inner import *
from adapt import augment
import subprocess,time,json,random
p=Path(sys.argv[1]);dest=Path(sys.argv[2]);d=json.loads(p.read_text())
k=d['bank'];f=d['n_f8'];nm=len(d['gates']);nr=d['nr']
F=(1<<f)-1
G=d['gates'];h=d['H_199'];u=d['hu_199'];v=d['hv_199'];z=d['coeff_H_199']
U=d['U81_199'];S=U+d['vchain']
E=[XX(v0 for v0,(a,b,t)in zip(u,G)if b&1 and t>>i&1)for i in range(30)]
Y=orth([q&F for q in S+E],f)
X=orth([q&F for q in S],f)
assert len(Y)==32
xold={r:sum((h[i]>>r&1)<<i for i in range(f)) for r in range(f,nr)}
n=next(i for i,x in enumerate(d['rows']) if len(x)<=2)
T=U+[w for i in d['first_gates'] for w in (u[i],v[i])]+d.get('partial_controls',[])
M=(1<<64)-1
def ev(t):
    a,b,c=[sum(((q&t).bit_count()%2)<<i for i,q in enumerate(V))for V in [u,v,z]]
    return f'{a&M:x} {a>>64:x} {b&M:x} {b>>64:x} {c:x}'
ts=[t for a,b,t in G]
Z=' '.join(f'{t:x}'for t in ts)
def solve(r):
    B=Y if len(d['rows'][r])==2 else X
    x=xold[r]
    t=sum(((m>>r)&1)<<j for j,m in enumerate(z))^XX(t for a,b,t in zip(u,v,ts) if (a&b)>>r&1)
    fields=[f'{len(B)} 0 1 1',f'{t:x} {ev(x)}',Z,*map(ev,B)]
    q=subprocess.run([Path(__file__).resolve().parent.parent/'solver'/'s2all'],input='\n'.join(fields)+'\n',capture_output=True,text=True,check=True)
    ans=[x^apply(B,int(row.split()[0],16))for row in q.stdout.splitlines()]
    assert x in ans
    return ans
def main():
    cache=dest.with_suffix('.rows')
    if cache.exists():sel={int(a):b for a,b in json.loads(cache.read_text()).items()}
    else:
        sel={}
        for r in range(n,nr):
            sel[r]=solve(r)
            if r%10==0:print(k,'row',r,len(sel[r]),flush=True)
        cache.write_text(json.dumps(sel))
    print(k,'T',rank(T),'U',len(U),'masks',sum(map(len,sel.values())),flush=True)
    ext,gates,xp=augment(U,d['U144_gates'],T,n,xold,sel,20000,8727+k)
    print(k,'grown',len(ext),flush=True)
    assert len(ext)>len(U)
    def update(w):return (w&F)^sum(((w&F&x).bit_count()%2)<<r for r,x in xp.items())
    assert list(map(update,ext))==ext
    for w in S:assert update(w)==w
    old=d['partial_controls']
    d.update(U81_199=ext,U144_gates=gates,H_199=list(map(update,h[:f]))+h[f:],hu_199=list(map(update,u)),hv_199=list(map(update,v)),coeff_H_199=list(map(update,z)),partial_controls=list(map(update,old)))
    dest.write_text(json.dumps(d))
if __name__=='__main__':main()
