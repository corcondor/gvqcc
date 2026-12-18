"""Synthesize and check the Bank 5 diagnostic. Requires the original prep.py family."""
from prep import *
import subprocess
from tempfile import TemporaryDirectory

M=(1<<144)-1
def col(v,x):
    return sum(((v>>(x*16+t*128))&65535)<<(16*t) for t in range(10))
def xi(z):
    return XX(1<<i for i in range(N) if (i>>4&7)>0 and z>>((i>>4&7)-1)&1)
def hy(z):
    return XX(1<<i for i in range(N) if z>>((i&15)+(i>>7)*16)&1)
def parent():
    tr=simulate(5)[1]
    orig=[F]+addr+[getwords(4)[i*7+5]^getwords(4)[i*7+6]for i in range(5)]
    B=bs(orig+[t[-1]for t in tr])
    s=mat([express(B,x)for x in delta(5)],len(tr)+len(orig))[len(orig):]
    L=[(a,b,s[i])for i,(pc,w,a,b,z)in enumerate(tr)if w[-1]<46]
    def lo(f):return sum(((f^(f>>(16*i)))&1)<<(i-1)for i in range(1,8))
    w=[(lo(a),lo(b),r)for a,b,r in L]
    Y=[col(z,0)for a,b,r in L for z in (b,a)]
    T=[spread(v,s,7)for x,y,s in w for v in (x,y)]
    assert rank(T)==190 and rank(Y)==143
    free=[col(t,0)for t in orig if not lo(t)]
    pure=[(col(a,0),col(b,0))for pc,w,a,b,t in tr if w[-1]>=46][4:21]
    return tr,orig,w,Y,T,free,pure
def adjoint(w,Y,T):
    # Quotient by x=5. Match both missing factors of tail gate 72.
    K=null([spread(16,1<<j,7)for j in range(30)]+T)
    C={};D=[]
    for v in K:
        h,t=add(C,v>>(30+144)&3,v)
        if not h:D.append(t>>30)
    assert len(K)==10 and len(D)==8
    a,b=[express(C,1<<s)>>30 for s in (0,1)]
    A=[v^((a>>j&1)*Y[144])^((b>>j&1)*Y[145])for j,v in enumerate(Y)]
    assert A[144]==A[145]==0
    W=[s for x,y,s in w]
    def cross(u,v):
        return XX(s for j,s in enumerate(W)if ((u>>(2*j)&v>>(2*j+1))^(v>>(2*j)&u>>(2*j+1)))&1)
    # These four kernel vectors are pairwise orthogonal for the output-valued form.
    iso=[apply(D,t)for t in (4,106,49,128)]
    assert all(cross(u,v)==0 for u,v in itertools.combinations(iso,2))
    target=[XX((A[2*j]&A[2*j+1])^(Y[2*j]&Y[2*j+1])for j,s in enumerate(W)if s>>g&1)for g in range(30)]
    U=orth([(1<<160)-1]+Y,160)
    assert all(v>>144==1<<i for i,v in enumerate(U))
    coords=mat(U,160)
    def columns(t):
        der=[XX(A[j^1]for j in ids(t)if W[j//2]>>g&1)for g in range(30)]
        vals0=[spread(x,y,16)for x,y in zip(coords,mat(der,160))]
        return [vals0[j]^apply(vals0[144:],v)for j,v in enumerate(coords[:144])]
    B=bs(sum([columns(t)for t in iso],[]))
    rhs=XX(dot(X,v)<<(16*j+u)for j,X in enumerate(target)for u,v in enumerate(U))
    assert len(B)==480
    beta=express(B,rhs)
    for t in iso:
        h=beta&M;beta>>=144
        h|=sum(dot(h,v)<<(144+u)for u,v in enumerate(U))
        for l in ids(t):A[l]^=h
    return A,U
def poly(c,l,q):
 n=len(l)
 A=np.zeros(1<<n,dtype=np.uint32)
 A[0]=c
 for i,x in enumerate(l):A[1<<i]=x
 for i in range(n):
  for j in range(i):A[(1<<i)|(1<<j)]=q[i][j]
 for i in range(n):
  w=A.reshape(-1,2,1<<i)
  w[:,1,:]^=w[:,0,:]
 return A
def mq(l,target,Q,Bq):
 C={};N0=[]
 for i,v in enumerate(l):
  a,t=add(C,red(Bq,v)[0],1<<i)
  if not a:N0.append(t)
 err,t=red(C,red(Bq,target)[0])
 if err:return []
 def f(x):return target^apply(l,x)^XX(apply(Q[j],x&((1<<j)-1))for j in ids(x))
 c=f(t)
 L=[f(t^z)^c for z in N0]
 A=[[apply([apply(r,v)for r in Q],u)for v in N0]for u in N0]
 H=poly(c,L,A)
 ret=[t^apply(N0,int(x))for x in np.where(H==0)[0]]
 assert all(not f(x)for x in ret)
 return ret
def labels(w,Y,adj,free,init):
    # Fix 17 paid seeds and one direction at 80 of the 94 retained gates.
    W=[s for x,y,s in w];X=[xi(t)for x,y,s in w for t in (y,x)]
    loc=[j for j in range(95)if j!=72]
    P=[(X[2*j]^hy(adj[2*j]))&(X[2*j+1]^hy(adj[2*j+1]))for j in range(95)]
    E=[v^XX(P[j]for j in loc if W[j]>>g&1)for g,v in enumerate(delta(5))]
    HP=[col(t,0)for t in E]
    dc=[col(t,5)^col(t,0)&M for t in E]
    B=bs([v&(F^xi(16))for v in [xi(1<<i)for i in range(7)]+[hy(t)for t in Y]+[F]])
    assert all(not red(B,t&(F^xi(16)))[0]for t in E)
    assert rank(dc)==7
    rng=random.Random(51)
    fr=[rng.choice([1,2,3])for j in loc]
    rng.shuffle(loc)
    frozen=free+[a&b for a,b in init]+[apply(adj[2*j:2*j+2],u)for j,u in zip(loc,fr)][:80]
    L=orth([p&M for p in frozen],144)
    assert len(L)==33
    control=[(col(X[j],5)^adj[j])&M for j in range(190)]
    coeff=[];Q=[[0]*33 for j in range(33)]
    for i,r in enumerate(L):
        Y0=[M*dot(x,r)for x in HP]
        for j in loc:
            x=dot(adj[2*j],r);y=dot(adj[2*j+1],r)
            m=(x*control[2*j+1])^(y*control[2*j])^((x&y)*M)
            for t in ids(W[j]):Y0[t]^=m
            for h,g in enumerate(L[:i]):
                if dot((x*adj[2*j+1])^(y*adj[2*j]),g):
                    Q[i][h]^=W[j];Q[h][i]^=W[j]
        coeff.append(Y0)
    Bq=bs(sum(Q,[]));assert len(Bq)==14
    sol=[mq([bitver(v,y)for v in coeff],bitver(dc,y),Q,Bq)for y in range(144)]
    assert all(sol)
    for _ in range(500):
        Z=mat([rng.choice(q)for q in sol],33)
        if rank([sum(dot(w,l)<<j for j,l in enumerate(L))for w in Z])<33:break
    return W,X,loc,frozen,L,Z
def mixed(U,L,Z,frozen):
    n=33;m=49;pi=mat(L+U,160)
    def proj(z):return apply(pi,z)
    assert all(not proj(t)for t in frozen)
    T=[proj(t)&((1<<n)-1)for t in Z]
    R=null(T);assert len(R)==1
    v=R[0]
    p0=apply(Z,v)
    p=p0^((proj(p0)>>n)<<144)
    F0=apply(frozen,express(bs([proj(z&p)for z in frozen]),v))
    blocks=[(v,F0,p,None)]
    B=bs([v]);rng=random.Random(132)
    for t in range(n+256):
        z=(1<<t) if t<n else rng.getrandbits(n)
        if not red(B,z)[0]:continue
        u=apply(Z,z)^(rng.getrandbits(16)<<144)
        D1=bs([proj(t&p)|(proj(t&u)<<m)for t in frozen])
        err,l=red(D1,proj(u)^v^(z<<m))
        if err:continue
        F1=apply(frozen,l);G=u^p^(p&F1)
        assert proj(G)==v and proj(F1&G)==z
        blocks.append((z,F1,G,v));add(B,z)
        if len(B)==n:break
    assert len(B)==n
    return blocks
def high_products(U,L,frozen):
    def pack(w):return sum(r<<(64*i)for i,r in enumerate(w))
    spec=['31 111 49']+[' '.join(str(t>>(64*i)&((1<<64)-1))for i in range(3))for t in frozen[:31]+U+L]
    with TemporaryDirectory()as td:
        exe=Path(td)/'pure'
        subprocess.run(['g++','-O3','-march=native','-std=c++17','pure.cpp','-o',exe],check=True)
        p=subprocess.run([exe],input='\n'.join(spec)+'\n',capture_output=True,text=True,check=True)
    for line in p.stdout.splitlines():
        y=list(map(int,line.split()))
        yield pack(y[:3]),pack(y[3:])
def main():
    tr,orig,w,Y,T,free,init=parent()
    adj,U=adjoint(w,Y,T)
    W,X,loc,frozen,L,Z=labels(w,Y,adj,free,init)
    blocks=mixed(U,L,Z,frozen)
    def mix(v):
        z=apply(Z,v)
        return XX(((z>>(16*t))&65535)<<(16*(8*t+5))for t in range(9))
    def lifted(x):return hy(x)^mix(sum(dot(x,l)<<j for j,l in enumerate(L)))
    pg=Program(5,orig)
    for pc,h,a,b,p in tr[:4]:pg.mul(a,b,'low')
    for a,b in init:pg.mul(hy(a),hy(b),'seed')
    for a,b in high_products(U,L,frozen):pg.mul(hy(a),hy(b),'high')
    for v,u,q,p in blocks:
        a=hy(u)^xi(16);b=hy(q)^(mix(p)if p else 0)
        assert a&b==hy(u&q)^mix(v)
        pg.mul(a,b,'mixed')
    for j in loc:
        pg.pay(X[2*j]^lifted(adj[2*j]),X[2*j+1]^lifted(adj[2*j+1]),W[j],f'tail{j}')
    assert len(pg.head)==134 and len(pg.tail)==94
    cert=dict(npz_sha256=sha256(Path('dfthcsos/submission.npz').read_bytes()).hexdigest(),
              head=[(a,b)for a,b,l in pg.head],affine=[express(pg.W,t)for t in pg.delta],
              tail=[(a,b,t)for a,b,t,l in pg.tail])
    Path('bank5_rebuilt.json').write_text(json.dumps(cert,indent=2))
    assert json.loads(json.dumps(cert))==json.loads(Path('bank5_wide.json').read_text())
    print('Bank 5 diagnostic reproduced. Width 180 exceeds limit 128.')
if __name__=='__main__':main()
