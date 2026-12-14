import sys,random
L=int(sys.argv[1]); seed=int(sys.argv[2]); random.seed(seed)
nind=3; nd=5; n=nind+nd; N=2048
ks=[random.randrange(5) for _ in range(N)]; ds=[[random.randrange(2) for _ in range(nd)] for _ in range(N)]
def rowbits(f):
    v=0
    for i in range(N):
        if f(i): v|=1<<i
    return v
def hx(v): return ' '.join('%016x'%((v>>(64*j))&0xffffffffffffffff) for j in range(N//64))
A=[rowbits(lambda i,b=b:(ks[i]>>b)&1) for b in range(nind)]+[rowbits(lambda i,j=j:ds[i][j]) for j in range(nd)]
T=A[:nind]+[rowbits(lambda i,j=j:ds[i][(j+ks[i])%5]) for j in range(nd)]
out=[f"{n} {N} {nind}"," ".join(map(str,range(n)))]+[hx(v) for v in A]+[hx(v) for v in T]
out.append(str(n)); out+= [hx(v) for v in A]
out.append(str(L))
for _ in range(L):
    p,q=random.sample(range(nind,n),2); u=(1<<p)|(1<<q); a=random.randrange(1,1<<nind)
    out.append(f"{u} {a} 0 {u} 0")
out.append(" ".join(str(1<<i) for i in range(n))); out.append(" ".join("0" for i in range(n)))
print("\n".join(out))
