from spaces import *
a,b,v=pick(fix14_136)
X=fix14_136+[v]
G=[(a,b,v)]
B=bs(X)
def encode(u):
    r,m=red(B,u,0,add=True)
    if r:
        m=1<<(len(B)-1)
        B[r.bit_length()-1]=(r,B[r.bit_length()-1][1]^m)
        m=red(B,u)[1]
    return ((m>>15)<<4)|image(u)
qmat=[[encode(x&y)for y in X[1:]]for x in X[1:]]
for h in range(200):
    a1=random.randrange(1,32768);b1=random.randrange(1,32768)
    assert encode(apply(X,a1)&apply(X,b1))==XX(qmat[i][j]for i in ids(a1>>1)for j in ids(b1>>1))
log('Q',len(B),a,b)
Y=build_rref([v for v,_ in B.values()])
def blocks():
    for line in (SCR/'sets').read_text().splitlines():
        first=list(map(int,line.split()))
        first+=rng.sample(sorted(set(range(94))-set(first)),33-len(first))
        FF=[z for i in first for z in F[2*i:2*i+2]]
        dep=null([Y(z)for z in FF]);qr=[apply(FF,t)for t in dep]
        assert all(not image(z)for z in qr)
        assert len(dep)>=3
        masks=[encode(apply(qr,t))for t in range(1,1<<len(dep))]
        yield first,FF,masks
if __name__=='__main__':
 p=subprocess.Popen([SCR/'two'],stdin=subprocess.PIPE,stdout=subprocess.PIPE,text=True)
 for row in qmat:print(*[f'{x:x}'for x in row],file=p.stdin)
 good=[]
 for i,(first,FF,masks)in enumerate(blocks()):
    print(len(masks),*[f'{x:x}'for x in masks],file=p.stdin,flush=True)
    n,*res=map(int,p.stdout.readline().split())
    if n<2:continue
    L=X[:];gs=G[:]
    for x,y in zip(res[::2],res[1::2]):
        w=apply(X,x)&apply(X,y)
        assert ext136(w&M132)==w
        L.append(w);gs.append((x,y,w))
    assert rank(FF+L)==len(L)+66-n
    if rank(L+E1_136)!=len(L)+30:continue
    log('sparse',i,n)
    good.append((first,gs))
    (cache/'hits.json').write_text(json.dumps(good))
    if n==3 or len(good)>=8:break
 p.stdin.close();p.wait()
