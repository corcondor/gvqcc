"""Output perturbations of every terminal product, modulo the entire old product space."""
from endproducts import *
def test(folder,k):
    z=np.load(folder/'submission.npz',allow_pickle=False)['angle_words']
    paid,F,G=parse(folder/f'angle_k_{k}.kmb',z,k)
    U,D=split(F)
    B=basis(U+[x&y for x,y,s in G])
    n=len(G)
    assert len(B)==len(U)+n
    d=len(U)-1
    ranks=[]
    free=[]
    for index,(x,y,s) in enumerate(G):
        V=[v&u for u in (x,y) for v in U[1:]]
        initial=len(basis(U+V))-len(U)
        now=len(basis(B+V))-len(B)
        ranks.append(now)
        if initial-now!=1:free.append((index,initial-now))
    H=rows([u for x,y,s in G for u in (x,y)],N)
    A=rows(B,N)
    M=rows(U[1:],N)
    cb={}
    eq=[]
    for z in rows([s for x,y,s in G],46):
        if not put(cb,z)[0]:continue
        choose=sum(3<<(2*i)for i in bits(z))
        table={}
        for b,a,h in zip(A,M,H):
            row=sum(a<<(d*j)for j in bits(h&choose))
            independent,r=put(table,b,row)
            if not independent:eq.append(r)
    r=fast_rank(eq,2*d*n)
    assert r<=sum(ranks)
    return dict(bank=k,terminal=n,dim=len(U),augmented=len(B),excess=free,equations=len(eq),sum_ranks=sum(ranks),rank=r,overlap=sum(ranks)-r)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    output=[]
    for k in range(15):
        a=test(Path(sys.argv[1]),k)
        output.append(a)
        print(a,file=sys.stderr,flush=True)
    print(json.dumps(output,indent=2))
