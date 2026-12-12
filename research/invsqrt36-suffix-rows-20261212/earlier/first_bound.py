"""Optional extension for variable first products. See README.md."""
from rows import *
def scan(path,exe):
    X,Y,_,ix=project(path)
    W=(1<<len(ix))-1
    B=[W]+X
    P,K=basis(B,Y[0])
    assert len(K)==0 and len(mat(P)[0])==6
    L=[lin(B,x)for x,w in mat(P)[0].values()]
    count=0;systems=[]
    for tri in enumerate_middle(B,Y[0],L):
        count+=1
        v=basis(B+tri,Y[1])
        if v!=None:systems.append(packrank(*v))
    r=rank(exe,''.join(systems))
    print('L decompositions',count,'M quadratic',len(systems))
    print('M polar rank histogram',dict(Counter(v[0] for v in r)))
    print('M minimum rank representatives',sum(v[1]for v in r))
    assert count==1120 and len(systems)==280 and all(v[0]==6 for v in r)
if __name__=='__main__':scan(*sys.argv[1:])
