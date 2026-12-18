"""Exact off-c obstruction for static retention of <=3 published tail products.
Run after 'python audit.py --rebuild-parent' in the supplied 3160 directory.
Install this file and icheck.cpp there. Output is JSON on stdout.
"""
import itertools, json, math, subprocess, tempfile
from pathlib import Path
from collections import Counter
from gxreal import build, apply_markers
from prep import F, N, C, mat, XX, ids, apply, rx, rank, bs, red, mx, bitver, spread, null

def actual(k,path):
    cert=json.loads(Path(f'results/certificate{k}.json').read_text())
    q,t=json.loads(Path('results',cert['source']).read_text())
    pg,s,_,V,*_=build(k,q,path=path/'grow.in',replay=t)
    pg=apply_markers(pg,s,V,cert['markers'])
    return pg,s

def run(k,path):
    pg,s=actual(k,path)
    controls=[apply(pg.ix,v) for u,w,t,l in pg.tail for v in (w,u)]
    products=[x&y for x,y in zip(controls[0::2],controls[1::2])]
    low=[x for x in range(16) if x not in s.ex]
    norm=[[(rx(z,x)^rx(z,0))&C for x in low[1:]] for z in products]
    dirs=[s.ds[i] for i in s.keep]
    pairs={w:i for i,w in enumerate(dirs)}
    assert len(pairs)==len(dirs)
    ranks=Counter()
    for i,j in itertools.combinations(range(len(dirs)),2):
        h=pairs.get(dirs[i]^dirs[j],-1)
        if h<=j:continue
        ranks[tuple(sorted(rank([C]+[a^b for a,b in zip(norm[t],norm[u])])-1
                                 for t,u in itertools.combinations((i,j,h),2)))]+=1
    # y=76 is excluded from the rectangular test above.
    assert not any(key[1]<=2 for key in ranks)
    masks=[XX(3<<(2*j) for j in ids(row)) for row in mat(dirs,s.r)]
    n=len(products)
    with (path/'profile').open('w') as out:
        print(k,n,s.r,len(low),*s.ex,*low,file=out)
        for z in masks+[bitver(controls,x) for x in range(N)]:
            print(*(z>>(64*j)&((1<<64)-1)for j in range(4)),file=out)
    off=F^mx[s.c]
    p=[z&off for z in products]
    # Every member has at least one address where only it is active.
    for i,w in enumerate(p):
        assert all(w&~(v|r) for j,v in enumerate(p) if j!=i
                   for h,r in enumerate(p[:j]) if h!=i)
    with (path/'profile').open() as inp:
        result=subprocess.run([path/'icheck'],stdin=inp,check=True,capture_output=True,text=True)
    tested=sum(math.comb(n,j) for j in (1,2,3))
    reduced=[]
    for line in result.stdout.splitlines():
        I=[int(i) for i in line.split() if int(i)<n]
        tvars=[(i,j,z)for i in I for j in range(n) if j not in I for z in range(2)]
        def independent(cross):
            B=bs([p[i] for i in I]+([p[i]&p[j] for i,j in itertools.combinations(I,2)] if cross else []))
            return null([spread(red(B,p[i]&controls[2*j+z])[0],dirs[j],N)for i,j,z in tvars])
        relaxed=independent(True)
        # All surviving injections hit only the second operand, hence cross terms vanish.
        assert all(tvars[j][-1]==1 for v in relaxed for j in ids(v))
        exact=independent(False)
        tags=[[tvars[j]for j in ids(v)]for v in exact]
        assert all(len(g)==1 and {g[0][0],g[0][1]}=={n-2,n-1} for g in tags)
        reduced.append(dict(retained=I,relaxed_dim=len(relaxed),exact_generators=tags))
    assert len(reduced)==2+(k==2)
    return dict(bank=k,n=n,triple_rank={str(v):d for v,d in ranks.items()},sets=tested,survivors=reduced)

if __name__=='__main__':
    with tempfile.TemporaryDirectory() as td:
        path=Path(td)
        subprocess.run(['g++','-std=c++17','-O3','-march=native','icheck.cpp','-o',path/'icheck'],check=True)
        rows=[run(k,path)for k in (2,3,4,6,8,12)]
        print(json.dumps({'sets':sum(d['sets']for d in rows),'rows':rows},indent=2))
