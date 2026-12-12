"""Last pair: constrain both factors and lift through a second set of inputs.
Original InvSqrt builder Syed Asad Ali.
"""
from care import *
import tempfile, subprocess

def lin(U,mask):
    v=0
    while mask:
        bit=mask&-mask
        v^=U[bit.bit_length()-1]
        mask^=bit
    return v

def evaluate(U,y):
    # Track coordinates of the factors in U and of products modulo U.
    B={}
    for i,v in enumerate(U):
        assert insert(B,v,1<<i) is None
    C={k:(v,0) for k,(v,_) in B.items()}
    quadratic(C,U)
    K=[]
    for i,v in enumerate(U):
        z=insert(C,v&y,1<<i)
        if z is not None:K.append(z)
    assert K[0]==1
    k=K[1:]
    Q={key:(v,0) for key,(v,_) in B.items()}
    def coordinate(v,required=False):
        tag=1<<(len(Q)-len(U))
        a=insert(Q,v,tag)
        if a is None:
            assert not required
            return tag
        return a^tag
    forms=[lin(U,m) for m in k]
    cols=[coordinate(a&b) for a,b in combinations(forms,2)]
    target=coordinate(y,True)
    assert len(Q)-len(U)<=128 and target
    text=str(len(k))+'\n'+''.join(f'{x%2**64} {x>>64}\n' for x in [target]+cols)
    with tempfile.TemporaryDirectory() as tmp:
        exe=Path(tmp)/'ranktwo'
        subprocess.run(['g++','-std=c++17','-O3',str(Path(__file__).with_name('ranktwo.cpp')),'-o',str(exe)],check=True)
        data=subprocess.check_output([exe],input=text.encode()).decode().splitlines()
    count,passed=map(int,data[-1].split())
    assert count==(1<<len(k))-1
    solutions=[]
    indices=set()
    for line in data[:-1]:
        u,v=map(int,line.split())
        assert 0<u<v<(u^v)<1<<len(k)
        indices.update((u,v,u^v))
        a,b=lin(k,u),lin(k,v)
        L=insert(B.copy(),y^(lin(U,a)&lin(U,b)))
        assert L is not None
        solutions.append((a,b,L))
    assert len(indices)==passed and len(set(solutions))==len(solutions)
    return solutions,dict(dim_K=len(K),quotient=len(Q)-len(U),first_factors=count,
                          possible_first_factors=passed,planes=len(solutions),
                          system_sha256=hashlib.sha256(text.encode()).hexdigest())

def main():
    X=sym.State()
    i,a,t,e,w=list(cases())[-1]
    X.apply(s[:t]);q=bits(X.q)
    _,p,r,D,E,k,b=exit_values(q,w)
    masks=[observe(q,w,p,r,E,j)[0] for j in range(1,7)]
    M=ONE
    for m in masks[1:]:M&=m
    cut,digest=restrict(M&masks[0],32768)
    X0=[ONE]+[x for x in q if x]
    U=X0+p[:7]+r[:6]+[p[7]^r[6]]
    assert len(X0)==33
    solutions,result=evaluate(list(map(cut,U)),cut(r[7]))
    # Now only H_1 is free. No form can fail simultaneously for both choices.
    other=M&(ONE^masks[0])
    cut2,digest2=restrict(other,4096)
    V=list(map(cut2,U))
    y=cut2(r[7])
    witnesses={}
    for rec in solutions:
        f,g,L=[lin(V,c) for c in rec]
        df,dg,dL=[((c>>34)^(c>>40))&1 for c in rec] # p1 and r0
        err0=y^L^(f&g)
        err1=y^L^(V[0] if dL else 0)^((f^(V[0] if df else 0))&(g^(V[0] if dg else 0)))
        bad=err0&err1
        assert bad
        row=(bad&-bad).bit_length()-1
        witnesses[row]=witnesses.get(row,0)+1
    domain=np.flatnonzero(np.unpackbits(np.frombuffer(other.to_bytes((sym.N+7)//8,'little'),dtype='u1'),bitorder='little'))
    ix=np.random.default_rng(123).choice(domain,4096,replace=False)
    assert sum(witnesses.values())==4096
    return dict(parent=SHA,pair=i,interval=[a,e],subset_sha256=digest,**result,
                only_H1_free=other.bit_count(),test_sha256=digest2,
                eliminated_by_first_failing_x={int(ix[j])+1:v for j,v in sorted(witnesses.items())},
                surviving=0,lower=16)
if __name__=='__main__':print(json.dumps(main(),indent=2))
