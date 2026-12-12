"""Reversible affine basis change and deferred 21st output. Original InvSqrt Syed Asad Ali."""
from core import *
from screen import Y0,I
import fixdata.layout as lt
TAGS=I+[14,16,18]
K={293:1925,302:1540,317:1957,320:1540,334:1537}
def values(ops):
    V=B[:11]
    for a,b,c in ops:
        V.append((combine(V,a)&combine(V,b))^combine(V,c))
    V[2]=Y[2];V[5]=Y[1]
    assert Y0==[V[j]for j in E]
    return V
def extra(V,k):
    return [V[1]^V[3],V[4]^V[6]]+([V[8]]if k!=1957 else [])+[lin([V[j]for j in TAGS],k)]
def closure(seed,Z):
    A=list(seed)
    while len(A)<len(Z):
        Q=basis(quad(A))[0]
        K=basis([rem(Q,z)for z in Z])[1]
        W=trim(A+[lin(Z,k)for k in K])
        if len(W)==len(A):break
        A=W
    return A
def plans(V,k):
    zz=[V[j]for j in TAGS]
    seed=Y0+extra(V,k)+[B[1]]
    assert len(closure(Y0,seed[:-1]))==len(seed)-1
    for m in sorted(range(1,1<<len(zz)),key=lambda m:(m.bit_count(),m)):
        if m&47 or (m&k).bit_count()%2:continue
        p=inds(m)[0]
        drop=zz[p]
        W=[z^(drop if m>>j&1 else 0) for j,z in enumerate(zz)if j!=p]
        if solve(basis(quad(Y0[:-1]+W))[0],drop)==None:continue
        assert len(trim(Y0+W+seed))==len(Y0+W)
        F=closure(seed,Y0+W)
        if len(F)==len(Y0+W):yield m,F
if __name__=='__main__':
    for i,k in K.items():
        V=values(json.loads(Path('paths.json').read_text())[i])
        p=next(plans(V,k),None)
        print(i,k,None if p==None else (p[0], [TAGS[j]for j in inds(p[0])]),flush=True)

def change(U,W,q):
    """Use CNOT and X to put W into wires q from U, with column 0 constant."""
    assert len(U)==len(W)==len(q) and q[0]==36 and U[0]==W[0]==one
    U=list(U)
    out=[]
    for i,z in enumerate(W[1:],1):
        a=solve(basis(U)[0],z)
        assert a!=None and a>=1<<i
        if not a>>i&1:
            h=a.bit_length()-1
            U[i],U[h]=U[h],U[i]
            out.append(f'SWAP q{q[i]} q{q[h]}')
            a^=(1<<i)^(1<<h)
        out+=lt.pulse([q[j]for j in inds(a)if j!=i],q[i])
        U[i]=z
    assert U==W
    return out

def erase(U,q,keep,bit):
    out=[]
    for i in reversed(range(keep,len(U))):
        M={q[j]:U[j]for j in range(1,i)}
        out+=[f'HMR q{q[i]} b{bit}']+lt.guard(bit,lt.correct(M,U[i]))
        bit+=1
    return out

def place(ops,k):
    """pre, q, vals, post, mapping. Measure B1 on q[-1] between pre and post.
    q[0]=36 is the constant. b2099..2105 and b2140..2143 reserved internally.
    Apply lt.finish(mapping) after post to permute outputs.
    """
    V=values(ops)
    m,F=next(plans(V,k))
    mask=[TAGS[j]for j in inds(m)]
    assert mask[0]==10
    pre=['CX q31 q18','X q18']
    q=[36]+lt.NOMINAL[1:21]
    for j,(a,b,c) in enumerate(ops[:10],11):
        tr=lambda ids:[q[h]for h in ids]
        pre+=lt.product(tr(a),tr(b),q[j])+lt.pulse(tr(c),q[j])
    pre+=['CX q12 q20','X q20','CX q12 q31','X q31']
    for j in mask[1:]:
        pre+=lt.pulse([q[10]],q[j]);V[j]^=V[10]
    pre+=[f'HMR q{q[10]} b2099']+lt.guard(2099,lt.correct({q[i]:V[i]for i in range(1,21)if i!=10},V[10]))
    assert ops[10]==[[6],[20],[6,8]]
    pre+=lt.product([q[6]],[q[20]],q[10])+lt.pulse([q[6],q[8]],q[10])
    V[10]=V[21]
    pre+=change(V[:21],F,q)
    n=len(Y0)+len(extra(V,k))+1
    pre+=erase(F,q,n,2100)
    q=q[:n];vals=F[:n]
    R=closure(Y0,vals[:-1])
    post=change(vals[:-1],R,q[:-1])+erase(R,q[:-1],len(Y0),2140)
    mapping=dict(zip(E[1:],q[1:len(Y0)]))
    return pre,q,vals,post,mapping

if __name__=='__main__':
    for i,k in K.items():
        pre,q,vals,post,mapping=place(json.loads(Path('paths.json').read_text())[i],k)
        print(i,len(pre),q,len(post),mapping,flush=True)
